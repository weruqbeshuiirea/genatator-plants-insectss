#!/usr/bin/env python3
"""Этап 2. Состав референсных аннотаций: известные и предсказанные mRNA и lncRNA.

Что делает скрипт:
  1. Берёт из результатов этапа 1 (data/processed/assemblies_<группа>.csv) все сборки
     с RefSeq-аннотацией (в таблице этапа 1 они отмечены has_refseq_annotation).
  2. Для каждой сборки скачивает аннотацию GFF3 (datasets download genome accession ...
     --include gff3), считает транскрипты и сразу удаляет файл.
  3. Считает 4 категории: known mRNA (NM_), predicted mRNA (XM_),
     known lncRNA (NR_), predicted lncRNA (XR_), а также служебные числа.
  4. Сохраняет таблицы (CSV) и графики (PNG) в reports/stage2/.

Скрипт можно прерывать и запускать снова: уже посчитанные сборки берутся из кэша
data/processed/stage2_counts/.

Запуск из корня репозитория:
    python stage2_annotation/stage2_annotation.py --limit 3     # пробный запуск
    python stage2_annotation/stage2_annotation.py               # все сборки
    python stage2_annotation/stage2_annotation.py --keep-gff    # хранить скачанные GFF3
"""
import argparse
import contextlib
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.request
import zipfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[1]
PROCESSED_DIR = REPO_ROOT / "data" / "processed"
CACHE_DIR = PROCESSED_DIR / "stage2_counts"
TMP_DIR = REPO_ROOT / "data" / "tmp_gff"
GFF_DIR = REPO_ROOT / "data" / "gff"
REPORT_DIR = REPO_ROOT / "reports" / "stage2"

GROUPS = ["plants", "insects"]

# Версия правил подсчёта. Кэш старой версии пересчитывается, если в аннотации есть тип lncRNA
CACHE_VERSION = 4   # 4: transcript у protein_coding считается mRNA только с префиксом NM_/XM_; 3: классификация по gene_biotype

# Запасной источник аннотаций: файлы *_genomic.gff.gz на FTP NCBI (по HTTPS)
FTP_BASE = os.environ.get("STAGE2_FTP_BASE", "https://ftp.ncbi.nlm.nih.gov/genomes/all")

# (колонка, подпись для графиков)
CATEGORIES = [
    ("mrna_known", "известные mRNA (NM_)"),
    ("mrna_predicted", "предсказанные mRNA (XM_)"),
    ("lncrna_known", "известные lncRNA (NR_)"),
    ("lncrna_predicted", "предсказанные lncRNA (XR_)"),
]
CATEGORY_COLORS = ["#2a9d8f", "#a8dadc", "#e76f51", "#f4a261"]

# Типы признаков, у которых не разбираем 9-ю колонку (самые частые строки файла)
SKIP_TYPES = {"exon", "CDS"}
# Другие виды РНК: считаем отдельно, в категории mRNA/lncRNA они не входят
OTHER_RNA_TYPES = {
    "ncRNA", "miRNA", "snoRNA", "snRNA", "tRNA", "rRNA", "scRNA", "SRP_RNA",
    "RNase_P_RNA", "RNase_MRP_RNA", "antisense_RNA", "primary_transcript",
    "transcript", "guide_RNA", "Y_RNA", "telomerase_RNA", "vault_RNA",
}

RE_TRANSCRIPT_ID = re.compile(r"(?:^|;)transcript_id=([^;]+)")
RE_NAME = re.compile(r"(?:^|;)Name=([^;]+)")
RE_ID = re.compile(r"(?:^|;)ID=([^;]+)")


# --------------------------------------------------------------------------
# 1. Разбор GFF3
# --------------------------------------------------------------------------
def classify(ftype: str, gene_biotype: str = "", tid: str = ""):
    """Возвращает 'mrna', 'lncrna' или None. Учитывается gene_biotype родительского гена (замечание руководителя):
    mRNA - тип mRNA у гена protein_coding; lncRNA - тип lnc_RNA/lncRNA у гена lncRNA; тип `transcript` определяется
    по gene_biotype. НО: Gnomon записывает некодирующие варианты (XR_) белок-кодирующих генов типом `transcript`;
    поэтому `transcript` у гена protein_coding считается mRNA только с префиксом NM_/XM_.
    ncRNA, misc_RNA, транскрипты псевдогенов в mRNA/lncRNA не входят."""
    bt = gene_biotype or ""
    if ftype == "mRNA":
        return "mrna" if bt in ("", "protein_coding") else None
    if ftype in ("lnc_RNA", "lncRNA"):
        return "lncrna" if bt in ("", "lncRNA") else None
    if ftype == "transcript":
        if bt == "lncRNA":
            return "lncrna"
        if bt == "protein_coding" and tid[:3] in ("NM_", "XM_"):
            return "mrna"
    return None


RE_PARENT = re.compile(r"(?:^|;)Parent=([^;,]+)")
RE_GENE_BT = re.compile(r"(?:^|;)(?:gene_biotype|gene_type)=([^;]+)")


def transcript_status(tid: str) -> str:
    """known (NM_/NR_), predicted (XM_/XR_) или other (всё остальное)."""
    prefix = tid[:3]
    if prefix in ("NM_", "NR_"):
        return "known"
    if prefix in ("XM_", "XR_"):
        return "predicted"
    return "other"


def get_transcript_id(attrs: str) -> str:
    for regex in (RE_TRANSCRIPT_ID, RE_NAME):
        m = regex.search(attrs)
        if m:
            return m.group(1)
    m = RE_ID.search(attrs)
    if m:
        return m.group(1).replace("rna-", "", 1)
    return ""


def parse_gff(handle):
    """Читает GFF3 построчно. Возвращает (счётчики, счётчик типов признаков)."""
    counts = Counter()
    types = Counter()
    seen = set()
    gene_bt = {}
    for line in handle:
        if not line or line[0] == "#":
            continue
        head = line.split("\t", 3)
        if len(head) < 4:
            continue
        ftype = head[2]
        types[ftype] += 1
        if ftype in SKIP_TYPES:
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9:
            continue
        attrs = cols[8]

        if ftype in ("gene", "pseudogene"):
            m_id, m_bt = RE_ID.search(attrs), RE_GENE_BT.search(attrs)
            gene_bt[m_id.group(1) if m_id else ""] = m_bt.group(1) if m_bt else ""
            counts["genes_total"] += 1
            if ftype == "pseudogene" or "pseudo=true" in attrs:
                counts["pseudogenes"] += 1
            continue

        m_par = RE_PARENT.search(attrs)
        biotype = classify(ftype, gene_bt.get(m_par.group(1) if m_par else "", ""), get_transcript_id(attrs))
        if biotype is None:
            if ftype in ("mRNA", "lnc_RNA", "lncRNA", "transcript"):
                counts["excluded_by_gene_biotype"] += 1      # mRNA/lncRNA-подобный признак, но ген другого типа
            if ftype in OTHER_RNA_TYPES:
                counts["other_noncoding_rna"] += 1
            continue

        tid = get_transcript_id(attrs)
        if tid:
            if tid in seen:  # защита от повторов одного транскрипта
                counts["duplicate_transcript_lines"] += 1
                continue
            seen.add(tid)
        status = transcript_status(tid)
        counts[f"{biotype}_{status}"] += 1

        # Проверка согласованности: у mRNA префикс NM_/XM_, у lncRNA NR_/XR_
        expected = ("NM_", "XM_") if biotype == "mrna" else ("NR_", "XR_")
        if status != "other" and tid[:3] not in expected:
            counts["prefix_mismatch"] += 1
    return counts, types


# --------------------------------------------------------------------------
# 2. Скачивание и обработка одной сборки
# --------------------------------------------------------------------------
def download_gff_zip(accession: str, zip_path: Path, retries: int = 3) -> None:
    """Основной способ: NCBI Datasets CLI."""
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "datasets", "download", "genome", "accession", accession,
        "--include", "gff3",
        "--filename", str(zip_path),
        "--no-progressbar",
    ]
    last_error = ""
    for attempt in range(1, retries + 1):
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode == 0 and zip_path.exists() and zip_path.stat().st_size > 0:
            return
        last_error = (result.stderr or result.stdout).strip()[-300:]
        zip_path.unlink(missing_ok=True)
        time.sleep(5 * attempt)
    raise RuntimeError(f"datasets не скачал {accession}: {last_error}")


def _http_get(url: str, timeout: int = 120):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "genatator-stage2"}), timeout=timeout)


def ftp_gff_url(accession: str, assembly_name: str) -> str:
    """Ссылка на *_genomic.gff.gz в папке сборки на FTP NCBI."""
    prefix, rest = accession.split("_", 1)
    digits = rest.split(".")[0]
    parts = [digits[i:i + 3] for i in (0, 3, 6)]
    base = f"{FTP_BASE}/{prefix}/{parts[0]}/{parts[1]}/{parts[2]}/"
    folder = None
    try:  # имя папки надёжнее всего взять из списка папок
        with _http_get(base) as resp:
            html = resp.read().decode("utf-8", errors="replace")
        m = re.search(rf'href="({re.escape(accession)}_[^"/]+)/?"', html)
        if m:
            folder = m.group(1)
    except Exception:
        pass
    if folder is None:  # запасной вариант: собрать имя из названия сборки
        folder = f"{accession}_{str(assembly_name).replace(' ', '_')}"
    return f"{base}{folder}/{folder}_genomic.gff.gz"


def download_gff_ftp(accession: str, assembly_name: str, gz_path: Path, retries: int = 3) -> None:
    """Запасной способ: прямая загрузка GFF3 с FTP NCBI."""
    gz_path.parent.mkdir(parents=True, exist_ok=True)
    last_error = ""
    for attempt in range(1, retries + 1):
        tmp = gz_path.with_suffix(".part")
        try:
            url = ftp_gff_url(accession, assembly_name)
            with _http_get(url) as resp, open(tmp, "wb") as out:
                shutil.copyfileobj(resp, out)
            with gzip.open(tmp, "rb") as check:  # проверка, что архив не повреждён
                while check.read(1 << 20):
                    pass
            tmp.replace(gz_path)
            return
        except Exception as exc:
            last_error = repr(exc)[:300]
            tmp.unlink(missing_ok=True)
            time.sleep(5 * attempt)
    raise RuntimeError(f"FTP не отдал {accession}: {last_error}")


@contextlib.contextmanager
def open_gff(path: Path):
    """Открывает GFF3 из .zip (datasets) или .gz (FTP) как текстовый поток."""
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as zf:
            names = [n for n in zf.namelist() if n.endswith((".gff", ".gff3"))]
            if not names:
                raise RuntimeError(f"в архиве {path.name} нет GFF-файла")
            with zf.open(names[0]) as raw:
                yield io.TextIOWrapper(raw, encoding="utf-8", errors="replace")
    else:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
            yield handle


def fetch_annotation(meta: dict, directory: Path) -> Path:
    """Возвращает путь к скачанной аннотации: сначала datasets, при сбое FTP."""
    accession = meta["accession"]
    zip_path = directory / f"{accession}.zip"
    gz_path = directory / f"{accession}.gff.gz"
    for existing in (zip_path, gz_path):
        if existing.exists() and existing.stat().st_size > 0:
            return existing
    try:
        download_gff_zip(accession, zip_path)
        return zip_path
    except RuntimeError as first_error:
        print(f"  [{accession}] datasets не сработал, пробую FTP ({first_error})")
        try:
            download_gff_ftp(accession, meta.get("assembly_name", ""), gz_path)
            return gz_path
        except RuntimeError as second_error:
            raise RuntimeError(f"{first_error} | {second_error}")


def process_assembly(meta: dict, keep_gff: bool) -> dict:
    accession = meta["accession"]
    cache_file = CACHE_DIR / f"{accession}.json"
    if cache_file.exists():
        cached = json.loads(cache_file.read_text())
        stale = cached.get("cache_version", 1) < CACHE_VERSION
        if not stale:
            return cached
        print(f"  [{accession}] кэш старой версии (правила классификации обновлены), пересчитываю")

    path = fetch_annotation(meta, GFF_DIR if keep_gff else TMP_DIR)
    try:
        with open_gff(path) as handle:
            counts, types = parse_gff(handle)
    except (zipfile.BadZipFile, EOFError, OSError) as exc:
        path.unlink(missing_ok=True)
        raise RuntimeError(f"повреждённый файл {accession} ({exc!r}), запусти скрипт ещё раз")

    record = dict(meta)
    record["counts"] = dict(counts)
    record["feature_types"] = dict(types)
    record["cache_version"] = CACHE_VERSION
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache_file.write_text(json.dumps(record, ensure_ascii=False))
    if not keep_gff:
        path.unlink(missing_ok=True)
    return record


# --------------------------------------------------------------------------
# 3. Список сборок из этапа 1
# --------------------------------------------------------------------------
def load_targets(group: str) -> list:
    path = PROCESSED_DIR / f"assemblies_{group}.csv"
    if not path.exists():
        sys.exit(f"Не найден {path}. Сначала запусти этап 1: "
                 f"python stage1_ncbi_stats/stage1_ncbi_stats.py")
    df = pd.read_csv(path)
    df = df[df["has_refseq_annotation"] == True]  # noqa: E712
    targets = []
    for _, row in df.iterrows():
        gcf = [a for a in str(row["accessions"]).split(";") if a.startswith("GCF_")]
        if not gcf:
            continue
        targets.append({
            "accession": gcf[0],
            "group": group,
            "organism": row["organism"],
            "species_approx": row["species_approx"],
            "assembly_name": row["assembly_name"],
            "assembly_level": row["assembly_level"],
            "release_date": row["release_date"],
            "is_atypical": bool(row["is_atypical"]),
            "annotation_provider": str(row.get("refseq_annotation_provider", "") if pd.notna(row.get("refseq_annotation_provider", "")) else ""),
        })
    return targets


# --------------------------------------------------------------------------
# 4. Таблицы и графики
# --------------------------------------------------------------------------
def records_to_frame(records: list) -> pd.DataFrame:
    rows = []
    for r in records:
        row = {k: v for k, v in r.items() if k not in ("counts", "feature_types")}
        c = r["counts"]
        for key in ("mrna_known", "mrna_predicted", "mrna_other",
                    "lncrna_known", "lncrna_predicted", "lncrna_other",
                    "other_noncoding_rna", "genes_total", "pseudogenes", "prefix_mismatch"):
            row[key] = int(c.get(key, 0))
        rows.append(row)
    df = pd.DataFrame(rows)
    df["mrna_total"] = df["mrna_known"] + df["mrna_predicted"] + df["mrna_other"]
    df["lncrna_total"] = df["lncrna_known"] + df["lncrna_predicted"] + df["lncrna_other"]
    four = df[[c for c, _ in CATEGORIES]].sum(axis=1)
    df["four_categories_total"] = four
    for col, _ in CATEGORIES:
        df[f"frac_{col}"] = np.where(four > 0, df[col] / four.where(four > 0, 1), np.nan)
    df["frac_predicted_of_mrna"] = np.where(
        df["mrna_total"] > 0, df["mrna_predicted"] / df["mrna_total"].where(df["mrna_total"] > 0, 1), np.nan)
    return df.sort_values(["organism", "accession"]).reset_index(drop=True)


def summary_table(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    grand = max(int(df[[c for c, _ in CATEGORIES]].sum().sum()), 1)
    for col, label in CATEGORIES:
        s = df[col]
        rows.append({
            "category": label,
            "total_transcripts": int(s.sum()),
            "share_of_four_categories_%": round(100 * s.sum() / grand, 2),
            "assemblies_with_at_least_one": int((s > 0).sum()),
            "median_per_assembly": float(s.median()),
            "max_per_assembly": int(s.max()),
        })
    return pd.DataFrame(rows)


def plot_totals(summaries: dict, path: Path) -> None:
    fig, axes = plt.subplots(1, len(summaries), figsize=(6.5 * len(summaries), 4.8))
    if len(summaries) == 1:
        axes = [axes]
    for ax, (group, t) in zip(axes, summaries.items()):
        labels = [l for _, l in CATEGORIES][::-1]
        values = t["total_transcripts"].tolist()[::-1]
        ax.barh(labels, values, color=CATEGORY_COLORS[::-1])
        top = max(max(values), 1)
        for i, v in enumerate(values):
            ax.text(v + top * 0.01, i, f"{v:,}".replace(",", " "), va="center")
        ax.set_xlim(0, top * 1.25)
        ax.set_title(f"{group}: всего транскриптов по категориям")
        ax.set_xlabel("Число транскриптов во всех аннотациях")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_fractions(frames: dict, path: Path) -> None:
    fig, axes = plt.subplots(len(frames), 1, figsize=(11, 4.2 * len(frames)))
    if len(frames) == 1:
        axes = [axes]
    for ax, (group, df) in zip(axes, frames.items()):
        d = df[df["four_categories_total"] > 0].copy()
        d = d.sort_values(["frac_mrna_known", "frac_lncrna_known", "frac_lncrna_predicted"],
                          ascending=[False, False, True]).reset_index(drop=True)
        bottom = np.zeros(len(d))
        for (col, label), color in zip(CATEGORIES, CATEGORY_COLORS):
            vals = d[f"frac_{col}"].to_numpy()
            ax.bar(np.arange(len(d)), vals, bottom=bottom, width=1.0, color=color, label=label, linewidth=0)
            bottom += vals
        ax.set_xlim(-0.5, max(len(d) - 0.5, 0.5))
        ax.set_ylim(0, 1)
        ax.set_title(f"{group}: доли категорий транскриптов в каждой аннотации (сборка = один столбик)")
        ax.set_xlabel("Аннотации, отсортированы по доле известных mRNA")
        ax.set_ylabel("Доля")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=4, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_count_distributions(frames: dict, path: Path) -> None:
    fig, axes = plt.subplots(len(frames), 4, figsize=(16, 3.8 * len(frames)))
    axes = np.atleast_2d(axes)
    for r, (group, df) in enumerate(frames.items()):
        for c, ((col, label), color) in enumerate(zip(CATEGORIES, CATEGORY_COLORS)):
            ax = axes[r][c]
            ax.hist(np.log10(df[col] + 1), bins=25, color=color)
            ax.set_title(f"{group}: {label}", fontsize=9)
            ax.set_xlabel("log10(число транскриптов + 1)")
            ax.set_ylabel("Число аннотаций")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def top_tables(df: pd.DataFrame, group: str) -> None:
    cols = ["accession", "organism", "mrna_known", "mrna_predicted",
            "lncrna_known", "lncrna_predicted", "frac_predicted_of_mrna"]
    df = df.copy()
    df["known_total"] = df["mrna_known"] + df["lncrna_known"]
    df.sort_values("known_total", ascending=False).head(20)[cols + ["known_total"]].to_csv(
        REPORT_DIR / f"top_most_complete_{group}.csv", index=False)
    df[df["lncrna_total"] == 0][cols].to_csv(REPORT_DIR / f"no_lncrna_{group}.csv", index=False)
    df[(df["mrna_total"] > 0) & (df["mrna_known"] == 0)][cols].to_csv(
        REPORT_DIR / f"only_predicted_mrna_{group}.csv", index=False)


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main() -> None:
    global REPORT_DIR
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--limit", type=int, default=None, help="обработать только первые N сборок каждой группы (для проверки)")
    parser.add_argument("--workers", type=int, default=4, help="сколько сборок обрабатывать параллельно (по умолчанию 4)")
    parser.add_argument("--keep-gff", action="store_true", help="не удалять скачанные GFF3 (data/gff/)")
    parser.add_argument("--only", nargs="*", default=None, help="обработать только эти accession (GCF_...)")
    parser.add_argument("--selected", action="store_true",
                        help="только виды, выбранные на этапе 3; результаты пишутся в reports/stage2_selected/")
    args = parser.parse_args()
    if args.selected:
        REPORT_DIR = Path("reports/stage2_selected")

    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)

    frames, summaries, failures = {}, {}, []
    for group in GROUPS:
        targets = load_targets(group)
        if args.only:
            targets = [t for t in targets if t["accession"] in set(args.only)]
        if args.selected:
            sel = set(pd.read_csv(f"reports/stage3/{group}_selected_species.csv")["accession"])
            targets = [t for t in targets if t["accession"] in sel]
        if args.limit:
            targets = targets[: args.limit]
        print(f"[{group}] сборок с RefSeq-аннотацией к обработке: {len(targets)}")

        records = []
        with ThreadPoolExecutor(max_workers=max(args.workers, 1)) as pool:
            futures = {pool.submit(process_assembly, t, args.keep_gff): t for t in targets}
            for i, future in enumerate(as_completed(futures), 1):
                t = futures[future]
                try:
                    records.append(future.result())
                    status = "ok"
                except Exception as exc:  # одна сломанная сборка не должна остановить всё
                    failures.append((group, t["accession"], str(exc)))
                    status = f"ОШИБКА: {exc}"
                print(f"  [{group} {i}/{len(targets)}] {t['accession']} {t['organism']}: {status}")

        if not records:
            print(f"[{group}] нет данных, пропускаю")
            continue
        df = records_to_frame(records)
        frames[group] = df
        summaries[group] = summary_table(df)

        df.to_csv(REPORT_DIR / f"counts_per_assembly_{group}.csv", index=False)
        summaries[group].to_csv(REPORT_DIR / f"summary_{group}.csv", index=False)
        top_tables(df, group)

        types = Counter()
        for r in records:
            types.update(r["feature_types"])
        pd.DataFrame(types.most_common(), columns=["feature_type", "count"]).to_csv(
            REPORT_DIR / f"feature_types_{group}.csv", index=False)

    if failures:
        (PROCESSED_DIR / "stage2_failed.txt").write_text(
            "\n".join(f"{g}\t{acc}\t{err}" for g, acc, err in failures))
        print(f"\nНе удалось обработать {len(failures)} сборок, список: data/processed/stage2_failed.txt. "
              f"Запусти скрипт ещё раз, он досчитает недостающие.")

    if frames:
        pd.concat([t.assign(group=g) for g, t in summaries.items()]).to_csv(
            REPORT_DIR / "summary_all.csv", index=False)
        plot_totals(summaries, REPORT_DIR / "fig1_totals.png")
        plot_fractions(frames, REPORT_DIR / "fig2_fractions_per_assembly.png")
        plot_count_distributions(frames, REPORT_DIR / "fig3_count_distributions.png")

        for group, table in summaries.items():
            df = frames[group]
            print(f"\n=== {group}: {len(df)} аннотаций ===")
            print(table.to_string(index=False))
            print(f"Без единой lncRNA: {int((df['lncrna_total'] == 0).sum())}; "
                  f"без известных mRNA (только XM_): {int(((df['mrna_total'] > 0) & (df['mrna_known'] == 0)).sum())}; "
                  f"записей с несогласованным префиксом: {int(df['prefix_mismatch'].sum())}")
        print(f"\nГотово. Таблицы и графики: {REPORT_DIR}")


if __name__ == "__main__":
    main()
