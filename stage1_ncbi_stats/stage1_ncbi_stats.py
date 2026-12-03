#!/usr/bin/env python3
"""Этап 1. Статистика геномных сборок растений и насекомых в NCBI.

Что делает скрипт:
  1. Скачивает метаданные всех сборок группы через NCBI Datasets CLI
     (datasets summary genome taxon ...), сохраняет сырой JSON Lines в data/raw/.
  2. Склеивает пары GCA_/GCF_ одной сборки в одну запись.
  3. Считает категории: всего, chromosome-level+complete, reference,
     с любой аннотацией, с RefSeq-аннотацией.
  4. Сохраняет таблицы (CSV) и графики (PNG) в reports/stage1/.

Запуск из корня репозитория:
    python stage1_ncbi_stats/stage1_ncbi_stats.py
    python stage1_ncbi_stats/stage1_ncbi_stats.py --refresh   # скачать заново
"""
import argparse
import json
import re
import subprocess
import sys
import time
from datetime import date
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = REPO_ROOT / "data" / "raw"
PROCESSED_DIR = REPO_ROOT / "data" / "processed"
REPORT_DIR = REPO_ROOT / "reports" / "stage1"

# NCBI Taxonomy ID: Viridiplantae (растения) и Insecta (насекомые)
GROUPS = {"plants": "33090", "insects": "50557"}

# Ранг уровня сборки: чем выше, тем лучше
LEVEL_RANK = {"contig": 1, "scaffold": 2, "chromosome": 3, "complete genome": 4}


# --------------------------------------------------------------------------
# 1. Скачивание
# --------------------------------------------------------------------------
def fetch_reports(taxon: str, raw_path: Path, refresh: bool = False, retries: int = 3,
                  extra_args=(), allow_empty: bool = False) -> None:
    """Скачивает метаданные сборок таксона в JSON Lines (extra_args: доп. флаги datasets)."""
    if raw_path.exists() and not refresh and (allow_empty or raw_path.stat().st_size > 0):
        print(f"[кэш] использую {raw_path}")
        return
    raw_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = raw_path.with_suffix(".tmp")
    cmd = [
        "datasets", "summary", "genome", "taxon", taxon,
        "--assembly-source", "all",
        "--as-json-lines",
        "--limit", "all",
        *extra_args,
    ]
    for attempt in range(1, retries + 1):
        print(f"[скачивание] попытка {attempt}/{retries}: {' '.join(cmd)}")
        with open(tmp_path, "w") as out:
            result = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, text=True)
        if result.returncode == 0 and (allow_empty or tmp_path.stat().st_size > 0):
            tmp_path.replace(raw_path)
            return
        print(f"  ошибка: {result.stderr.strip()[:300]}")
        time.sleep(10 * attempt)
    sys.exit(f"Не удалось скачать данные для таксона {taxon}. Проверь интернет и команду datasets.")


def load_reports(path: Path) -> list:
    """Читает JSON Lines. Поддерживает и формат с ключом 'reports'."""
    reports = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            obj = json.loads(line)
            if "reports" in obj:
                reports.extend(obj["reports"])
            else:
                reports.append(obj)
    return reports


# --------------------------------------------------------------------------
# 2. Разбор записей
# --------------------------------------------------------------------------
def _snake(name: str) -> str:
    """assemblyLevel -> assembly_level (ключи бывают и camelCase, и snake_case)."""
    return re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", name).lower()


def normalize_keys(obj):
    """Рекурсивно приводит все ключи JSON к snake_case."""
    if isinstance(obj, dict):
        return {_snake(k): normalize_keys(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [normalize_keys(v) for v in obj]
    return obj


def flatten(report: dict) -> dict:
    report = normalize_keys(report)
    info = report.get("assembly_info") or {}
    stats = report.get("assembly_stats") or {}
    ann = report.get("annotation_info") or {}
    org = report.get("organism") or {}
    gene_counts = (ann.get("stats") or {}).get("gene_counts") or {}
    accession = report["accession"]
    paired = report.get("paired_accession") or (info.get("paired_assembly") or {}).get("accession")
    return {
        "accession": accession,
        "paired_accession": paired,
        "is_refseq_record": report.get("source_database") == "SOURCE_DATABASE_REFSEQ"
        or accession.startswith("GCF_"),
        "assembly_level": (info.get("assembly_level") or "").lower(),
        "refseq_category": (info.get("refseq_category") or "").lower(),
        "assembly_status": info.get("assembly_status", ""),
        "is_atypical": bool((info.get("atypical") or {}).get("is_atypical")),
        "has_annotation": bool(ann),
        "annotation_provider": ann.get("provider", ""),
        "annotation_name": ann.get("name", ""),
        "annotation_pipeline": ann.get("pipeline", ""),
        "genes_total": gene_counts.get("total"),
        "genes_protein_coding": gene_counts.get("protein_coding"),
        "genes_non_coding": gene_counts.get("non_coding"),
        "tax_id": org.get("tax_id"),
        "organism": org.get("organism_name", ""),
        "release_date": info.get("release_date", ""),
        "assembly_name": info.get("assembly_name", ""),
        "total_length": int(stats.get("total_sequence_length") or 0),
        "contig_n50": stats.get("contig_n50"),
        "scaffold_n50": stats.get("scaffold_n50"),
    }


def assembly_key(row) -> str:
    """Общий ключ для пары GCA/GCF: меньшая из двух accession."""
    paired = row["paired_accession"]
    if isinstance(paired, str) and paired:
        return min(row["accession"], paired)
    return row["accession"]


def merge_pairs(records: pd.DataFrame, reference_accessions: set) -> pd.DataFrame:
    """Одна строка на сборку: GCA и GCF-версии одной сборки объединяются."""
    records = records.copy()
    records["assembly_key"] = records.apply(assembly_key, axis=1)
    records["level_rank"] = records["assembly_level"].map(LEVEL_RANK).fillna(0).astype(int)
    records["in_reference_list"] = records["accession"].isin(reference_accessions)
    # RefSeq-аннотация = у сборки есть аннотация и это RefSeq-запись (GCF_). Аннотация может быть
    # рассчитана конвейером NCBI (provider "NCBI RefSeq") или перенесена от авторов/баз данных
    # (например, FlyBase у Drosophila melanogaster, TAIR/Araport у Arabidopsis thaliana).
    records["refseq_annotation_flag"] = records["has_annotation"] & records["is_refseq_record"]
    records["refseq_ann_provider"] = records["annotation_provider"].where(records["refseq_annotation_flag"], "")
    records["refseq_ann_pipeline"] = records["annotation_pipeline"].where(records["refseq_annotation_flag"], "")

    grouped = records.groupby("assembly_key", sort=True)
    merged = grouped.agg(
        accessions=("accession", lambda s: ";".join(sorted(s))),
        organism=("organism", "first"),
        tax_id=("tax_id", "first"),
        assembly_name=("assembly_name", "first"),
        release_date=("release_date", lambda s: min([x for x in s if x], default="")),
        level_rank=("level_rank", "max"),
        has_refseq_record=("is_refseq_record", "any"),
        is_reference=("in_reference_list", "any"),
        is_reference_field=("refseq_category", lambda s: (s == "reference genome").any()),
        is_representative=("refseq_category", lambda s: (s == "representative genome").any()),
        has_any_annotation=("has_annotation", "any"),
        has_refseq_annotation=("refseq_annotation_flag", "any"),
        refseq_annotation_provider=("refseq_ann_provider", lambda s: next((x for x in s if x), "")),
        refseq_annotation_pipeline=("refseq_ann_pipeline", lambda s: next((x for x in s if x), "")),
        is_atypical=("is_atypical", "any"),
        total_length=("total_length", "max"),
        scaffold_n50=("scaffold_n50", "max"),
        genes_total=("genes_total", "max"),
    ).reset_index()

    rank_to_level = {v: k for k, v in LEVEL_RANK.items()}
    merged["assembly_level"] = merged["level_rank"].map(rank_to_level).fillna("unknown")
    merged["is_chromosome_or_complete"] = merged["level_rank"] >= LEVEL_RANK["chromosome"]
    merged["species_approx"] = merged["organism"].str.split().str[:2].str.join(" ")
    merged["release_year"] = pd.to_numeric(merged["release_date"].str[:4], errors="coerce")
    return merged


# --------------------------------------------------------------------------
# 3. Статистика
# --------------------------------------------------------------------------
def summary_table(df: pd.DataFrame) -> pd.DataFrame:
    total = len(df)
    chrom = df["is_chromosome_or_complete"]
    rows = [
        ("1. Всего сборок", total),
        ("2. Chromosome-level или complete", int(chrom.sum())),
        ("3. Референсные (reference genome, по фильтру --reference)", int(df["is_reference"].sum())),
        ("4. С любой аннотацией", int(df["has_any_annotation"].sum())),
        ("5. С RefSeq-аннотацией", int(df["has_refseq_annotation"].sum())),
        ("Доп.: RefSeq-аннотация от конвейера NCBI (provider = NCBI RefSeq)",
         int((df["has_refseq_annotation"] & df["refseq_annotation_provider"].str.contains("ncbi refseq", case=False, na=False)).sum())),
        ("Доп.: RefSeq-аннотация перенесена от авторов/баз данных",
         int((df["has_refseq_annotation"] & ~df["refseq_annotation_provider"].str.contains("ncbi refseq", case=False, na=False)).sum())),
        ("Доп.: reference по полю refseq_category (для сравнения)", int(df["is_reference_field"].sum())),
        ("Доп.: representative genome", int(df["is_representative"].sum())),
        ("Доп.: chromosome-level + любая аннотация", int((chrom & df["has_any_annotation"]).sum())),
        ("Доп.: chromosome-level + RefSeq-аннотация", int((chrom & df["has_refseq_annotation"]).sum())),
        ("Доп.: уникальных видов (по названию, приближённо)", int(df["species_approx"].nunique())),
        ("Доп.: видов с RefSeq-аннотацией", int(df.loc[df["has_refseq_annotation"], "species_approx"].nunique())),
        ("Доп.: атипичные сборки", int(df["is_atypical"].sum())),
    ]
    table = pd.DataFrame(rows, columns=["category", "count"])
    table["percent"] = (100 * table["count"] / max(total, 1)).round(1)
    return table


def level_table(df: pd.DataFrame) -> pd.DataFrame:
    t = df["assembly_level"].value_counts().rename_axis("assembly_level").reset_index(name="count")
    t["percent"] = (100 * t["count"] / max(len(df), 1)).round(1)
    return t


# --------------------------------------------------------------------------
# 4. Графики
# --------------------------------------------------------------------------
def plot_summary(tables: dict, path: Path) -> None:
    fig, axes = plt.subplots(1, len(tables), figsize=(8 * len(tables), 5))
    if len(tables) == 1:
        axes = [axes]
    for ax, (group, table) in zip(axes, tables.items()):
        main = table.iloc[:5][::-1]
        ax.barh(main["category"], main["count"], color="#4c78a8")
        xmax = max(main["count"].max(), 1)
        for i, (c, p) in enumerate(zip(main["count"], main["percent"])):
            ax.text(c + xmax * 0.01, i, f"{c} ({p:.1f}%)", va="center")
        ax.set_xlim(0, xmax * 1.6)
        ax.set_title(f"{group}: сборки в NCBI")
        ax.set_xlabel("Число сборок")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_levels(level_tables: dict, path: Path) -> None:
    order = ["complete genome", "chromosome", "scaffold", "contig"]
    fig, axes = plt.subplots(1, len(level_tables), figsize=(6 * len(level_tables), 4.5))
    if len(level_tables) == 1:
        axes = [axes]
    for ax, (group, t) in zip(axes, level_tables.items()):
        t = t.set_index("assembly_level").reindex(order).fillna(0)
        ax.bar(t.index, t["count"], color="#72b7b2")
        for i, c in enumerate(t["count"]):
            ax.text(i, c, f"{int(c)}", ha="center", va="bottom")
        ax.set_title(f"{group}: уровень сборки")
        ax.set_ylabel("Число сборок")
        ax.tick_params(axis="x", rotation=20)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_years(frames: dict, path: Path) -> None:
    fig, axes = plt.subplots(1, len(frames), figsize=(7 * len(frames), 4.5))
    if len(frames) == 1:
        axes = [axes]
    for ax, (group, df) in zip(axes, frames.items()):
        d = df.dropna(subset=["release_year"]).copy()
        if d.empty:
            ax.text(0.5, 0.5, "нет данных о дате выпуска", ha="center", va="center")
            ax.set_title(f"{group}: сборки по годам выпуска")
            ax.set_axis_off()
            continue
        d["release_year"] = d["release_year"].astype(int)
        counts = (
            d.groupby(["release_year", "is_chromosome_or_complete"]).size().unstack(fill_value=0)
        )
        counts = counts.reindex(columns=[False, True], fill_value=0)
        counts.columns = ["scaffold/contig", "chromosome/complete"]
        counts.plot(kind="bar", stacked=True, ax=ax, color=["#bab0ac", "#e45756"], width=0.85)
        ax.set_title(f"{group}: сборки по годам выпуска")
        ax.set_xlabel("Год")
        ax.set_ylabel("Число сборок")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def datasets_version() -> str:
    try:
        out = subprocess.run(["datasets", "--version"], capture_output=True, text=True)
        return (out.stdout or out.stderr).strip()
    except FileNotFoundError:
        return "datasets CLI не найден"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--refresh", action="store_true", help="скачать метаданные заново")
    args = parser.parse_args()

    for d in (RAW_DIR, PROCESSED_DIR, REPORT_DIR):
        d.mkdir(parents=True, exist_ok=True)

    summaries, levels, merged_frames = {}, {}, {}
    for group, taxon in GROUPS.items():
        raw_path = RAW_DIR / f"assemblies_{group}_taxon{taxon}.jsonl"
        fetch_reports(taxon, raw_path, refresh=args.refresh)
        reports = load_reports(raw_path)
        print(f"[{group}] записей в файле: {len(reports)}")

        # Официальный список reference-сборок: тот же фильтр, что на сайте NCBI
        ref_path = RAW_DIR / f"reference_{group}_taxon{taxon}.jsonl"
        fetch_reports(taxon, ref_path, refresh=args.refresh, extra_args=["--reference"], allow_empty=True)
        reference_accessions = {r["accession"] for r in load_reports(ref_path)}
        print(f"[{group}] reference-записей по фильтру --reference: {len(reference_accessions)}")

        records = pd.DataFrame([flatten(r) for r in reports])
        if (records["organism"] == "").all() or (records["assembly_level"] == "").all():
            first_keys = sorted(reports[0].keys()) if reports else []
            sys.exit(
                f"[{group}] Не удалось прочитать поля сборок (названия вида/уровня пустые). "
                f"Формат JSON отличается от ожидаемого. Ключи первой записи: {first_keys}. "
                f"Пришли первые 1500 символов файла {raw_path.name}."
            )
        merged = merge_pairs(records, reference_accessions)
        print(f"[{group}] уникальных сборок после склейки GCA/GCF: {len(merged)}")

        # Проверка: у RefSeq-записей должна быть аннотация
        gcf = records[records["is_refseq_record"]]
        print(f"[{group}] RefSeq-записей: {len(gcf)}, из них без annotationInfo: "
              f"{int((~gcf['has_annotation']).sum())}")

        merged.to_csv(PROCESSED_DIR / f"assemblies_{group}.csv", index=False)
        summaries[group] = summary_table(merged)
        levels[group] = level_table(merged)
        merged_frames[group] = merged

        summaries[group].to_csv(REPORT_DIR / f"summary_{group}.csv", index=False)
        levels[group].to_csv(REPORT_DIR / f"levels_{group}.csv", index=False)

    combined = pd.concat(
        [t.assign(group=g) for g, t in summaries.items()], ignore_index=True
    )[["group", "category", "count", "percent"]]
    combined.to_csv(REPORT_DIR / "summary_all.csv", index=False)

    run_info = {
        "run_date": date.today().isoformat(),
        "datasets_cli_version": datasets_version(),
        "taxa": GROUPS,
    }
    (REPORT_DIR / "run_info.json").write_text(json.dumps(run_info, indent=2, ensure_ascii=False))

    plot_summary(summaries, REPORT_DIR / "fig1_summary.png")
    plot_levels(levels, REPORT_DIR / "fig2_assembly_levels.png")
    try:
        plot_years(merged_frames, REPORT_DIR / "fig3_release_years.png")
    except Exception as exc:  # график 3 дополнительный, не должен ломать остальное
        print(f"[предупреждение] график fig3 не построен: {exc!r}")

    for group, table in summaries.items():
        print(f"\n=== {group} ===")
        print(table.to_string(index=False))
    print(f"\nГотово. Таблицы и графики: {REPORT_DIR}")


if __name__ == "__main__":
    main()
