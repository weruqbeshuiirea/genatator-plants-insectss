#!/usr/bin/env python3
"""Этап 3. Отбор видов для будущих датасетов по критериям качества.

Вход (из репозитория):
  reports/stage1/tables/assemblies_<группа>.csv    объединённые сборки этапа 1
  reports/stage2/counts_per_assembly_<группа>.csv  числа транскриптов этапа 2
  data/raw/assemblies_<группа>_taxon<id>.jsonl     (необязательно) сырые данные NCBI: contig N50, доля N, статус
Выход: reports/stage3/ (таблицы с причинами исключения, список выбранных видов, графики).

Запуск из корня репозитория:
    python stage3_selection/stage3_selection.py --group plants
    python stage3_selection/stage3_selection.py --group both
    python stage3_selection/stage3_selection.py --group plants --embryophyta-only   # без водорослей
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))
from pipeline_config import GROUPS, SELECTION  # noqa: E402

REPORT_DIR = REPO_ROOT / "reports" / "stage3"
PROCESSED_DIR = REPO_ROOT / "data" / "processed"
RAW_DIR = REPO_ROOT / "data" / "raw"


def _snake(name):
    return re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", name).lower()


def _norm(o):
    if isinstance(o, dict):
        return {_snake(k): _norm(v) for k, v in o.items()}
    if isinstance(o, list):
        return [_norm(v) for v in o]
    return o


def load_raw_extras(raw_path):
    """accession -> contig_n50, ungapped, total_len, assembly_status из сырого JSONL (если файл есть)."""
    out = {}
    if not Path(raw_path).exists():
        return out
    with open(raw_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            obj = json.loads(line)
            for r in (obj["reports"] if "reports" in obj else [obj]):
                r = _norm(r)
                st, ai = r.get("assembly_stats") or {}, r.get("assembly_info") or {}
                out[r["accession"]] = dict(
                    contig_n50=st.get("contig_n50"),
                    total_ungapped_length=st.get("total_ungapped_length"),
                    total_sequence_length=st.get("total_sequence_length"),
                    assembly_status=ai.get("assembly_status"),
                )
    return out


def build_candidates(assemblies, counts, extras):
    """Только сборки с RefSeq-аннотацией (GCF_ + аннотация), с числами этапа 2 и доп. полями NCBI."""
    asm = assemblies[assemblies["has_refseq_annotation"]].copy()
    asm["accession"] = asm["accessions"].apply(
        lambda s: next((a for a in str(s).split(";") if a.startswith("GCF_")), str(s).split(";")[0]))
    keep = ["accession", "mrna_known", "mrna_predicted", "mrna_other", "mrna_total",
            "lncrna_known", "lncrna_predicted", "lncrna_total"]
    df = asm.merge(counts[keep], on="accession", how="left")
    ex = pd.DataFrame.from_dict(extras, orient="index").rename_axis("accession").reset_index() if extras else \
        pd.DataFrame(columns=["accession", "contig_n50", "total_ungapped_length", "total_sequence_length", "assembly_status"])
    df = df.merge(ex, on="accession", how="left")
    for c in ("contig_n50", "total_ungapped_length", "total_sequence_length"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["contig_n50_eff"] = df["contig_n50"].fillna(df["scaffold_n50"])      # запасной вариант: scaffold N50
    df["n_fraction"] = 1 - df["total_ungapped_length"] / df["total_sequence_length"].where(df["total_sequence_length"] > 0)
    df["genome_size"] = df["total_length"]
    df["genus"] = df["species_approx"].astype(str).str.split().str[0]
    return df


def select_species(df, S, model_acc, allowed_accessions=None):
    """Применяет критерии. Возвращает df с колонками reason_excluded (пусто = выбрана) и selected.
    Модельный организм не исключается по качеству, но причина фиксируется в model_would_fail."""
    df = df.copy()
    checks = [
        ("not_in_taxon_filter", (~df.accession.isin(allowed_accessions)) if allowed_accessions is not None
         else pd.Series(False, index=df.index)),
        ("no_stage2_counts", df.mrna_total.isna()),
        ("assembly_level", (~df.is_chromosome_or_complete.astype(bool)) if S["require_chromosome_or_complete"]
         else pd.Series(False, index=df.index)),
        ("atypical", df.is_atypical.fillna(False).astype(bool) if S["exclude_atypical"]
         else pd.Series(False, index=df.index)),
        ("not_current", df.assembly_status.notna() & df.assembly_status.ne("current")),
        ("few_mrna", df.mrna_total.fillna(0) < S["min_mrna_transcripts"]),
        ("few_lncrna", df.lncrna_total.fillna(0) < S["min_lncrna_transcripts"]),
        ("low_contig_n50", df.contig_n50_eff.notna() & (df.contig_n50_eff < S["min_contig_n50"])),
        ("too_many_N", df.n_fraction.notna() & (df.n_fraction > S["max_n_fraction"])),
        ("too_large", df.genome_size > S["max_genome_size_gb"] * 1e9),
    ]
    reasons = pd.Series("", index=df.index)
    for why, m in checks:
        reasons = reasons.mask((reasons == "") & m.fillna(False), why)
    is_model = df.accession.eq(model_acc)
    df["model_would_fail"] = reasons.where(is_model, "")
    reasons = reasons.mask(is_model, "")
    df["is_model"] = is_model

    order = df.assign(_r=reasons).sort_values(
        ["is_model", "level_rank", "contig_n50_eff", "release_date"],
        ascending=[False, False, False, False], na_position="last")
    ok = order[order._r == ""]
    if S["one_per_species"]:
        dup = ok.duplicated("species_approx", keep="first")
        reasons.loc[ok[dup].index] = "duplicate_species"
        ok = ok[~dup]
    if S["max_per_genus"]:
        cap = (ok.groupby("genus").cumcount() >= S["max_per_genus"]) & ~ok.is_model
        reasons.loc[ok[cap].index] = "genus_cap"
        ok = ok[~cap]
    df["reason_excluded"] = reasons
    df["selected"] = df.index.isin(ok.index)
    return df


def fetch_lineage(tax_ids, cache):
    """tax_id -> order/family/genus через `datasets summary taxonomy` с кэшем. При ошибке возвращает пустую таблицу."""
    if Path(cache).exists():
        return pd.read_csv(cache, dtype={"tax_id": str})
    rows = {}
    ids = sorted({str(int(t)) for t in tax_ids if pd.notna(t)})
    try:
        for i in range(0, len(ids), 200):
            out = subprocess.run(["datasets", "summary", "taxonomy", "taxon", *ids[i:i + 200], "--as-json-lines"],
                                 capture_output=True, text=True, check=True).stdout
            for line in out.splitlines():
                if not line.strip():
                    continue
                obj = json.loads(line)
                for it in (obj["reports"] if "reports" in obj else [obj]):
                    t = it.get("taxonomy", it)
                    cl = _norm(t).get("classification", {})
                    rows[str(t.get("tax_id"))] = {r: (cl.get(r) or {}).get("name") for r in ("class", "order", "family", "genus")}
    except Exception as exc:  # без таксономии отбор всё равно работает (род берётся из названия)
        print(f"[предупреждение] таксономия не получена: {exc!r}")
        return pd.DataFrame(columns=["tax_id", "class", "order", "family", "genus_ncbi"])
    t = pd.DataFrame.from_dict(rows, orient="index").rename_axis("tax_id").reset_index().rename(columns={"genus": "genus_ncbi"})
    t.to_csv(cache, index=False)
    return t


def fetch_taxon_accessions(taxon):
    out = subprocess.run(["datasets", "summary", "genome", "taxon", str(taxon), "--assembly-source", "all",
                          "--limit", "all", "--as-json-lines"], capture_output=True, text=True, check=True).stdout
    acc = set()
    for line in out.splitlines():
        if line.strip():
            obj = json.loads(line)
            for r in (obj["reports"] if "reports" in obj else [obj]):
                acc.add(r["accession"])
                if r.get("paired_accession"):
                    acc.add(r["paired_accession"])
    return acc


def run_group(group, embryophyta_only=False, use_lineage=True):
    cfg = GROUPS[group]
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    t1 = REPO_ROOT / "reports" / "stage1" / "tables" / f"assemblies_{group}.csv"
    if not t1.exists():
        t1 = PROCESSED_DIR / f"assemblies_{group}.csv"
    assemblies = pd.read_csv(t1)
    counts = pd.read_csv(REPO_ROOT / "reports" / "stage2" / f"counts_per_assembly_{group}.csv")
    extras = load_raw_extras(RAW_DIR / f"assemblies_{group}_taxon{cfg['taxon']}.jsonl")
    print(f"[{group}] сырые данные NCBI: {'есть' if extras else 'нет (N50 и доля N не применяются полностью)'}")
    df = build_candidates(assemblies, counts, extras)
    allowed = fetch_taxon_accessions(3193) if (group == "plants" and embryophyta_only) else None
    res = select_species(df, SELECTION, cfg["model_accession"], allowed)
    assert res.loc[res.accession == cfg["model_accession"], "selected"].all(), "модельный организм не выбран"

    if use_lineage:
        lin = fetch_lineage(res.tax_id.unique(), PROCESSED_DIR / f"lineage_{group}.csv")
        if len(lin):
            res = res.merge(lin.astype({"tax_id": res.tax_id.dtype}), on="tax_id", how="left")
    res.to_csv(REPORT_DIR / f"{group}_candidates_with_reasons.csv", index=False)
    cols = [c for c in ["accession", "organism", "tax_id", "class", "order", "family", "genus", "assembly_level",
                        "contig_n50_eff", "genome_size", "n_fraction", "mrna_known", "mrna_predicted", "mrna_total",
                        "lncrna_total", "refseq_annotation_provider", "release_date", "is_model"] if c in res.columns]
    sel = res[res.selected][cols]
    sel.to_csv(REPORT_DIR / f"{group}_selected_species.csv", index=False)
    reasons = res.reason_excluded.replace("", "SELECTED").value_counts().rename_axis("reason").reset_index(name="n")
    reasons.to_csv(REPORT_DIR / f"{group}_exclusion_reasons.csv", index=False)
    sel.genus.value_counts().rename_axis("genus").reset_index(name="n_species").to_csv(
        REPORT_DIR / f"{group}_selected_by_genus.csv", index=False)
    for rank in ("order", "family"):
        if rank in sel.columns and sel[rank].notna().any():
            sel[rank].value_counts().rename_axis(rank).reset_index(name="n_species").to_csv(
                REPORT_DIR / f"{group}_selected_by_{rank}.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(14, max(4, 0.32 * len(reasons))))
    r = reasons.iloc[::-1]
    axes[0].barh(r.reason, r.n, color="#4c78a8")
    for i, v in enumerate(r.n):
        axes[0].text(v, i, f" {v}", va="center")
    axes[0].set_title(f"{group}: кандидаты (RefSeq-аннотированные сборки) и причины исключения")
    key = "order" if "order" in sel.columns and sel["order"].notna().any() else "genus"
    top = sel[key].value_counts().head(25).iloc[::-1]
    axes[1].barh(top.index.astype(str), top.values, color="#72b7b2")
    axes[1].set_title(f"{group}: выбранные виды по {'отрядам' if key == 'order' else 'родам'} (n={len(sel)})")
    fig.tight_layout()
    fig.savefig(REPORT_DIR / f"{group}_selection_overview.png", dpi=200)
    plt.close(fig)
    print(f"\n=== {group}: кандидатов {len(res)}, выбрано {len(sel)} ===")
    print(reasons.to_string(index=False))
    fails = res[res.is_model & (res.model_would_fail != "")]
    if len(fails):
        print("Модельный организм включён принудительно; критерий, который он не прошёл:", fails.model_would_fail.tolist())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--group", choices=["plants", "insects", "both"], default="both")
    ap.add_argument("--embryophyta-only", action="store_true", help="растения: только наземные (без водорослей)")
    ap.add_argument("--no-lineage", action="store_true", help="не запрашивать таксономию в NCBI")
    a = ap.parse_args()
    for g in (["plants", "insects"] if a.group == "both" else [a.group]):
        run_group(g, a.embryophyta_only, not a.no_lineage)


if __name__ == "__main__":
    main()
