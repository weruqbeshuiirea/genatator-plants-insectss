#!/usr/bin/env python3
"""Этап 4. Автоматическое создание датасетов Gene Finding и Gene Segmentation для группы.

Вход: reports/stage3/<группа>_selected_species.csv (этап 3). Выход: data/datasets/<группа>/ (в git не хранится).
Запуск из корня репозитория:
    python stage4_build/build_datasets.py --group plants --limit-species 3     # отладка
    python stage4_build/build_datasets.py --group plants
Перед полным запуском сверьте формат с эталоном: python stage4_build/compare_with_reference.py
"""
import argparse
import json
import shutil
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO_ROOT))
from pipeline_config import GROUPS, DATASET as D  # noqa: E402
from ncbi_utils import download_assembly, read_seq_report, iter_fasta, ORGANELLE_LOCATIONS  # noqa: E402
from gff_utils import (parse_gff3, gene_finding_targets, segmentation_labels, mark_representative,  # noqa: E402
                       revcomp, TARGET_NAMES, SEG_CLASSES)
from writers import write_gene_finding_block, SegWriter  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--group", required=True, choices=list(GROUPS))
    ap.add_argument("--out", default=None, help="по умолчанию data/datasets/<группа>")
    ap.add_argument("--work", default=str(REPO_ROOT / "data" / "downloads"))
    ap.add_argument("--limit-species", type=int, default=None, help="для отладки: первые N видов (модель всегда первая)")
    ap.add_argument("--keep", action="store_true", help="не удалять скачанные геномы")
    a = ap.parse_args()

    cfg = GROUPS[a.group]
    sel = pd.read_csv(REPO_ROOT / "reports" / "stage3" / f"{a.group}_selected_species.csv")
    if a.limit_species:
        sel = pd.concat([sel[sel.accession == cfg["model_accession"]],
                         sel[sel.accession != cfg["model_accession"]]]).head(a.limit_species)
    out = Path(a.out) if a.out else REPO_ROOT / "data" / "datasets" / a.group
    sfx = cfg["suffix"]
    gf, sg = out / "gene_finding", out / "gene_segmentation"
    (sg / "data").mkdir(parents=True, exist_ok=True)
    gf.mkdir(parents=True, exist_ok=True)
    B = D["block_size_bp"]
    seg_w = {k: SegWriter(str(sg / "data" / f"{k}.parquet")) for k in (f"train-{sfx}", "train-multi-specie", f"val-{sfx}")}
    manifest, shard, counters = [], {"train": 0, "validation": 0}, {"train": 0, "validation": 0}

    for _, row in sel.iterrows():
        acc, is_model = row.accession, row.accession == cfg["model_accession"]
        p = download_assembly(acc, a.work)
        rep = read_seq_report(p["seqreport"])
        txs = parse_gff3(p["gff"])
        rep_ids = mark_representative(txs)
        by_chrom = {}
        for t in txs:
            by_chrom.setdefault(t.chrom, []).append(t)
        heldout = {k for k, v in rep.items() if v["chr_name"] in cfg["heldout_chr_names"]} if is_model else set()
        if is_model and not heldout:
            raise SystemExit(f"не нашли отложенные хромосомы {cfg['heldout_chr_names']} в {acc}")
        for chrom, seq in iter_fasta(p["fna"]):
            info = rep.get(chrom, {})
            if (info.get("location") or "") in ORGANELLE_LOCATIONS:
                continue                                         # органеллы пропускаем
            role = info.get("role") or ("assembled-molecule" if chrom.startswith("NC_") else "scaffold")
            if role != "assembled-molecule" and (D.get("only_assembled_molecules", True) or len(seq) < D["min_scaffold_len"]):
                continue                                         # нехромосомные скаффолды пропускаем
            split = "validation" if chrom in heldout else "train"
            if set(seq) - set("ACGTN"):
                seq = "".join(ch if ch in "ACGTN" else "N" for ch in seq)
            ctx = by_chrom.get(chrom, [])
            for b0 in range(0, len(seq), B):                     # gene finding: блоки <= B
                b1 = min(b0 + B, len(seq))
                T = gene_finding_targets(ctx, b0, b1, D["boundary_width_nt"], D["boundary_decay"])
                fname = f"{acc}__{chrom}__{b0:012d}_{b1:012d}.parquet"     # как в эталоне: <геном>__<хромосома>__<старт>_<конец>
                meta = dict(genome=acc, split=split, chrom=chrom, chrom_length=len(seq), target_names=TARGET_NAMES,
                            full_chromosome_target_built_before_slicing=True, start=b0, end=b1,
                            sequence_length=b1 - b0, target_shape=[b1 - b0, 12], block_size_bp=B, parquet_file=fname)
                d = gf / "data" / split / (f"{shard[split]:05d}" if split == "train" else "")
                d.mkdir(parents=True, exist_ok=True)
                write_gene_finding_block(d / fname, seq[b0:b1], T, meta)
                counters[split] += 1
                if counters[split] % 100 == 0:
                    shard[split] += 1
            for t in ctx:                                        # segmentation: по транскриптам
                dna = seq[t.start - 1:t.end]
                if dna.count("N") > D["seg_max_n_fraction"] * len(dna):
                    continue
                lab = segmentation_labels(t)
                if D["seg_orientation"] == "transcript" and t.strand == "-":
                    dna, lab = revcomp(dna), lab[::-1].copy()
                # как в эталоне: идентификаторы с префиксами rna-/gene-; символ "|" (разделитель полей) в идентификаторах NCBI
                # встречается (rna-gnl|JCVI|mRNA.AT1G02228.1), поэтому оставляем последнюю часть после "|"
                def _cid(x):
                    x = str(x)
                    return x if "|" not in x else x.split("-", 1)[0] + "-" + x.split("|")[-1]
                md = f"{_cid(t.uid)}|{_cid(t.gene_id)}|{t.ttype}|{t.strand}|{acc}|{chrom}|{t.start}:{t.end}"
                st = int(t.uid in rep_ids)
                if split == "validation":
                    seg_w[f"val-{sfx}"].add(dna, lab, md, st)
                else:
                    seg_w["train-multi-specie"].add(dna, lab, md, st)
                    if is_model:
                        seg_w[f"train-{sfx}"].add(dna, lab, md, st)
        manifest.append(dict(accession=acc, organism=row.organism, n_transcripts=len(txs), is_model=bool(is_model)))
        print("built", acc, row.organism, len(txs), "transcripts", flush=True)
        if not a.keep:
            shutil.rmtree(p["dir"], ignore_errors=True)

    for w in seg_w.values():
        w.close()
    json.dump(dict(group=a.group, species=manifest, config=D, heldout=cfg["heldout_chr_names"],
                   model=cfg["model_accession"], seg_classes=SEG_CLASSES), open(out / "build_manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
