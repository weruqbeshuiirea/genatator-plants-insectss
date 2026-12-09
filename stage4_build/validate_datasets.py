#!/usr/bin/env python
"""Программная проверка готовых датасетов. Пример: python stage4_build/validate_datasets.py --dir data/datasets/plants
Падает с кодом 1 при ошибках."""
import argparse, glob, json, sys
from pathlib import Path
import numpy as np, pyarrow.parquet as pq

ap = argparse.ArgumentParser(); ap.add_argument("--dir", required=True); ap.add_argument("--sample", type=int, default=50)
a = ap.parse_args(); root = Path(a.dir); errors = []
def err(m): errors.append(m); print("ERROR:", m)

# ---- gene finding
files = sorted(glob.glob(str(root / "gene_finding/data/**/*.parquet"), recursive=True))
chroms = {"train": set(), "validation": set()}
rng = np.random.default_rng(0)
for f in files:
    split = "validation" if "validation" in Path(f).parts else "train"
    m = json.loads(pq.read_table(f, columns=["metadata"]).column(0)[0].as_py())
    chroms[split].add((m["genome"], m["chrom"]))
    if m["split"] != split: err(f"{f}: split в metadata != папка")
for f in rng.choice(files, min(a.sample, len(files)), replace=False) if files else []:
    t = pq.read_table(f).to_pydict(); dna, T, m = t["dna_sequence"][0], np.asarray(t["targets"][0], np.float32), json.loads(t["metadata"][0])
    if T.shape != (len(dna), 12): err(f"{f}: форма targets {T.shape} != ({len(dna)}, 12)")
    if set(dna) - set("ACGTN"): err(f"{f}: недопустимые символы в ДНК")
    if len(dna) != m["end"] - m["start"] or len(dna) > m["block_size_bp"]: err(f"{f}: длина блока не согласована с metadata")
    if T.min() < 0 or T.max() > 1: err(f"{f}: targets вне [0,1]")
    if np.any(T[:, 6:12] > T[:, 0:6] + 1e-6): err(f"{f}: mRNA-каналы превышают объединённые")
    for b in (4, 5, 10, 11):
        if not set(np.unique(T[:, b])) <= {0.0, 1.0}: err(f"{f}: канал {b} (тело) не бинарный")
    for ch in (0, 1, 2, 3):
        if T[:, ch].max() > 0 and abs(T[:, ch].max() - 1) > 1e-6: err(f"{f}: канал {ch} не достигает 1.0")
leak = chroms["train"] & chroms["validation"]
if leak: err(f"утечка: хромосомы и в train, и в validation: {leak}")
print(f"gene_finding: {len(files)} блоков, train chroms={len(chroms['train'])}, val chroms={len(chroms['validation'])}")

# ---- segmentation
for f in sorted(glob.glob(str(root / "gene_segmentation/data/*.parquet"))):
    pf = pq.ParquetFile(f); n = 0; genes_rep = {}
    for batch in pf.iter_batches(batch_size=500):
        d = batch.to_pydict()
        for dna, lab, md, st in zip(d["dna_sequence"], d["labels"], d["metadata"], d["status"]):
            n += 1; p = md.split("|")
            if len(p) != 7: err(f"{f}: metadata {md}"); continue
            s, e = map(int, p[6].split(":"))
            L = np.asarray(lab, np.uint8)
            if L.shape != (len(dna), 5) or len(dna) != e - s + 1: err(f"{f}:{md}: длина/форма"); continue
            if set(dna) - set("ACGT"): err(f"{f}:{md}: символы вне ACGT")
            u5, ex, it, u3, cds = L.T
            if np.any(ex & it): err(f"{f}:{md}: exon и intron пересекаются")
            if np.any(cds & ~ex.astype(bool)): err(f"{f}:{md}: CDS вне экзона")
            if np.any((u5 | u3) & ~ex.astype(bool)) or np.any((u5 | u3) & cds): err(f"{f}:{md}: UTR вне экзона или пересекает CDS")
            if np.any(~(ex | it).astype(bool)): err(f"{f}:{md}: позиции без exon/intron")
            if p[2] == "lnc_RNA" and (cds.any() or u5.any() or u3.any()): err(f"{f}:{md}: lncRNA с CDS/UTR")
            genes_rep.setdefault((p[1], p[2]), 0); genes_rep[(p[1], p[2])] += st
    bad = [g for g, c in genes_rep.items() if c != 1]
    if bad: err(f"{f}: у {len(bad)} генов число status=1 != 1, напр. {bad[:3]}")
    print(f"{Path(f).name}: {n} транскриптов, генов {len(genes_rep)}")
print("OK" if not errors else f"{len(errors)} ошибок"); sys.exit(1 if errors else 0)
