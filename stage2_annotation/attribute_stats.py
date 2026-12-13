#!/usr/bin/env python
"""Статистика типов признаков и атрибутов в GFF3 (ответ на замечание про типы транскриптов).

Для каждой сборки считает, сколько встречается транскриптов каждого типа (mRNA, transcript, lnc_RNA, lncRNA, ncRNA, ...)
в разрезе: gene_biotype родительского гена, ncrna_class, префикса идентификатора (NM_/NR_/XM_/XR_/другой).

Примеры:
    python stage2_annotation/attribute_stats.py --group plants --only GCF_000001735.4 GCF_000001215.4
    python stage2_annotation/attribute_stats.py --group insects --limit 5
    python stage2_annotation/attribute_stats.py --gff path/to/file.gff --name test      # на готовом файле
Результат: reports/stage2/attribute_stats_<group>.csv и сводка по типам на экран."""
import argparse, csv, glob, gzip, os, re, shutil, subprocess, sys, zipfile
from collections import Counter
from pathlib import Path
from urllib.parse import unquote

SKIP = {"exon", "CDS", "gene", "pseudogene", "region", "five_prime_UTR", "three_prime_UTR", "start_codon", "stop_codon",
        "cDNA_match", "match", "repeat_region", "sequence_feature", "origin_of_replication", "centromere", "telomere",
        "enhancer", "promoter", "regulatory_region", "biological_region", "D_loop", "mobile_genetic_element", "STS"}
ID_RE = re.compile(r"^(NM|NR|XM|XR|NP|XP|YP)_")


def attrs(s):
    d = {}
    for kv in s.strip().split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1); d[k] = unquote(v)
    return d


def stats_for_gff(path, name):
    gene_bt = {}                       # ID гена -> gene_biotype
    cnt = Counter()
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            typ, at = f[2], f[8]
            if typ in ("gene", "pseudogene"):
                a = attrs(at)
                gene_bt[a.get("ID", "")] = a.get("gene_biotype") or a.get("gene_type") or "NA"
                continue
            if typ in SKIP:
                continue
            a = attrs(at)
            parent = a.get("Parent", "").split(",")[0]
            if not parent.startswith(("gene-", "gene")) and parent not in gene_bt:
                continue                # дочерние признаки транскриптов (exon-, cds-) нас не интересуют
            tid = a.get("transcript_id") or a.get("ID") or ""
            tid = tid.split("|")[-1]
            m = ID_RE.match(tid)
            cnt[(name, typ, gene_bt.get(parent, "NA"), a.get("ncrna_class", ""), m.group(1) if m else "other")] += 1
    return cnt


def download_gff(acc, outdir):
    outdir.mkdir(parents=True, exist_ok=True)
    z = outdir / f"{acc}.zip"
    subprocess.run(["datasets", "download", "genome", "accession", acc, "--include", "gff3", "--filename", str(z)],
                   check=True, stdout=subprocess.DEVNULL)
    with zipfile.ZipFile(z) as zf:
        for n in zf.namelist():
            if n.endswith((".gff", ".gff3")):
                zf.extract(n, outdir / acc); path = outdir / acc / n
    z.unlink()
    return path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", choices=["plants", "insects"])
    ap.add_argument("--only", nargs="*"); ap.add_argument("--limit", type=int)
    ap.add_argument("--gff"); ap.add_argument("--name", default="test")
    ap.add_argument("--selected", action="store_true", help="брать только виды, выбранные на этапе 3")
    a = ap.parse_args()
    total = Counter()
    if a.gff:
        total += stats_for_gff(a.gff, a.name); group = a.name
    else:
        group = a.group
        import pandas as pd
        if a.selected:
            accs = pd.read_csv(f"reports/stage3/{group}_selected_species.csv")["accession"].tolist()
        else:
            accs = pd.read_csv(f"reports/stage2/counts_per_assembly_{group}.csv").iloc[:, 0].tolist()
        if a.only: accs = a.only
        if a.limit: accs = accs[:a.limit]
        tmp = Path("data/gff_stats")
        for i, acc in enumerate(accs, 1):
            print(f"[{i}/{len(accs)}] {acc}", flush=True)
            try:
                p = download_gff(acc, tmp); total += stats_for_gff(p, acc)
            except Exception as e:
                print("  пропуск:", e)
            shutil.rmtree(tmp / acc, ignore_errors=True)
    out = Path("reports/stage2"); out.mkdir(parents=True, exist_ok=True)
    f = out / f"attribute_stats_{group}.csv"
    with open(f, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["assembly", "feature_type", "gene_biotype", "ncrna_class", "id_prefix", "n"])
        for k, n in sorted(total.items()): w.writerow(list(k) + [n])
    agg = Counter()
    for (_, typ, bt, nc, pre), n in total.items(): agg[(typ, bt, nc, pre)] += n
    print(f"\n{'тип признака':14}{'gene_biotype':22}{'ncrna_class':14}{'префикс':8}{'число':>10}")
    for (typ, bt, nc, pre), n in sorted(agg.items(), key=lambda x: -x[1])[:40]:
        print(f"{typ:14}{bt:22}{nc:14}{pre:8}{n:>10}")
    print("\nсохранено:", f)

if __name__ == "__main__":
    main()
