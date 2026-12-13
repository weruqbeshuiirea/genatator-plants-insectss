"""Тест логики на синтетическом геноме (без сети и pyarrow): python tests/test_synthetic.py"""
import sys, tempfile, os
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "stage4_build"))
sys.path.insert(0, os.path.join(ROOT, "stage3_selection"))
sys.path.insert(0, ROOT)
import numpy as np
from gff_utils import *

GFF = """##gff-version 3
chr1\tRefSeq\tgene\t101\t400\t.\t+\t.\tID=gene-A
chr1\tGnomon\tmRNA\t101\t400\t.\t+\t.\tID=rna-XM_1;Parent=gene-A;transcript_id=XM_1
chr1\tGnomon\texon\t101\t150\t.\t+\t.\tID=e1;Parent=rna-XM_1
chr1\tGnomon\texon\t201\t250\t.\t+\t.\tID=e2;Parent=rna-XM_1
chr1\tGnomon\texon\t351\t400\t.\t+\t.\tID=e3;Parent=rna-XM_1
chr1\tGnomon\tCDS\t121\t150\t.\t+\t0\tID=c1;Parent=rna-XM_1
chr1\tGnomon\tCDS\t201\t250\t.\t+\t0\tID=c2;Parent=rna-XM_1
chr1\tGnomon\tCDS\t351\t380\t.\t+\t0\tID=c3;Parent=rna-XM_1
chr1\tBestRefSeq\tmRNA\t101\t300\t.\t+\t.\tID=rna-NM_2;Parent=gene-A;transcript_id=NM_2
chr1\tBestRefSeq\texon\t101\t150\t.\t+\t.\tParent=rna-NM_2
chr1\tBestRefSeq\texon\t251\t300\t.\t+\t.\tParent=rna-NM_2
chr1\tBestRefSeq\tCDS\t121\t150\t.\t+\t0\tParent=rna-NM_2
chr1\tGnomon\tlnc_RNA\t601\t800\t.\t-\t.\tID=rna-XR_3;Parent=gene-B;transcript_id=XR_3
chr1\tGnomon\texon\t601\t650\t.\t-\t.\tParent=rna-XR_3
chr1\tGnomon\texon\t751\t800\t.\t-\t.\tParent=rna-XR_3
chr1\tGnomon\ttRNA\t900\t950\t.\t+\t.\tID=rna-trna;Parent=gene-C
chr1\tGnomon\texon\t900\t950\t.\t+\t.\tParent=rna-trna
chr3\tGnomon\tlncRNA\t10\t90\t.\t+\t.\tID=rna-XR_5;Parent=gene-E;transcript_id=XR_5\nchr3\tGnomon\texon\t10\t40\t.\t+\t.\tParent=rna-XR_5\nchr3\tGnomon\texon\t61\t90\t.\t+\t.\tParent=rna-XR_5\nchr3\tFlyBase\tncRNA\t200\t260\t.\t+\t.\tID=rna-n1;Parent=gene-F;ncrna_class=lncRNA;Name=CR1\nchr3\tFlyBase\texon\t200\t260\t.\t+\t.\tParent=rna-n1\nchr3\tFlyBase\tncRNA\t300\t360\t.\t+\t.\tID=rna-n2;Parent=gene-G;ncrna_class=snoRNA\nchr3\tFlyBase\texon\t300\t360\t.\t+\t.\tParent=rna-n2\nchr2\tGnomon\tmRNA\t10\t60\t.\t-\t.\tID=rna-XM_4;Parent=gene-D;transcript_id=XM_4
chr2\tGnomon\texon\t10\t30\t.\t-\t.\tParent=rna-XM_4
chr2\tGnomon\texon\t41\t60\t.\t-\t.\tParent=rna-XM_4
chr2\tGnomon\tCDS\t15\t30\t.\t-\t0\tParent=rna-XM_4
chr2\tGnomon\tCDS\t41\t55\t.\t-\t0\tParent=rna-XM_4
chr4\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-H;gene_biotype=lncRNA
chr4\tRefSeq\ttranscript\t10\t90\t.\t+\t.\tID=rna-NR_7;Parent=gene-H;transcript_id=NR_7
chr4\tRefSeq\texon\t10\t90\t.\t+\t.\tParent=rna-NR_7
chr4\tRefSeq\tgene\t200\t260\t.\t+\t.\tID=gene-I;gene_biotype=pseudogene
chr4\tRefSeq\tmRNA\t200\t260\t.\t+\t.\tID=rna-XM_8;Parent=gene-I;transcript_id=XM_8
chr4\tRefSeq\texon\t200\t260\t.\t+\t.\tParent=rna-XM_8
"""
p = tempfile.mktemp(suffix=".gff"); open(p, "w").write(GFF)
tx = {t.tid: t for t in parse_gff3(p)}
assert set(tx) == {"XM_1", "NM_2", "XR_3", "XM_4", "XR_5", "NR_7"}, tx.keys()   # tRNA, ncRNA и mRNA гена-псевдогена отфильтрованы; transcript гена lncRNA учтён
assert tx["XR_5"].ttype == "lnc_RNA" and tx["NR_7"].ttype == "lnc_RNA" and tx["NR_7"].status == "known"
assert count_categories(list(tx.values())) == {("mRNA", "predicted"): 2, ("mRNA", "known"): 1, ("lnc_RNA", "predicted"): 2, ("lnc_RNA", "known"): 1}
assert tx["NM_2"].status == "known" and tx["XR_3"].status == "predicted"

# representative: у гена A самая длинная CDS у XM_1 (110) против NM_2 (30)
rep = mark_representative(list(tx.values())); assert rep == {"rna-XM_1", "rna-XR_3", "rna-XM_4", "rna-XR_5", "rna-NR_7"}, rep

# --- segmentation (+)
lab = segmentation_labels(tx["XM_1"]); off = 101
def at(pos): return lab[pos - off]
assert at(101).tolist() == [1, 1, 0, 0, 0]          # 5'UTR экзон
assert at(121).tolist() == [0, 1, 0, 0, 1]          # CDS
assert at(170).tolist() == [0, 0, 1, 0, 0]          # интрон
assert at(390).tolist() == [0, 1, 0, 1, 0]          # 3'UTR
assert not (lab[:, 1] & lab[:, 2]).any() and not (lab[:, 4] & ~lab[:, 1]).any()
# --- segmentation (-): 5'UTR справа
lab = segmentation_labels(tx["XM_4"]); off = 10
assert lab[58 - off].tolist() == [1, 1, 0, 0, 0] and lab[10 - off].tolist() == [0, 1, 0, 1, 0]
# lncRNA без CDS/UTR
l = segmentation_labels(tx["XR_3"]); assert l[:, [0, 3, 4]].sum() == 0 and l[:, 1].sum() == 100

# --- gene finding
T = gene_finding_targets([t for t in tx.values() if t.chrom == "chr1"], 0, 1000)
assert T.shape == (1000, 12)
assert T[100, 0] == 1.0 and abs(T[110, 0] - np.exp(-1)) < 1e-6          # TSS(+) = левая граница, затухание
assert T[399, 2] == 1.0                                                  # polyA(+) = правая
assert T[799, 1] == 1.0 and T[600, 3] == 1.0                             # lncRNA(-): TSS справа, polyA слева
assert T[700, 5] == 1 and T[700, 11] == 0                                # lncRNA: только в 'primary', не в mrna
assert T[200, 4] == 1 and T[200, 10] == 1 and T[500, 4] == 0             # тело
assert (T[:, 6:12] <= T[:, 0:6]).all() and T.min() >= 0 and T.max() <= 1
# блок со сдвигом: тот же сигнал, что и в целом
T2 = gene_finding_targets([t for t in tx.values() if t.chrom == "chr1"], 90, 500)
assert np.array_equal(T2, T[90:500])
# влияние границы за пределами блока: TSS в 100, блок начинается в 105
T3 = gene_finding_targets([t for t in tx.values() if t.chrom == "chr1"], 105, 500); assert np.array_equal(T3, T[105:500])
assert revcomp("AACGTN") == "NACGTT"

# ------------------------------------------------------------------ этап 3: логика отбора
import pandas as pd
from stage3_selection import select_species
from pipeline_config import SELECTION as S

def row(acc, org, lvl=3, mrna=20000, n50=5e6, atyp=False, size=1e9, ungap=None, level_ok=True, rel="2024-01-01", status=None):
    return dict(accession=acc, organism=org, species_approx=" ".join(org.split()[:2]), genus=org.split()[0],
                is_chromosome_or_complete=level_ok, is_atypical=atyp, level_rank=lvl, mrna_total=mrna, lncrna_total=100,
                contig_n50_eff=n50, genome_size=size, n_fraction=ungap, assembly_status=status, release_date=rel)
df = pd.DataFrame([
    row("GCF_M", "Model one", mrna=100, n50=10, atyp=True),               # модель: не проходит, но включается
    row("GCF_1", "Aaa bbb"), row("GCF_2", "Aaa bbb", lvl=4),              # дубликат вида: остаётся лучшая (complete, lvl 4)
    row("GCF_3", "Ccc ddd", mrna=100),                                     # мало mRNA
    row("GCF_4", "Eee fff", level_ok=False),                               # не уровень хромосом
    row("GCF_5", "Ggg hhh", atyp=True),                                    # atypical
    row("GCF_6", "Iii jjj", n50=5e4),                                      # низкий N50
    row("GCF_7", "Kkk lll", ungap=0.3),                                    # много N
    row("GCF_8", "Mmm nnn", size=6e9),                                     # слишком большой
    row("GCF_9", "Ooo ppp", status="suspended"),                           # не current
] + [row(f"GCF_G{i}", f"Genus sp{i}", n50=1e6 + i) for i in range(12)])   # 12 видов одного рода, лимит 10
res = select_species(df, dict(S), "GCF_M").set_index("accession")
assert res.loc["GCF_M", "selected"] and res.loc["GCF_M", "model_would_fail"] == "atypical"
assert res.loc["GCF_2", "selected"] and res.loc["GCF_1", "reason_excluded"] == "duplicate_species"
want = {"GCF_3": "few_mrna", "GCF_4": "assembly_level", "GCF_5": "atypical", "GCF_6": "low_contig_n50",
        "GCF_7": "too_many_N", "GCF_8": "too_large", "GCF_9": "not_current"}
for k, v in want.items(): assert res.loc[k, "reason_excluded"] == v, (k, res.loc[k, "reason_excluded"])
g = res[res.index.str.startswith("GCF_G")]
assert g.selected.sum() == S["max_per_genus"] and (g[~g.selected].reason_excluded == "genus_cap").all()
assert res.loc["GCF_G11", "selected"] and not res.loc["GCF_G0", "selected"]   # остаются виды с лучшим N50
print("ALL TESTS PASSED")
