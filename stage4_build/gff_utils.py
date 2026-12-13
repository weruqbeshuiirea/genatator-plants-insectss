"""Разбор NCBI GFF3 и построение разметки (targets / labels).

Модуль зависит только от numpy -> можно тестировать без сети и без pyarrow.
Координаты в GFF: 1-based, включительно. Внутри построителей targets: 0-based, [start, end).
"""
import gzip
from collections import defaultdict
from dataclasses import dataclass, field
from urllib.parse import unquote

import numpy as np

def tx_class(ftype, gene_biotype=None):
    """mRNA | lnc_RNA | None. Класс определяется типом признака И gene_biotype родительского гена (замечание руководителя):
    mRNA - тип `mRNA`, ген protein_coding; lnc_RNA - тип `lnc_RNA`/`lncRNA`, ген lncRNA; в новых/перенесённых аннотациях
    тип может быть просто `transcript` - тогда решает gene_biotype (lncRNA -> lnc_RNA, protein_coding -> mRNA).
    ncRNA, misc_RNA, pseudogene-транскрипты и прочее в датасеты не входят. gene_biotype=None - у гена нет атрибута."""
    bt = gene_biotype or ""
    if ftype == "mRNA":
        return "mRNA" if bt in ("", "protein_coding") else None
    if ftype in ("lnc_RNA", "lncRNA"):
        return "lnc_RNA" if bt in ("", "lncRNA") else None
    if ftype == "transcript":
        return {"lncRNA": "lnc_RNA", "protein_coding": "mRNA"}.get(bt)
    return None


TX_TYPES = {"mRNA", "lnc_RNA", "lncRNA", "transcript"}   # типы, которые парсер просматривает
KNOWN_PREFIX = ("NM_", "NR_")           # curated RefSeq
PREDICTED_PREFIX = ("XM_", "XR_")       # модели Gnomon / EGAP


def open_text(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def parse_attrs(s):
    d = {}
    for kv in s.strip().split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = unquote(v)
    return d


def status_of(tid):
    """known / predicted / other по префиксу RefSeq-аксессиона."""
    if tid.startswith(KNOWN_PREFIX):
        return "known"
    if tid.startswith(PREDICTED_PREFIX):
        return "predicted"
    return "other"


@dataclass
class Transcript:
    uid: str                 # ID из GFF (rna-XM_...)
    tid: str                 # transcript_id (XM_..., NM_...)
    gene_id: str
    ttype: str               # mRNA | lnc_RNA
    chrom: str
    strand: str              # + | -
    start: int               # 1-based
    end: int                 # 1-based, включительно
    exons: list = field(default_factory=list)
    cds: list = field(default_factory=list)

    @property
    def status(self):
        return status_of(self.tid)

    @property
    def exon_len(self):
        return sum(e - s + 1 for s, e in self.exons)

    @property
    def cds_len(self):
        return sum(e - s + 1 for s, e in self.cds)


def parse_gff3(path, tx_types=TX_TYPES):
    """Возвращает список Transcript (только типы из tx_types, только с экзонами)."""
    tx, exons, cds = {}, defaultdict(list), defaultdict(list)
    gene_bt, generic = {}, set()          # ID гена -> gene_biotype; транскрипты типа `transcript`
    with open_text(path) as fh:
        for line in fh:
            if not line.strip() or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            seq, _src, typ, s, e, _sc, strand, _ph, at = f
            if typ in ("gene", "pseudogene"):
                a = parse_attrs(at)
                gene_bt[a.get("ID", "")] = a.get("gene_biotype") or a.get("gene_type") or ""
            elif typ in tx_types:
                a = parse_attrs(at)
                cls = tx_class(typ, gene_bt.get(a.get("Parent", "").split(",")[0]))
                uid = a.get("ID")
                if not cls or uid is None:
                    continue
                tid = a.get("transcript_id") or a.get("Name") or (uid[4:] if uid.startswith("rna-") else uid)
                tx[uid] = Transcript(uid, tid, a.get("Parent", ""), cls, seq, strand, int(s), int(e))
                if typ == "transcript":
                    generic.add(uid)
            elif typ in ("exon", "CDS"):
                a = parse_attrs(at)
                target = exons if typ == "exon" else cds
                for p in a.get("Parent", "").split(","):
                    if p:
                        target[p].append((int(s), int(e)))
    out = []
    for uid, t in tx.items():
        t.exons = sorted(set(exons.get(uid, [])))
        t.cds = sorted(set(cds.get(uid, [])))
        if not t.exons or t.strand not in "+-":
            continue
        if uid in generic and t.ttype == "mRNA" and not t.cds:     # `transcript` у protein_coding без CDS - не mRNA
            continue
        # границы транскрипта = внешние границы экзонов (как в карточке GENATATOR)
        t.start, t.end = t.exons[0][0], max(e for _, e in t.exons)
        out.append(t)
    return out


def count_categories(transcripts):
    """Этап 2: {(ttype, status): n}."""
    c = defaultdict(int)
    for t in transcripts:
        c[(t.ttype, t.status)] += 1
    return dict(c)


# ----------------------------------------------------------------- gene finding
CH = {"primary": (0, 2, 4), "mrna": (6, 8, 10)}  # (tss, polya, body); +strand = base, -strand = base+1
TARGET_NAMES = [
    "primary_tss_+", "primary_tss_-", "primary_polya_+", "primary_polya_-",
    "intragenic_regions_+", "intragenic_regions_-",
    "mrna_tss_+", "mrna_tss_-", "mrna_polya_+", "mrna_polya_-",
    "mrna_intragenic_regions_+", "mrna_intragenic_regions_-",
]


def _stamp_boundary(T, ch, pos, b0, b1, width, trunc, decay):
    lo, hi = max(b0, pos - trunc), min(b1, pos + trunc + 1)
    if lo >= hi:
        return
    d = np.abs(np.arange(lo, hi) - pos).astype(np.float32)
    v = np.exp(-d / width) if decay == "exp" else np.exp(-(d ** 2) / (2 * width ** 2))
    seg = T[lo - b0:hi - b0, ch]
    np.maximum(seg, v.astype(np.float32), out=seg)


def gene_finding_targets(transcripts, b0, b1, width=10.0, decay="exp", trunc_mult=8):
    """Targets (L, 12) для блока [b0, b1) (0-based). transcripts - только mRNA/lnc_RNA одной хромосомы.

    +: TSS = левая граница, polyA = правая. -: TSS = правая граница, polyA = левая.
    Границы: 1.0 в точке и exp(-d/width) вокруг (максимум по изоформам), тело: бинарное объединение.
    ВАЖНО: форму затухания (exp vs gauss) и width сверить с эталонным датасетом (scripts/compare_with_reference.py).
    """
    L = b1 - b0
    T = np.zeros((L, 12), np.float32)
    trunc = int(trunc_mult * width)
    for t in transcripts:
        s, e = t.start - 1, t.end          # [s, e)
        if e + trunc <= b0 or s - trunc >= b1:
            continue
        k = 0 if t.strand == "+" else 1
        tss_pos, end_pos = (s, e - 1) if t.strand == "+" else (e - 1, s)
        groups = ["primary"] + (["mrna"] if t.ttype == "mRNA" else [])
        for g in groups:
            c_tss, c_end, c_body = (c + k for c in CH[g])
            _stamp_boundary(T, c_tss, tss_pos, b0, b1, width, trunc, decay)
            _stamp_boundary(T, c_end, end_pos, b0, b1, width, trunc, decay)
            lo, hi = max(s, b0), min(e, b1)
            if lo < hi:
                T[lo - b0:hi - b0, c_body] = 1.0
    return T


# ----------------------------------------------------------------- segmentation
SEG_CLASSES = ["5UTR", "exon", "intron", "3UTR", "CDS"]


def segmentation_labels(t):
    """Метки (L, 5) uint8 по порядку SEG_CLASSES в геномной (+) ориентации; L = end - start + 1."""
    L = t.end - t.start + 1
    lab = np.zeros((L, 5), np.uint8)
    off = t.start
    lab[:, 2] = 1                                   # intron по умолчанию
    exon = np.zeros(L, bool)
    for s, e in t.exons:
        exon[s - off:e - off + 1] = True
    cds = np.zeros(L, bool)
    for s, e in t.cds:
        cds[s - off:e - off + 1] = True
    lab[exon, 1] = 1
    lab[exon, 2] = 0
    lab[cds, 4] = 1
    if t.cds:
        pos = np.arange(L)
        c_lo, c_hi = min(s for s, _ in t.cds) - off, max(e for _, e in t.cds) - off
        left = exon & ~cds & (pos < c_lo)
        right = exon & ~cds & (pos > c_hi)
        if t.strand == "+":
            lab[left, 0], lab[right, 3] = 1, 1
        else:
            lab[left, 3], lab[right, 0] = 1, 1
    return lab


def mark_representative(transcripts):
    """status=1 для репрезентативной изоформы гена: mRNA - самая длинная CDS, lncRNA - наибольшая суммарная длина экзонов."""
    by_gene = defaultdict(list)
    for t in transcripts:
        by_gene[(t.gene_id, t.ttype)].append(t)
    rep = set()
    for (_g, ttype), ts in by_gene.items():
        key = (lambda x: (x.cds_len, x.exon_len)) if ttype == "mRNA" else (lambda x: x.exon_len)
        rep.add(max(ts, key=key).uid)
    return rep


_COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq):
    return seq.translate(_COMP)[::-1]
