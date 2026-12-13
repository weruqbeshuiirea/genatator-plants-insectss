"""Обёртки над NCBI Datasets CLI для этапа 4: скачивание сборки, sequence report, чтение FASTA."""
import glob
import json
import os
import re
import shutil
import subprocess
import time
import zipfile
from pathlib import Path

ORGANELLE_LOCATIONS = {"Mitochondrion", "Plastid", "Chloroplast", "Plasmid", "Kinetoplast",
                       "Apicoplast", "Nucleomorph", "Chromatophore"}


def run(cmd, retries=3, wait=10):
    last = ""
    for i in range(retries):
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0:
            return r.stdout
        last = r.stderr
        time.sleep(wait * (i + 1))
    raise RuntimeError(f"command failed: {' '.join(cmd)}\n{last[:500]}")


def download_assembly(acc, outdir, include="genome,gff3,seq-report"):
    """Скачивает и распаковывает сборку. Возвращает dict путей: fna, gff, seqreport, dir."""
    outdir = Path(outdir) / acc
    if not list(outdir.glob("*.fna")):
        outdir.mkdir(parents=True, exist_ok=True)
        z = outdir / "pkg.zip"
        run(["datasets", "download", "genome", "accession", acc, "--include", include,
             "--filename", str(z), "--no-progressbar"])
        with zipfile.ZipFile(z) as zf:
            for n in zf.namelist():
                base = os.path.basename(n)
                if base.endswith((".fna", ".gff", "sequence_report.jsonl")):
                    with zf.open(n) as src, open(outdir / base, "wb") as dst:
                        shutil.copyfileobj(src, dst)
        z.unlink()
    g = lambda pat: (glob.glob(str(outdir / pat)) or [None])[0]
    return dict(fna=g("*.fna"), gff=g("*.gff"), seqreport=g("sequence_report.jsonl"), dir=outdir)


def _snake(name):
    return re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", name).lower()


def read_seq_report(path):
    """accession -> dict(chr_name, role, location, length). Поля читаются через .get (формат NCBI может меняться)."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path) as fh:
        for l in fh:
            if not l.strip():
                continue
            j = {_snake(k): v for k, v in json.loads(l).items()}    # NCBI отдаёт camelCase (chrName) -> snake_case
            rec = dict(chr_name=j.get("chr_name"), role=j.get("role"),
                       location=j.get("assigned_molecule_location_type"), length=int(j.get("length", 0) or 0))
            for k in ("refseq_accession", "genbank_accession"):
                if j.get(k):
                    out[j[k]] = rec
    return out


def iter_fasta(path):
    """Потоково читает FASTA -> (seqid, SEQ_UPPER). Мягкая маскировка NCBI (строчные буквы) снимается .upper()."""
    name, chunks = None, []
    with open(path) as fh:
        for l in fh:
            if l.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name, chunks = l[1:].split()[0], []
            else:
                chunks.append(l.strip())
    if name is not None:
        yield name, "".join(chunks).upper()
