#!/usr/bin/env python3
"""Этап 4. Автоматическое создание датасетов Gene Finding и Gene Segmentation для группы.

Вход: reports/stage3/<группа>_selected_species.csv (этап 3). Выход: data/datasets/<группа>/ (в git не хранится).

Роли видов (pipeline_config.GROUPS[...]["eval_species"] и MULTI):
  * модельный вид: все хромосомы кроме отложенной -> train, отложенная -> validation (как у человека);
  * виды NTv3/Tiberius val -> validation-species / val-multi-specie, test -> test-species / test-multi-specie
    (в обучение не попадают никогда);
  * остальные -> train-multi-specie (при --multi: подмножество MULTI["max_train_species"] разных порядков).
Каждый вид пишется отдельными файлами и после успеха помечается в <out>/.done/ - сборка возобновляется после обрыва.

Запуск из корня репозитория:
    python stage4_build/build_datasets.py --group plants --limit-species 3     # отладка
    python stage4_build/build_datasets.py --group plants --multi               # мультивидовая выборка
"""
import argparse
import json
import shutil
import sys
import time
import traceback
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO_ROOT))
from pipeline_config import GROUPS, DATASET as D, MULTI  # noqa: E402
from ncbi_utils import download_assembly, read_seq_report, iter_fasta, ORGANELLE_LOCATIONS  # noqa: E402
from gff_utils import (parse_gff3, gene_finding_targets, segmentation_labels, mark_representative,  # noqa: E402
                       revcomp, TARGET_NAMES, SEG_CLASSES)
from writers import write_gene_finding_block, SegWriter  # noqa: E402


def species_role(organism, cfg):
    low = str(organism).lower()
    for role in ("val", "test"):
        if any(low.startswith(n.lower()) for n in cfg["eval_species"][role]):
            return role
    return "train"


def choose_species(sel, cfg, multi, limit):
    """Порядок обработки: модельный вид, отложенные виды (val, test), затем обучающие."""
    sel = sel.copy()
    sel["role"] = [species_role(o, cfg) for o in sel.organism]
    model = sel[sel.accession == cfg["model_accession"]].assign(role="model")
    evals = sel[sel.role.isin(["val", "test"]) & (sel.accession != cfg["model_accession"])]
    train = sel[(sel.role == "train") & (sel.accession != cfg["model_accession"])]
    if MULTI.get("exclude_eval_genera"):
        train = train[~train.genus.isin(set(evals.genus))]
    if multi:
        train = train[train.genome_size <= MULTI["max_genome_gb"] * 1e9]
        n = MULTI["max_train_species"]
        if n:                                                    # по кругу берём лучшие сборки из разных порядков
            groups = {o: g.sort_values("contig_n50_eff", ascending=False).accession.tolist()
                      for o, g in train.groupby("order")}
            picked = []
            while len(picked) < n and any(groups.values()):
                for o in sorted(groups):
                    if groups[o] and len(picked) < n:
                        picked.append(groups[o].pop(0))
            train = train[train.accession.isin(picked)]
    out = pd.concat([model, evals, train])
    return out.head(limit) if limit else out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--group", required=True, choices=list(GROUPS))
    ap.add_argument("--out", default=None, help="по умолчанию data/datasets/<группа>")
    ap.add_argument("--work", default=str(REPO_ROOT / "data" / "downloads"))
    ap.add_argument("--limit-species", type=int, default=None, help="для отладки: первые N видов (модель всегда первая)")
    ap.add_argument("--multi", action="store_true", help="мультивидовая выборка: подмножество обучающих видов (см. MULTI)")
    ap.add_argument("--no-resume", action="store_true", help="пересобрать всё, игнорируя метки .done")
    ap.add_argument("--keep", action="store_true", help="не удалять скачанные геномы")
    a = ap.parse_args()

    cfg = GROUPS[a.group]
    sel = pd.read_csv(REPO_ROOT / "reports" / "stage3" / f"{a.group}_selected_species.csv")
    plan = choose_species(sel, cfg, a.multi, a.limit_species).reset_index(drop=True)
    out = Path(a.out) if a.out else REPO_ROOT / "data" / "datasets" / a.group
    sfx = cfg["suffix"]
    gf, sg, done_dir = out / "gene_finding" / "data", out / "gene_segmentation" / "data", out / ".done"
    done_dir.mkdir(parents=True, exist_ok=True)
    B = D["block_size_bp"]
    print(f"[{a.group}] видов к обработке: {len(plan)} ({plan.role.value_counts().to_dict()})", flush=True)
    failures = []

    for idx, row in plan.iterrows():
        acc, role = row.accession, row.role
        marker = done_dir / f"{acc}.json"
        if marker.exists() and not a.no_resume:
            print("пропуск (уже собрано):", acc, row.organism, flush=True)
            continue
        part = f"part-{idx:05d}.parquet"
        seg_w = {}

        def seg(cfgname):                                        # один файл на вид и набор, как part-NNNNN у эталона
            if cfgname not in seg_w:
                (sg / cfgname).mkdir(parents=True, exist_ok=True)
                seg_w[cfgname] = SegWriter(str(sg / cfgname / part))
            return seg_w[cfgname]

        t0 = time.time()
        try:
            p = download_assembly(acc, a.work)
            rep = read_seq_report(p["seqreport"])
            txs = parse_gff3(p["gff"])
            rep_ids = mark_representative(txs)
            by_chrom = {}
            for t in txs:
                by_chrom.setdefault(t.chrom, []).append(t)
            heldout = ({k for k, v in rep.items() if v["chr_name"] in cfg["heldout_chr_names"]}
                       if role == "model" else set())
            if role == "model" and not heldout:
                raise RuntimeError(f"не нашли отложенные хромосомы {cfg['heldout_chr_names']} в {acc}")
            n_blocks = 0
            for chrom, seq in iter_fasta(p["fna"]):
                info = rep.get(chrom, {})
                if (info.get("location") or "") in ORGANELLE_LOCATIONS:
                    continue                                     # органеллы пропускаем
                r = info.get("role") or ("assembled-molecule" if chrom.startswith("NC_") else "scaffold")
                if r != "assembled-molecule" and (D.get("only_assembled_molecules", True) or len(seq) < D["min_scaffold_len"]):
                    continue                                     # нехромосомные скаффолды пропускаем
                if role == "model":
                    split = "validation" if chrom in heldout else "train"
                else:
                    split = {"val": "validation-species", "test": "test-species", "train": "train"}[role]
                if set(seq) - set("ACGTN"):
                    seq = "".join(ch if ch in "ACGTN" else "N" for ch in seq)
                ctx = by_chrom.get(chrom, [])
                for b0 in range(0, len(seq), B):                 # gene finding: блоки <= B
                    b1 = min(b0 + B, len(seq))
                    T = gene_finding_targets(ctx, b0, b1, D["boundary_width_nt"], D["boundary_decay"])
                    fname = f"{acc}__{chrom}__{b0:012d}_{b1:012d}.parquet"
                    meta = dict(genome=acc, split=split, chrom=chrom, chrom_length=len(seq), target_names=TARGET_NAMES,
                                full_chromosome_target_built_before_slicing=True, start=b0, end=b1,
                                sequence_length=b1 - b0, target_shape=[b1 - b0, 12], block_size_bp=B, parquet_file=fname)
                    d = gf / split / (f"{idx:05d}" if split == "train" else "")
                    d.mkdir(parents=True, exist_ok=True)
                    write_gene_finding_block(d / fname, seq[b0:b1], T, meta)
                    n_blocks += 1
                for t in ctx:                                    # segmentation: по транскриптам
                    dna = seq[t.start - 1:t.end]
                    if dna.count("N") > D["seg_max_n_fraction"] * len(dna):
                        continue
                    lab = segmentation_labels(t)
                    if D["seg_orientation"] == "transcript" and t.strand == "-":
                        dna, lab = revcomp(dna), lab[::-1].copy()

                    def _cid(x):                                 # "|" - разделитель полей, а в id NCBI он встречается
                        x = str(x)
                        return x if "|" not in x else x.split("-", 1)[0] + "-" + x.split("|")[-1]
                    md = f"{_cid(t.uid)}|{_cid(t.gene_id)}|{t.ttype}|{t.strand}|{acc}|{chrom}|{t.start}:{t.end}"
                    st = int(t.uid in rep_ids)
                    if split == "validation":
                        seg(f"val-{sfx}").add(dna, lab, md, st)
                    elif split == "validation-species":
                        seg("val-multi-specie").add(dna, lab, md, st)
                    elif split == "test-species":
                        seg("test-multi-specie").add(dna, lab, md, st)
                    else:
                        seg("train-multi-specie").add(dna, lab, md, st)
                        if role == "model":
                            seg(f"train-{sfx}").add(dna, lab, md, st)
            for w in seg_w.values():
                w.close()
            marker.write_text(json.dumps(dict(accession=acc, organism=row.organism, role=role, part=part,
                                              n_transcripts=len(txs), n_blocks=n_blocks), ensure_ascii=False))
            print("built", acc, row.organism, f"[{role}]", len(txs), "transcripts,", f"{(time.time() - t0) / 60:.1f} мин,",
                  f"геном {row.genome_size / 1e6:.0f} Мб; {idx + 1}/{len(plan)}", flush=True)
        except Exception as exc:                                 # один сломанный вид не должен остановить всю сборку
            for w in seg_w.values():
                try:
                    w.close()
                except Exception:
                    pass
            for cfgname in seg_w:                                # частично записанные файлы этого вида удаляем
                (sg / cfgname / part).unlink(missing_ok=True)
            failures.append((acc, row.organism, str(exc)))
            print("ОШИБКА", acc, row.organism, exc, flush=True)
            traceback.print_exc()
        finally:
            if not a.keep:
                shutil.rmtree(Path(a.work) / acc, ignore_errors=True)

    done = [json.loads(f.read_text()) for f in sorted(done_dir.glob("*.json"))]
    json.dump(dict(group=a.group, species=done, failures=failures, config=D, multi=MULTI if a.multi else None,
                   heldout=cfg["heldout_chr_names"], eval_species=cfg["eval_species"],
                   model=cfg["model_accession"], seg_classes=SEG_CLASSES),
              open(out / "build_manifest.json", "w"), indent=1, ensure_ascii=False)
    print(f"готово: {len(done)} видов собрано, ошибок: {len(failures)}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
