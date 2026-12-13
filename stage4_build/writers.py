"""Запись parquet (нужен pyarrow). Схема должна совпадать с эталоном: проверить scripts/compare_with_reference.py."""
import json
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq


def nested_array(M):
    """(L, C) -> large_list<fixed_size_list<float>[C]> с одной строкой (как в эталоне GENATATOR на человеке)."""
    L, C = M.shape
    inner = pa.FixedSizeListArray.from_arrays(pa.array(M.reshape(-1)), C)
    return pa.LargeListArray.from_arrays(pa.array([0, L], type=pa.int64()), inner)


def write_gene_finding_block(path, dna, targets, meta):
    tbl = pa.table({"dna_sequence": pa.array([dna], type=pa.large_string()),
                    "targets": nested_array(targets.astype(np.float32)),
                    "metadata": pa.array([json.dumps(meta)], type=pa.large_string())})
    pq.write_table(tbl, path, compression="zstd")


def labels_array(M):
    """(L, 5) -> list<list<double>> с одной строкой: ровно как в эталонном датасете сегментации (val-human)."""
    L, C = M.shape
    inner = pa.ListArray.from_arrays(pa.array(np.arange(0, L * C + 1, C, dtype=np.int32)),
                                     pa.array(M.reshape(-1).astype(np.float64)))
    return pa.ListArray.from_arrays(pa.array([0, L], type=pa.int32()), inner)


class SegWriter:
    """Пакетная запись сегментационного датасета: dna_sequence, labels, metadata, status."""
    def __init__(self, path, batch=2000):
        self.path, self.batch, self.buf, self.w = path, batch, [], None

    def add(self, dna, labels, metadata, status):
        self.buf.append((dna, labels, metadata, status))
        if len(self.buf) >= self.batch:
            self.flush()

    def flush(self):
        if not self.buf:
            return
        dna, lab, md, st = zip(*self.buf)
        arrs = [labels_array(l) for l in lab]
        labels = pa.concat_arrays(arrs)
        tbl = pa.table({"dna_sequence": pa.array(dna, type=pa.string()), "labels": labels,
                        "metadata": pa.array(md, type=pa.string()), "status": pa.array(st, type=pa.int64())})
        if self.w is None:
            self.w = pq.ParquetWriter(self.path, tbl.schema, compression="zstd")
        self.w.write_table(tbl)
        self.buf = []

    def close(self):
        self.flush()
        if self.w:
            self.w.close()
