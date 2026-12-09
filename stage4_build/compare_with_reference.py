#!/usr/bin/env python
"""Сверка нашего кода с эталонными датасетами GENATATOR на человеке: схема parquet, форма затухания границ, ориентация меток.
Скачивает ОДИН шард с HF (нужен huggingface_hub) и печатает, что нужно подправить в config/groups.yaml.
Использование: python scripts/compare_with_reference.py [--shard-path data/validation/hf_auto_shards/00000/<file>.parquet]"""
import argparse, json, numpy as np
from huggingface_hub import HfApi, hf_hub_download
import pyarrow.parquet as pq

ap = argparse.ArgumentParser(); ap.add_argument("--shard-path"); a = ap.parse_args()
repo = "AIRI-Institute/genatator-gene-finding-dataset"
path = a.shard_path or next(f for f in HfApi().list_repo_files(repo, repo_type="dataset") if f.startswith("data/validation/") and f.endswith(".parquet"))
local = hf_hub_download(repo, path, repo_type="dataset")
print("файл:", path); print("СХЕМА parquet (сравнить с writers.nested_array):"); print(pq.read_schema(local))
t = pq.read_table(local).to_pydict(); T = np.asarray(t["targets"][0], np.float32); print("targets shape/dtype:", T.shape, T.dtype)
print("metadata:", json.loads(t["metadata"][0]).keys())
# форма затухания: берём канал 0, находим пик 1.0 и смотрим соседей
ch = T[:, 0]; i = int(np.argmax(ch)); 
if ch[i] > 0:
    print("значения вокруг TSS (d=0..12):", np.round(ch[i:i + 13], 4))
    d = np.arange(13); print("exp(-d/10):  ", np.round(np.exp(-d / 10), 4)); print("gauss(s=10): ", np.round(np.exp(-d ** 2 / 200), 4))
seg_repo = "AIRI-Institute/genatator-gene-segmentation-dataset"
print("\nДля сегментации откройте val-human в `datasets` и проверьте: dtype labels, ориентацию '-' транскриптов (reverse-complement или нет).")
