## Этапы 3 и 4 (добавить в README репозитория)

Параметры, которые нужно согласовать с преподавателем (отложенные хромосомы, пороги отбора, формат), лежат в `pipeline_config.py`.

### Этап 3: отбор видов
Вход: `reports/stage1/tables/assemblies_<группа>.csv`, `reports/stage2/counts_per_assembly_<группа>.csv`
(и, если есть, сырые данные `data/raw/*.jsonl` для contig N50 и доли N).

    python stage3_selection/stage3_selection.py --group both
    python stage3_selection/stage3_selection.py --group plants --embryophyta-only   # без водорослей

Выход (`reports/stage3/`): `<группа>_candidates_with_reasons.csv` (причина исключения каждой сборки),
`<группа>_selected_species.csv`, `<группа>_exclusion_reasons.csv`, распределения по родам/отрядам, график.

### Этап 4: сборка датасетов
    python stage4_build/compare_with_reference.py                         # сверка формата с эталоном GENATATOR
    python stage4_build/build_datasets.py --group plants --limit-species 3   # отладка
    python stage4_build/build_datasets.py --group plants
    python stage4_build/validate_datasets.py --dir data/datasets/plants

Результаты пишутся в `data/datasets/<группа>/` (в git не хранятся).

### Тесты
    python tests/test_stage3_stage4.py
