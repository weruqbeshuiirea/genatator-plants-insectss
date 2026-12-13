"""Общие параметры этапов 3 и 4. Всё, что нужно согласовать с преподавателем, меняется здесь."""

GROUPS = {
    "plants": dict(
        taxon="33090",                         # Viridiplantae, как на этапе 1
        model_accession="GCF_000001735.4",     # Arabidopsis thaliana, TAIR10.1
        heldout_chr_names=["4"],               # ПРЕДЛОЖЕНИЕ, согласовать
        suffix="arabidopsis",
    ),
    "insects": dict(
        taxon="50557",                         # Insecta
        model_accession="GCF_000001215.4",     # Drosophila melanogaster, Release 6 plus ISO1 MT
        heldout_chr_names=["2L"],              # ПРЕДЛОЖЕНИЕ, согласовать
        suffix="drosophila",
    ),
}

# Этап 3: критерии качества. Определение RefSeq-аннотации: GCF_ + блок аннотации (271 и 436 на этапе 1).
SELECTION = dict(
    require_chromosome_or_complete=True,
    exclude_atypical=True,
    min_mrna_transcripts=5000,      # берётся из таблиц этапа 2 (mrna_total)
    min_lncrna_transcripts=0,       # lncRNA есть не у всех; 0 = не отсекаем, но показываем в отчёте
    min_contig_n50=100_000,         # применяется, если есть сырые данные NCBI (data/raw), иначе scaffold N50
    max_n_fraction=0.10,            # 1 - ungapped/total; применяется, если есть сырые данные
    max_genome_size_gb=5.0,         # практическое ограничение памяти и времени
    max_per_genus=10,               # баланс таксонов; None = без ограничения
    one_per_species=True,           # дедупликация копий (НЕ критерий качества)
)

# Этап 4: формат датасетов (сверить с эталоном: stage4_build/compare_with_reference.py)
DATASET = dict(
    block_size_bp=10_000_000,
    boundary_width_nt=10,
    boundary_decay="exp",           # exp | gauss
    min_scaffold_len=100_000,       # короткие нехромосомные скаффолды пропускаем
    seg_orientation="genomic",      # genomic | transcript; в эталоне (human) проверено: геномная ориентация
    seg_max_n_fraction=0.0,
)
