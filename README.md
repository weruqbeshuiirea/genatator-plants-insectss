# GENATATOR datasets for plants and insects

Pipeline for building gene finding and gene segmentation datasets
for plants and insects in the GENATATOR format from NCBI data.

## Structure

- stage1_ncbi_stats/ - statistics of NCBI genome assemblies
- stage2_annotation/ - composition of reference annotations (mRNA/lncRNA, known/predicted)
- stage3_selection/ - species selection and train/validation splits
- stage4_build/ - automated dataset construction and validation
- reports/ - reports for each stage

## Setup

    git clone https://github.com/weruqbeshuiirea/genatator-plants-insectss.git
    cd genatator-plants-insectss
    conda env create -f environment.yml
    conda activate genatator-data

Optional: set an NCBI API key to speed up downloads.

    export NCBI_API_KEY=<your key>

## Usage

### Stage 1. NCBI assembly statistics

    python stage1_ncbi_stats/stage1_ncbi_stats.py

Downloads metadata of all plant (taxid 33090) and insect (taxid 50557) assemblies
with NCBI Datasets CLI, merges GCA/GCF pairs and writes tables and figures to
reports/stage1/. Raw data is cached in data/raw/ (not stored in git).
Use --refresh to download the


cd ~/Desktop/genatator-plants-insectss
git checkout main
git pull origin main
cat > README.md << 'EOF'
# GENATATOR datasets for plants and insects

Pipeline for building gene finding and gene segmentation datasets
for plants and insects in the GENATATOR format from NCBI data.

## Structure

- stage1_ncbi_stats/ - statistics of NCBI genome assemblies
- stage2_annotation/ - composition of reference annotations (mRNA/lncRNA, known/predicted)
- stage3_selection/ - species selection and train/validation splits
- stage4_build/ - automated dataset construction and validation
- reports/ - reports for each stage

## Setup

    git clone https://github.com/weruqbeshuiirea/genatator-plants-insectss.git
    cd genatator-plants-insectss
    conda env create -f environment.yml
    conda activate genatator-data

Optional: set an NCBI API key to speed up downloads.

    export NCBI_API_KEY=<your key>

## Usage

### Stage 1. NCBI assembly statistics

    python stage1_ncbi_stats/stage1_ncbi_stats.py

Downloads metadata of all plant (taxid 33090) and insect (taxid 50557) assemblies
with NCBI Datasets CLI, merges GCA/GCF pairs and writes tables and figures to
reports/stage1/. Raw data is cached in data/raw/ (not stored in git).
Use --refresh to download the data again. Report: reports/stage1_report.md

Stages 2-4: to be added.

## Authors

Наумова София Павловна
