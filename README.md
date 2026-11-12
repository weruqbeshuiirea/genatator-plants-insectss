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

    git clone <repo-url>
    cd genatator-plants-insectss
    conda env create -f environment.yml
    conda activate genatator-data

## Usage

To be added as the scripts are written.

## Authors

Наумова София Павловна
