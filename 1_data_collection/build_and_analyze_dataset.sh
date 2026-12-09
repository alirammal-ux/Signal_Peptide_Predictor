#!/usr/bin/env bash
# Steps 1-3 in one go: download the data from UniProtKB, remove redundancy with MMseqs2,
# split it into folds and test set, and run the data analysis.
#
# Needs: internet, the Python packages of requirements.txt, MMseqs2 (conda install -c bioconda mmseqs2).
# Overwrites data/raw/, data/clustering/, data/Cleaned_merged_dataset.tsv, data/merged.fasta
# and the outputs of 3_data_analysis/.
#
# Usage (from any folder):  bash 1_data_collection/build_and_analyze_dataset.sh

set -euo pipefail
cd "$(dirname "$0")/.."    # repository root

echo "== 1. Data collection"
python 1_data_collection/data_collection.py

echo "== 2. Data preparation"
for set in positive negative; do
    mmseqs easy-cluster "data/raw/${set}_set.fasta" "data/clustering/${set}" tmp \
        --min-seq-id 0.3 -c 0.4 --cov-mode 0 --cluster-mode 1
done
rm -rf tmp data/clustering/*_all_seqs.fasta
python 2_data_preparation/remove_redundancy.py
python 2_data_preparation/datasplitting.py

echo "== 3. Data analysis"
python 3_data_analysis/data_analysis.py

echo "Done. Sequence logos: upload 3_data_analysis/weblogo/*.txt to https://weblogo.threeplusone.com/create.cgi"
