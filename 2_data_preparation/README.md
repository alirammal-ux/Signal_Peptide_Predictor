# 2 · Data preparation

Removes redundant sequences, then splits the data into 5 cross-validation folds and a hold-out test set.

```bash
# 1. cluster each set at 30% identity
mmseqs easy-cluster data/raw/positive_set.fasta data/clustering/positive tmp --min-seq-id 0.3 -c 0.4 --cov-mode 0 --cluster-mode 1
mmseqs easy-cluster data/raw/negative_set.fasta data/clustering/negative tmp --min-seq-id 0.3 -c 0.4 --cov-mode 0 --cluster-mode 1

# 2. keep one protein per cluster
python 2_data_preparation/remove_redundancy.py

# 3. split into folds and test set
python 2_data_preparation/datasplitting.py
```

| Input | Output |
|---|---|
| `data/raw/*` | `data/clustering/*`<br>`data/Cleaned_merged_dataset.tsv`<br>`data/merged.fasta` |

## Result

| | SP | non-SP | Total |
|---|---:|---:|---:|
| Downloaded | 2961 | 19594 | 22555 |
| Non-redundant | 1104 | 8624 | 9728 |
| Training set (5 folds) | 883 | 6899 | 7782 |
| Test set | 221 | 1725 | 1946 |

Each fold has 176–177 SP and 1379–1380 non-SP proteins.

## How it works

1. **Clustering.** Similar sequences in training and test would inflate the measured performance. MMseqs2 groups proteins with at least 30% identity over 40% of both sequences (`--cov-mode 0`), using connected-component clustering (`--cluster-mode 1`).
2. **Representatives.** `remove_redundancy.py` keeps the rows of `data/raw/*.tsv` whose protein is a cluster representative and writes them to `data/clustering/*_nr.tsv`.
3. **Split.** `datasplitting.py` makes a stratified 80/20 training/test split, then 5 stratified folds of the training set, both with seed 42. The fold is stored in the `fold` column: 1–5 for training, −1 for test. `merged.fasta` gathers the sequences of all 9728 proteins.

---

<p align="center"><a href="../1_data_collection/">← 1 · Data collection</a> &nbsp;·&nbsp; <a href="../README.md">Overview</a> &nbsp;·&nbsp; <a href="../3_data_analysis/">3 · Data analysis →</a></p>
