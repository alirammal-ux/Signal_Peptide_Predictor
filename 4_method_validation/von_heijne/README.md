# 4a · von Heijne: cross-validation

Evaluates the position-specific weight matrix (PSWM) on the cleavage site by 5-fold cross-validation on the training set. The model is described in [5 · Final models](../../5_final_models/).

```bash
python 4_method_validation/von_heijne/von_heijne_metrics.py      # ~3 min
```

| Input | Output |
|---|---|
| `data/merged.fasta`<br>`data/Cleaned_merged_dataset.tsv`<br>`data/reference/background_freq.tsv` | `cv_metrics.csv`, metrics of each run<br>`cv_summary.csv`, mean ± SE<br>`figures/`, confusion matrices and spider plot |

## Result

**MCC 0.689 ± 0.018** (mean ± SE over the 5 test folds)

| Test fold | MCC | F1 | Precision | Recall | Accuracy |
|:---:|---:|---:|---:|---:|---:|
| 1 | 0.715 | 0.748 | 0.705 | 0.797 | 0.939 |
| 2 | 0.621 | 0.661 | 0.698 | 0.627 | 0.927 |
| 3 | 0.719 | 0.751 | 0.757 | 0.744 | 0.944 |
| 4 | 0.698 | 0.728 | 0.632 | 0.858 | 0.927 |
| 5 | 0.692 | 0.725 | 0.752 | 0.701 | 0.940 |
| **Mean ± SE** | **0.689 ± 0.018** | **0.723 ± 0.016** | **0.709 ± 0.023** | **0.745 ± 0.040** | **0.935 ± 0.004** |

## How it works

Each run uses the five training folds in three roles:

| Run | Build the matrix | Choose the threshold | Test |
|:---:|:---:|:---:|:---:|
| 1 | folds 3, 4, 5 | fold 2 | fold 1 |
| 2 | folds 4, 5, 1 | fold 3 | fold 2 |
| 3 | folds 5, 1, 2 | fold 4 | fold 3 |
| 4 | folds 1, 2, 3 | fold 5 | fold 4 |
| 5 | folds 2, 3, 4 | fold 1 | fold 5 |

- **Matrix**: the 15 residues around the cleavage site (−13 to +2) of the positive sequences, with pseudocount 1, as log₂ odds against the Swiss-Prot background.
- **Score**: the best window score over the first 90 residues.
- **Threshold**: the score with the best F1 on the validation fold.

---

<p align="center"><a href="../../3_data_analysis/">← 3 · Data analysis</a> &nbsp;·&nbsp; <a href="../../README.md">Overview</a> &nbsp;·&nbsp; <a href="../svm/">4b · SVM →</a></p>
