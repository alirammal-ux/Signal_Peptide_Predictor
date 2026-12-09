# 4b · SVM: features and nested cross-validation

Describes each protein with 37 features of its N-terminus, then chooses the features and the SVM hyperparameters by nested cross-validation on the training set. The model is described in [5 · Final models](../../5_final_models/).

```bash
python 4_method_validation/svm/feature_extraction.py   # → data/svm_features.csv
python 4_method_validation/svm/feature_selection.py    # → nested_cv_results.txt (~1 h)
```

| Input | Output |
|---|---|
| `data/merged.fasta`<br>`data/Cleaned_merged_dataset.tsv`<br>`data/reference/aaindex1`, `AAindex_scales.txt` | `data/svm_features.csv`<br>`nested_cv_results.txt` |

## Result

**MCC 0.855 ± 0.009** (mean ± SD over the 5 outer test folds)

| Outer test fold | 1 | 2 | 3 | 4 | 5 |
|---|:---:|:---:|:---:|:---:|:---:|
| MCC | 0.865 | 0.843 | 0.858 | 0.863 | 0.844 |
| *k* features | 35 | 23 | 33 | 27 | 27 |
| *C* | 4 | 16 | 4 | 4 | 4 |
| γ | 0.029 | 0.022 | 0.030 | 0.019 | 0.019 |

## Features

| Group | Features | Computed on |
|---|---:|---|
| Physico-chemical profiles | 17 | the first 40 residues |
| Amino acid composition | 20 | the first 22 residues (median SP length) |

<details>
<summary><b>The 17 profile features</b></summary>

Each AAindex scale gives a sliding-window profile; positions are divided by 40.

| Scale (AAindex ID) | Window | Features |
|---|:---:|---|
| Kyte-Doolittle hydropathy (KYTJ820101) | 5 | max, its position, length of the region ≥ 2 around it, drop from the max to the end |
| Positive charge (FAUJ880111) | 3 | max, its position |
| Negative charge (FAUJ880112) | 3 | max, its position |
| N-terminal helix frequency (CHOP780204) | 9 | max, its position |
| N-terminal β-sheet frequency (CHOP780208) | 9 | max, its position |
| Signal-sequence helical potential (ARGP820102) | 9 | max, its position |
| Residue volume (BIGC670101) | 5 | mean |
| Flexibility (BHAR880101) | 9 | mean |
| Relative mutability (DAYM780201) | 9 | mean |

</details>

## How it works

```text
outer loop: each training fold is the test fold once
└── inner loop: grid search with 4-fold CV on the other folds
      k  ∈ {11, 13, …, 35}    top-k features by Random Forest importance
      C  ∈ {1, 4, 10, 16}
      γ  ∈ {0.5, 1, 2, 4} / k  (RBF kernel)
    → best mean MCC → retrain on the 4 folds → MCC on the test fold
```

Standardisation and feature ranking are fitted on the training folds only.

---

<p align="center"><a href="../von_heijne/">← 4a · von Heijne</a> &nbsp;·&nbsp; <a href="../../README.md">Overview</a> &nbsp;·&nbsp; <a href="../../5_final_models/">5 · Final models →</a></p>
