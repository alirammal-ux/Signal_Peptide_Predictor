# 4c · CNN: nested cross-validation

Estimates how well the one-hot CNN performs on unseen proteins, with hyperparameters chosen by Optuna inside each training split, as for the SVM. Data, network, training and search space are those of the final notebook ([5 · Final models](../../5_final_models/)).

```text
Kaggle, GPU T4: cnn-onehot-nested.ipynb → Save & Run All   (~1.6 h)
```

| Input | Output |
|---|---|
| `data/merged.fasta`<br>`data/Cleaned_merged_dataset.tsv` | `oof_predictions.csv`, the out-of-fold prediction of each of the 7782 training proteins<br>`cv_metrics.csv`, metrics and hyperparameters per outer fold<br>`optuna_study/study_outer*.db`, the five Optuna studies |

The notebook holds the code that ran on Kaggle and its log.

## Result

**MCC 0.875 ± 0.026** (mean ± SD over the 5 outer test folds; 0.874 on the pooled out-of-fold predictions)

| Outer test fold | 1 | 2 | 3 | 4 | 5 |
|---|:---:|:---:|:---:|:---:|:---:|
| MCC | 0.916 | 0.860 | 0.855 | 0.895 | 0.850 |
| MCC of the inner CV | 0.904 | 0.912 | 0.917 | 0.901 | 0.905 |
| Recall | 0.904 | 0.881 | 0.920 | 0.869 | 0.797 |
| FPR | 0.7% | 1.7% | 2.5% | 0.7% | 0.7% |
| Epochs | 11 | 7 | 13 | 11 | 5 |
| Filters per branch | 32 | 24 | 32 | 32 | 24 |
| Kernels | 5-9-15 | 5-9-15 | 5-9-15 | 5-9-15 | 3-7-11 |

All folds chose 64 filters in the second block and batch size 32.

## Key findings

1. **The CNN reaches MCC 0.875 in cross-validation, not 0.918.** The 0.918 of the final notebook is the best of 40 Optuna trials scored on the same folds. Here the inner CV overestimates the outer fold by 0.033 on average.
2. **The CNN beats the SVM in 4 of 5 folds.** On the same outer folds, the difference ranges from −0.003 to +0.050 (mean +0.021). The SVM out-of-fold predictions were not saved, so there is no confidence interval: the comparison is descriptive.
3. **The CNN varies more across folds than the SVM** (SD 0.026 against 0.009). A likely source is the number of epochs, the median of four early-stopping epochs: in fold 5 they are 6, 14, 2 and 4, the CNN is retrained for 5 epochs and its recall drops to 0.80.
4. **Transmembrane helices remain the main source of false positives.** The FPR is 6.7% on the 436 training negatives with a transmembrane helix before residue 90, and 0.85% on the other negatives, the same pattern as on the test set.

<details>
<summary><b>Comparison with the SVM, fold by fold</b></summary>

| Outer test fold | 1 | 2 | 3 | 4 | 5 | Mean |
|---|:---:|:---:|:---:|:---:|:---:|:---:|
| CNN | 0.916 | 0.860 | 0.855 | 0.895 | 0.850 | 0.875 |
| [SVM](../svm/) | 0.865 | 0.843 | 0.858 | 0.863 | 0.844 | 0.855 |
| Difference | +0.050 | +0.017 | −0.003 | +0.032 | +0.006 | +0.021 |

</details>

## How it works

```text
outer loop: each training fold (1–5) is the test fold once
└── inner loop: Optuna, 40 trials (TPE seed 0, median pruner), 4-fold CV on the other folds
      filters per branch ∈ {16, 24, 32, 48}     kernels ∈ {3-5-9, 5-9-15, 3-7-11}
      second block ∈ {32, 64}                   dropout ∈ [0.1, 0.5]
      learning rate ∈ [1e-4, 1e-2], log scale   weight decay ∈ [1e-6, 1e-2], log scale
      batch size ∈ {32, 64, 128}
      each fold: early stopping on the validation MCC (patience 6, at most 40 epochs)
    → best mean MCC → retrain on the 4 folds for the median of the best epochs → MCC on the test fold
```

The test set (fold −1) is removed right after loading. With the same seed, the first 10 trials of every study are the same random draws, which is why folds 3 and 4 chose the same trial.

---

<p align="center"><a href="../svm/">← 4b · SVM</a> &nbsp;·&nbsp; <a href="../../README.md">Overview</a> &nbsp;·&nbsp; <a href="../../5_final_models/">5 · Final models →</a></p>
