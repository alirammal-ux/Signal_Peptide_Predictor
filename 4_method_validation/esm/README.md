# 4d · ESM-2: protein language model embeddings

Describes each protein with the embeddings of the protein language model ESM-2 (`esm2_t33_650M_UR50D`, frozen) and compares two classifiers by nested cross-validation on the training set, with the same outer folds as the SVM and the CNN:

- **model A**: logistic regression on the mean embedding of one ESM-2 layer;
- **model B**: a small CNN on the per-residue embeddings.

The grids, the adoption rule and the guard metrics were fixed before any result. The final model is described in [5 · Final models](../../5_final_models/).

```text
Kaggle, GPU T4: embeddings/esm-encoding.ipynb → Save & Run All     (~5 min)
python 4_method_validation/esm/model_a/model_a_nested_cv.py         (~11 min)
Kaggle, GPU T4: model_b/model_b_nested_cv.ipynb → Save & Run All   (~17 min)
python 4_method_validation/esm/adoption_rule.py                     (seconds)
```

| Folder | Input | Output |
|---|---|---|
| `embeddings/` | `data/merged.fasta` | `mean_embeddings.npy`, the mean embedding of every protein in each of the 34 hidden states (34 × 9728 × 1280, 847 MB, not in git: rerun the notebook)<br>`ids.txt`, `lengths.npy` |
| `model_a/` | `mean_embeddings.npy`<br>`data/Cleaned_merged_dataset.tsv` | `oof_predictions.csv`, the out-of-fold prediction of each of the 7782 training proteins<br>`cv_metrics.csv`, `inner_cv_scores.csv`, `mcc_per_layer.png` |
| `model_b/` | `data/merged.fasta`<br>`data/Cleaned_merged_dataset.tsv` | `oof_predictions.csv`, `cv_metrics.csv`, `inner_cv_scores.csv` |
| `.` | the out-of-fold predictions of A, B and the [CNN](../cnn/) | `adoption_rule.txt` |

The notebooks hold the code that ran on Kaggle and its log.

## Result

| Outer test fold | 1 | 2 | 3 | 4 | 5 | Mean ± SD |
|---|:---:|:---:|:---:|:---:|:---:|:---:|
| **Model B** (ESM-2 + CNN) | 0.962 | 0.971 | 0.981 | 0.974 | 0.981 | **0.974 ± 0.007** |
| Model A (ESM-2 + logistic regression) | 0.965 | 0.952 | 0.975 | 0.968 | 0.968 | 0.966 ± 0.007 |
| [One-hot CNN](../cnn/) | 0.916 | 0.860 | 0.855 | 0.895 | 0.850 | 0.875 ± 0.026 |
| [SVM](../svm/) | 0.865 | 0.843 | 0.858 | 0.863 | 0.844 | 0.855 ± 0.009 |

MCC on each outer test fold. On the pooled out-of-fold predictions B makes 41 errors (16 missed SPs, 25 false positives), A 54, the one-hot CNN 195.

## Key findings

1. **ESM-2 embeddings carry most of the information.** A linear model on the mean embedding (A) reaches MCC 0.966, against 0.875 of the one-hot CNN: +0.092 on the pooled predictions (paired-bootstrap 95% CI 0.074 to 0.110), and A is better in every fold.
2. **Model B adds a small but measurable gain, and is adopted.** B − A = +0.008 MCC (95% CI +0.002 to +0.016), from a higher recall (0.982 against 0.972); the FPR does not change (0.36% against 0.42%). The rule fixed before the results required a higher MCC with an interval excluding zero; both hold. B is better in 4 of 5 folds.
3. **Transmembrane helices are no longer the main source of false positives.** On the 436 negatives with a transmembrane helix before residue 90 the FPR is 0.9% for B and 0.7% for A, against 6.7% for the one-hot CNN. The recall on the 81 SPs longer than 30 residues is 0.93 (B) and 0.94 (A), against 0.56.
4. **Any layer after the first few works.** The embedding layer (0), which holds only the amino acid composition, gives MCC 0.31; layer 3 already 0.94; from layer 5 on the inner-CV MCC stays between 0.958 and 0.971, slightly higher in the last layers (29–33), which the inner CV chose.
5. **The hyperparameters of B hardly matter.** The best and the worst of the 8 configurations differ by 0.003 MCC on average, so the grid was not extended with Optuna. B learns in few epochs (2–7 in the refits).

<p align="center"><img src="model_a/mcc_per_layer.png" width="760"></p>

<details>
<summary><b>Checks</b></summary>

- The rows of `mean_embeddings.npy` belong to their IDs and the padding is masked: layer 0 is a linear function of the composition of exactly the first min(length, 100) residues (relative residual 2 × 10⁻⁴; 0.48 with shuffled rows).
- With shuffled labels, the pipeline of A gives MCC −0.013 and 0.001 on the outer folds: it does not leak.
- B sees the same input as A: the masked means of its per-residue embeddings equal `mean_embeddings.npy`.
- The metrics, the chosen layers and configurations, and the refit epochs were recomputed from the saved files; a second run of A gives identical files; the code run on Kaggle equals the notebooks in this folder.

</details>

<details>
<summary><b>Limitations</b></summary>

- ESM-2 was pre-trained on UniRef50, which contains these sequences, without labels.
- The bootstrap intervals cover the sampling of proteins, not the training randomness of B (one seed).
- In each outer fold, B uses the layer chosen by A; the best layer for B may differ.

</details>

## How it works

```text
embeddings: first 200 residues → ESM-2 (frozen) → 34 hidden states of 1280 values per residue
            the first 100 positions are kept; shorter proteins are masked

outer loop: each training fold (1–5) is the test fold once
├── model A, inner loop: grid search, 4-fold CV on the other folds
│     layer ∈ {0, …, 33} × C ∈ {0.01, 0.1, 1, 10}
│     masked mean of the layer → standardisation → logistic regression
└── model B, inner loop: 4-fold CV on the per-residue embeddings of the layer chosen by A
      d ∈ {64, 128} × dropout ∈ {0.2, 0.4} × learning rate ∈ {1e-3, 3e-4}
      projection 1280 → d → Conv1d (k = 9) → masked max + mean → dense 64 → logit
      early stopping on the validation MCC (patience 5, at most 30 epochs)
    → best mean MCC → retrain on the 4 folds → MCC on the test fold

adoption: B replaces A only if its out-of-fold MCC is higher and the
          paired-bootstrap 95% interval of the difference excludes zero
```

The test set (fold −1) is never loaded. Seed 0, threshold 0.5 on the predicted probability, no class weighting.

---

<p align="center"><a href="../cnn/">← 4c · CNN</a> &nbsp;·&nbsp; <a href="../../README.md">Overview</a> &nbsp;·&nbsp; <a href="../../5_final_models/">5 · Final models →</a></p>
