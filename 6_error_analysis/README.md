# 6 · Error analysis

Compares the three final models on the test set (221 SP, 1725 non-SP) and looks for the causes of their errors.

```bash
python 6_error_analysis/error_analysis.py      # ~10 s
```

| Input | Output |
|---|---|
| `5_final_models/*/test_predictions.csv`<br>`data/Cleaned_merged_dataset.tsv`<br>`data/merged.fasta`, `data/svm_features.csv` | `metrics.tsv`<br>`summary.txt`, every table behind the figures<br>`figures/`, 8 figures<br>`weblogo/*.txt`, cleavage regions for the logos |

## Key findings

1. **The SVM and the CNN clearly outperform the PSWM.** Their MCC is 0.894 and 0.913 against 0.677, and the paired-bootstrap intervals of both differences exclude zero.
2. **The CNN and the SVM are statistically indistinguishable.** The CNN leads by 0.019 MCC, but the 95% interval of the difference, −0.013 to 0.053, includes zero.
3. **Transmembrane helices cause false positives.** A negative with a transmembrane helix starting before residue 90 is 4–11 times more likely to be called SP, because the helix resembles the hydrophobic core of a signal peptide. The CNN is the most robust (FPR 5.7% on these proteins, against 11.3% for the SVM).
4. **False negatives are atypical signal peptides.** Each model misses a different kind:
   - von Heijne misses SPs with a less hydrophobic, less conserved core;
   - the SVM misses SPs with a short hydrophobic stretch;
   - the CNN misses long SPs (median 31 residues, against 22 for the found ones).

## 1 · Benchmark

| Model | MCC (95% CI) | Precision | Recall | F1 | Balanced accuracy | FP | FN |
|---|---|---:|---:|---:|---:|---:|---:|
| von Heijne | 0.677 (0.624–0.725) | 0.689 | 0.742 | 0.715 | 0.850 | 74 | 57 |
| SVM | 0.894 (0.862–0.923) | 0.917 | 0.896 | 0.906 | 0.943 | 18 | 23 |
| CNN | **0.913** (0.883–0.940) | **0.923** | **0.923** | **0.923** | **0.957** | **17** | **17** |

<p align="center">
  <img src="figures/benchmark_mcc.png" width="65%"><br>
  <sub>MCC with 95% bootstrap interval (2000 resamples).</sub>
</p>

<details>
<summary>Confusion matrices and score distributions</summary>
<p align="center">
  <img src="figures/confusion_matrices.png" width="100%">
  <img src="figures/score_distributions.png" width="100%">
</p>
</details>

## 2 · False positives

<p align="center">
  <img src="figures/fpr_tm_helix.png" width="65%"><br>
  <sub>False positive rate on all the negatives and on the 106 negatives with a transmembrane helix before residue 90.</sub>
</p>

- **Effect**: the FPR rises from 4.3% to 18.9% for von Heijne, from 1.0% to 11.3% for the SVM and from 1.0% to 5.7% for the CNN.
- **Share**: 12 of the 18 SVM false positives have such a helix.
- **Taxonomy**: false positives are mostly Metazoa (70–94%, against 51% of the true negatives).

<details>
<summary>Kingdoms of the correct and wrong predictions</summary>
<p align="center"><img src="figures/errors_by_kingdom.png" width="100%"></p>
</details>

## 3 · False negatives

<p align="center">
  <img src="figures/fn_sp_length.png" width="75%"><br>
  <sub>SP length of the found (TP) and missed (FN) signal peptides.</sub>
</p>

- **CNN**: 53% of the missed SPs are longer than 30 residues, against 5% of the found ones.
- **SVM**: 30% of the missed SPs are longer than 30 residues, against 7% of the found ones.
- **von Heijne**: the missed SPs have a normal length.

<p align="center">
  <img src="figures/fn_svm_features.png" width="100%"><br>
  <sub>The three most important SVM features in the found and missed SPs.</sub>
</p>

The SPs missed by the SVM have a shorter hydrophobic stretch (`kd_len`, median 4 vs 7 residues) and a lower peak hydropathy (`max_kd`, 3.17 vs 3.50).

<details>
<summary>N-terminal composition and von Heijne cleavage-site logos</summary>
<p align="center"><img src="figures/fn_nterm_composition.png" width="100%"></p>

- **von Heijne**: the missed SPs have less A and L, and 49% nonpolar residues against 58%.
- **SVM and CNN**: the missed SPs have more R and P, and 12% positive residues against 9%.

<table>
  <tr><th>Other SPs: training set and found test SPs (1047)</th><th>SPs missed by von Heijne (57)</th></tr>
  <tr>
    <td align="center"><img src="weblogo/cleavage_region_positive.png" width="100%"></td>
    <td align="center"><img src="weblogo/cleavage_region_FN.png" width="100%"></td>
  </tr>
</table>

Both logos keep the A-X-A motif. The core of the missed SPs is less conserved; with only 57 sequences, its error bars are large.
</details>

---

<p align="center"><a href="../5_final_models/">← 5 · Final models</a> &nbsp;·&nbsp; <a href="../README.md">Overview</a></p>
