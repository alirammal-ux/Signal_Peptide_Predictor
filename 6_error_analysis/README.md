# 6 · Error analysis

Compares the four final models on the test set (221 SP, 1725 non-SP) and looks for the causes of their errors.

```bash
python 6_error_analysis/error_analysis.py      # ~10 s
```

| Input | Output |
|---|---|
| `5_final_models/*/test_predictions.csv`<br>`5_final_models/esm/tsne/tsne_layer33.csv`<br>`data/Cleaned_merged_dataset.tsv`<br>`data/merged.fasta`, `data/svm_features.csv` | `metrics.tsv`<br>`summary.txt`, every table behind the figures<br>`figures/`, 9 figures<br>`weblogo/*.txt`, cleavage regions for the logos |

## Key findings

1. **ESM-2 is the best model.** Its MCC is 0.967 against 0.913 for the CNN, and the paired-bootstrap interval of the difference, 0.025 to 0.083, excludes zero. It makes 4 false positives and 9 false negatives, against 17 and 17 for the CNN.
2. **The SVM and the CNN clearly outperform the PSWM.** Their MCC is 0.894 and 0.913 against 0.677, and the paired-bootstrap intervals of both differences exclude zero.
3. **The CNN and the SVM are statistically indistinguishable.** The CNN leads by 0.019 MCC, but the 95% interval of the difference, −0.013 to 0.053, includes zero.
4. **Transmembrane helices cause false positives.** A negative with a transmembrane helix starting before residue 90 is 4–11 times more likely to be called SP, because the helix resembles the hydrophobic core of a signal peptide. ESM-2 is the most robust: it calls SP 1 of these 106 proteins (0.9%), against 6 for the CNN (5.7%) and 12 for the SVM (11.3%).
5. **False negatives are atypical signal peptides.** Each model misses a different kind:
   - von Heijne misses SPs with a less hydrophobic, less conserved core;
   - the SVM misses SPs with a short hydrophobic stretch;
   - the CNN misses long SPs (median 31 residues, against 22 for the found ones);
   - ESM-2 misses 3 of the 20 SPs longer than 30 residues, where the CNN misses 9.

## 1 · Benchmark

| Model | MCC (95% CI) | Precision | Recall | F1 | Balanced accuracy | FP | FN |
|---|---|---:|---:|---:|---:|---:|---:|
| von Heijne | 0.677 (0.624–0.725) | 0.689 | 0.742 | 0.715 | 0.850 | 74 | 57 |
| SVM | 0.894 (0.862–0.923) | 0.917 | 0.896 | 0.906 | 0.943 | 18 | 23 |
| CNN | 0.913 (0.883–0.940) | 0.923 | 0.923 | 0.923 | 0.957 | 17 | 17 |
| ESM-2 | **0.967** (0.947–0.983) | **0.981** | **0.959** | **0.970** | **0.978** | **4** | **9** |

Paired bootstrap of the MCC difference (95% CI): ESM-2 − CNN 0.053 (0.025 to 0.083), ESM-2 − SVM 0.072 (0.045 to 0.103), CNN − SVM 0.019 (−0.013 to 0.053).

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

- **Effect**: the FPR rises from 4.3% to 18.9% for von Heijne, from 1.0% to 11.3% for the SVM, from 1.0% to 5.7% for the CNN and from 0.2% to 0.9% for ESM-2 (1 protein).
- **Share**: 12 of the 18 SVM false positives have such a helix.
- **Taxonomy**: most errors are in Metazoa, which are also half of the test negatives (888 of 1725) and most of the test SPs (175 of 221). The counts are too small for a test, so the figure is only descriptive.

<details>
<summary>Kingdoms of the errors (counts)</summary>
<p align="center"><img src="figures/errors_by_kingdom.png" width="100%"></p>
</details>

## 3 · False negatives

<p align="center">
  <img src="figures/fn_sp_length.png" width="75%"><br>
  <sub>SP length of the found (TP) and missed (FN) signal peptides.</sub>
</p>

- **CNN**: 53% of the missed SPs are longer than 30 residues, against 5% of the found ones.
- **SVM**: 30% of the missed SPs are longer than 30 residues, against 7% of the found ones.
- **ESM-2**: 3 of the 9 missed SPs are longer than 30 residues, against 8% of the found ones.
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
- **SVM, CNN and ESM-2**: the missed SPs have more R and P, and 12–13% positive residues against 9%.

<table>
  <tr><th>Other SPs: training set and found test SPs (1047)</th><th>SPs missed by von Heijne (57)</th></tr>
  <tr>
    <td align="center"><img src="weblogo/cleavage_region_positive.png" width="100%"></td>
    <td align="center"><img src="weblogo/cleavage_region_FN.png" width="100%"></td>
  </tr>
</table>

Both logos keep the A-X-A motif. The core of the missed SPs is less conserved; with only 57 sequences, its error bars are large.
</details>

## 4 · ESM-2 embedding space

<p align="center">
  <img src="figures/tsne_test_errors.png" width="65%"><br>
  <sub>t-SNE map of the mean embedding of ESM-2 layer 33 (all proteins, computed without labels): training proteins in the background, ESM-2 test errors on top.</sub>
</p>

- **Missed SPs**: 5 of the 9 have no SP among their 15 nearest training proteins on the map, so their mean embedding looks like that of a non-SP. The other 4 lie among SPs.
- **False positives**: 2 of the 4 lie among SPs (all 15 neighbours are SPs).
- **Limits**: the map shows the mean embedding (the input of model A), not the inside of the final network, and t-SNE distorts distances. It is descriptive only and was not used for any choice.

---

<p align="center"><a href="../5_final_models/">← 5 · Final models</a> &nbsp;·&nbsp; <a href="../README.md">Overview</a></p>
