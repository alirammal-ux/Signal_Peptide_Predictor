# 3 · Data analysis

Checks that the dataset makes biological sense and that the training folds and the test set are comparable.

```bash
python 3_data_analysis/data_analysis.py      # ~10 s
```

| Input | Output |
|---|---|
| `data/Cleaned_merged_dataset.tsv`<br>`data/merged.fasta`<br>`data/reference/aa_composition_swissprot.tsv` | `figures/`, 8 figures<br>`summary.txt`, the numbers behind them<br>`weblogo/*.txt`, cleavage regions for the logos<br>`data/reference/background_freq.tsv` |

> [!NOTE]
> The sequence logos are made by hand: upload `weblogo/*.txt` to [WebLogo](https://weblogo.threeplusone.com/create.cgi) and save the images in `weblogo/`.

## Key findings

1. **The split is unbiased.** The five folds and the test set have the same class ratio (11% SP), amino acid composition, SP length and kingdom proportions, so the cross-validation estimates are representative of the test set.
2. **Class and taxonomy are confounded.** Metazoa are 79% of the SPs but 51% of the non-SPs. A classifier may partly learn the organism instead of the signal peptide.
3. **Signal peptides have a clear sequence signature.** They have a hydrophobic core (L enriched 2.3× over Swiss-Prot), few charged residues and the A-X-A motif before the cleavage site. This motivates the cleavage-site PSWM and the hydrophobicity features of the SVM.
4. **SP length is variable but bounded.** SPs are 14–83 residues long (median 22) and unrelated to protein length. Every SP ends within the 90 residues scanned by the PSWM, and the median sets the 22-residue composition window of the SVM.

## 1 · Folds and test set

<p align="center">
  <img src="figures/kingdom_composition.png" width="70%"><br>
  <sub>Kingdoms in each set (top) and in each class (bottom).</sub>
</p>

The five folds and the test set have the same kingdom proportions, amino acid composition (largest difference 0.010) and median SP length (22 residues).

<details>
<summary>Composition and SP length by set</summary>
<p align="center">
  <img src="figures/aa_composition_by_set.png" width="95%">
  <img src="figures/sp_length_by_set.png" width="60%">
</p>
</details>

## 2 · Taxonomy

<p align="center">
  <img src="figures/top_species_by_class.png" width="75%"><br>
  <sub>The six most frequent species in each class.</sub>
</p>

*Homo sapiens* is 31% of the SPs, while almost all the proteins from yeasts and *Arabidopsis* are non-SP. A model could partly learn the organism instead of the signal peptide.

## 3 · Amino acid composition

<p align="center">
  <img src="figures/aa_composition_sp_vs_background.png" width="95%"><br>
  <sub>Amino acid composition of the signal peptides and of Swiss-Prot.</sub>
</p>

- **Enriched** relative to Swiss-Prot: L (2.3×), A, C, W, F and V.
- **Depleted**: charged and polar residues (D, E, N, Y and K are below 0.4×).
- The M enrichment comes from the initial methionine; counted from residue 2, M is at the background level.

## 4 · Cleavage site

<table>
  <tr><th>Training set (883 SPs)</th><th>Test set (221 SPs)</th></tr>
  <tr>
    <td><img src="weblogo/seq_logo_cleavage_region_train.png" width="100%"></td>
    <td><img src="weblogo/seq_logo_cleavage_region_test.png" width="100%"></td>
  </tr>
</table>

Positions −13 to +2 around the cleavage site. Both logos show the hydrophobic core and small residues (A-X-A) at −3 and −1.

## 5 · Lengths

<p align="center">
  <img src="figures/protein_length_by_class.png" width="65%"><br>
  <sub>Protein length by class.</sub>
</p>

- SP proteins are shorter than non-SP proteins: the median is 274 vs 425 residues.
- SPs are 14–83 residues long (median 22, IQR 19–25), and longer in plants (median 25).
- SP length is unrelated to protein length (Spearman ρ = 0.08).

<details>
<summary>SP length by kingdom and against protein length</summary>
<p align="center">
  <img src="figures/sp_length_by_kingdom.png" width="70%">
  <img src="figures/sp_vs_protein_length.png" width="60%">
</p>
</details>

---

<p align="center"><a href="../2_data_preparation/">← 2 · Data preparation</a> &nbsp;·&nbsp; <a href="../README.md">Overview</a> &nbsp;·&nbsp; <a href="../4_method_validation/von_heijne/">4 · Method validation →</a></p>
