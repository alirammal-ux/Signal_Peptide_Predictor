# Data

All datasets and reference files of the project. The step folders contain only code and results.

```text
data/
├── raw/                              step 1 · UniProtKB download
│   ├── positive_set.tsv / .fasta       2961 proteins with a signal peptide
│   └── negative_set.tsv / .fasta       19594 proteins without
├── clustering/                       step 2 · MMseqs2, 30% identity
│   ├── {positive,negative}_rep_seq.fasta   cluster representatives
│   ├── {positive,negative}_cluster.tsv     cluster membership
│   └── {positive,negative}_nr.tsv          TSV rows of the representatives
├── Cleaned_merged_dataset.tsv        step 2 · the 9728 proteins: class, metadata, fold
├── merged.fasta                      step 2 · their sequences
├── svm_features.csv                  step 4 · 37 SVM features per protein
└── reference/                        external resources
    ├── aaindex1                        AAindex1 database (genome.jp/aaindex)
    ├── AAindex_scales.txt              the 9 scales used for the SVM features
    ├── aa_composition_swissprot.tsv    amino acid composition of Swiss-Prot
    └── background_freq.tsv             step 3 · background frequencies for the PSWM
```

## From download to dataset

| | SP | non-SP |
|---|---:|---:|
| Downloaded (`raw/`) | 2961 | 19594 |
| Non-redundant (`clustering/`) | 1104 | 8624 |
| Training set, folds 1–5 | 883 | 6899 |
| Test set, fold −1 | 221 | 1725 |

## `Cleaned_merged_dataset.tsv`

One row per protein. The raw and `_nr.tsv` files have the first seven columns and no header.

| Column | Content | Example |
|---|---|---|
| `class` | 1 = signal peptide, 0 = none | `1` |
| `ID` | UniProt accession | `P16150` |
| `organism_name` | organism | `Homo sapiens` |
| `kingdom` | Metazoa, Fungi, Plants or Other | `Metazoa` |
| `length` | protein length | `400` |
| `cleavage_pos` | last residue of the signal peptide (0 for negatives) | `19` |
| `early_trans` | transmembrane helix starting before residue 90 (negatives only) | `False` |
| `fold` | 1–5 = cross-validation fold, −1 = test set | `3` |
