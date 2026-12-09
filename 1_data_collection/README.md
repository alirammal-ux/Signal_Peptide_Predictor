# 1 · Data collection

Downloads the positive and the negative set from the UniProtKB REST API into `data/raw/`.

```bash
python 1_data_collection/data_collection.py              # both sets
python 1_data_collection/data_collection.py --only pos   # one set: pos or neg
```

| Input | Output |
|---|---|
| UniProtKB REST API (internet) | `data/raw/positive_set.tsv`, `.fasta`<br>`data/raw/negative_set.tsv`, `.fasta` |

> [!NOTE]
> The committed files were downloaded in September 2026. A new download uses the current UniProt release, so the counts can change. Use `--out_dir DIR` to keep the files in `data/raw/`.

## Steps 1–3 in one command

[`build_and_analyze_dataset.sh`](build_and_analyze_dataset.sh) downloads the data, removes redundancy with MMseqs2, splits it into folds and runs the data analysis. It needs MMseqs2 and overwrites the dataset in `data/`.

```bash
bash 1_data_collection/build_and_analyze_dataset.sh
```

## Selection criteria

Both sets contain reviewed (Swiss-Prot), non-fragment eukaryotic proteins of at least 40 residues with evidence at protein level.

| | Positive set | Negative set |
|---|---|---|
| **Signal peptide** | experimentally verified, starts at residue 1, ≥ 14 residues, cleaved | none, at any evidence level |
| **Localization** | any | cytosol, nucleus, mitochondrion, plastid, peroxisome or cell membrane (experimental), and never ER, Golgi, extracellular or secreted |
| **Proteins** | **2961** | **19594** |

<details>
<summary><b>UniProtKB queries</b></summary>

Positive set (the script then applies the signal peptide filters):

```text
(ft_signal_exp:*) AND (reviewed:true) AND (fragment:false) AND (taxonomy_id:2759)
AND (length:[40 TO *]) AND (existence:1)
```

Negative set:

```text
(taxonomy_id:2759) AND (existence:1) AND (reviewed:true) AND (fragment:false) AND (length:[40 TO *])
AND ((cc_scl_term_exp:SL-0091) OR (cc_scl_term_exp:SL-0191) OR (cc_scl_term_exp:SL-0173)
     OR (cc_scl_term_exp:SL-0039) OR (cc_scl_term_exp:SL-0209) OR (cc_scl_term_exp:SL-0204))
NOT (ft_signal:*)
NOT ((cc_scl_term:SL-0095) OR (cc_scl_term:SL-0132) OR (cc_scl_term:SL-0112) OR (cc_scl_term:SL-0243))
```

Results are downloaded in batches of 500; failed requests (HTTP 500, 502, 503, 504) are retried up to 5 times.

</details>

## Output format

- **TSV**: no header, one protein per row, with columns class, accession, organism, kingdom, length, cleavage position and `early_trans` (see [data/README.md](../data/README.md)).
- **FASTA**: the accession as header and the sequence on one line.

---

<p align="center"><a href="../README.md">Overview</a> &nbsp;·&nbsp; <a href="../2_data_preparation/">2 · Data preparation →</a></p>
