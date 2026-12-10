# Signal peptide prediction in eukaryotic proteins

Binary classification of eukaryotic proteins by the presence of an N-terminal secretory **signal peptide (SP)**. A non-redundant dataset from UniProtKB/Swiss-Prot (1104 SP, 8624 non-SP proteins) is used to compare three methods:

- a **von Heijne position-specific weight matrix (PSWM)**;
- an **SVM** on physico-chemical features of the N-terminus;
- a **CNN** on one-hot encoded sequences.

Full report: [docs/SignalPEP.pdf](docs/SignalPEP.pdf) ([supplementary materials](docs/supplementary_materials.pdf)).

## Results on the hold-out test set

The test set has 1946 proteins (221 SP, 1725 non-SP) and was never used for training or model selection.

| Model | MCC (95% CI) | Precision | Recall | F1 | Balanced accuracy |
|---|---|---:|---:|---:|---:|
| von Heijne | 0.677 (0.624–0.725) | 0.689 | 0.742 | 0.715 | 0.850 |
| SVM | 0.894 (0.862–0.923) | 0.917 | 0.896 | 0.906 | 0.943 |
| CNN | 0.913 (0.883–0.940) | 0.923 | 0.923 | 0.923 | 0.957 |

The SVM and the CNN outperform the PSWM by about 0.22 MCC. The CNN's lead over the SVM (+0.019 MCC; paired-bootstrap 95% CI −0.013 to 0.053) is not significant. In all three models, a transmembrane helix near the N-terminus makes a negative protein 4–11 times more likely to be a false positive. See [6_error_analysis](6_error_analysis/).

## Pipeline

```mermaid
flowchart LR
    A[1 Data collection<br>UniProtKB] --> B[2 Data preparation<br>MMseqs2, split, 5 folds]
    B --> C[3 Data analysis]
    B --> D[4 Method validation<br>CV of von Heijne,<br>nested CV of SVM and CNN]
    D --> E[5 Final models<br>von Heijne, SVM, CNN]
    E --> F[6 Error analysis]
```

## Repository structure

| Folder | Content |
|---|---|
| [data/](data/) | every dataset and reference file, with a table of what each file is |
| [1_data_collection/](1_data_collection/) | download of the positive and negative sets from UniProtKB |
| [2_data_preparation/](2_data_preparation/) | redundancy reduction (MMseqs2), training/test split, 5 cross-validation folds |
| [3_data_analysis/](3_data_analysis/) | composition, cleavage site, lengths and taxonomy of the dataset |
| [4_method_validation/](4_method_validation/) | cross-validation of [von Heijne](4_method_validation/von_heijne/) and nested cross-validation of the [SVM](4_method_validation/svm/) and the [CNN](4_method_validation/cnn/) |
| [5_final_models/](5_final_models/) | final models, trained on the training set and evaluated once on the test set |
| [6_error_analysis/](6_error_analysis/) | benchmark of the three models and analysis of their errors |
| [docs/](docs/) | report and supplementary materials |

Scripts read their inputs from `data/` and write their results to their own folder. All intermediate files are committed, so any step can be run on its own.

## Installation

```bash
git clone https://github.com/alirammal-ux/Signal_Peptide_Predictor.git
cd Signal_Peptide_Predictor
pip install -r requirements.txt
```

Tested with Python 3.12. External tools: [MMseqs2](https://github.com/soedinglab/MMseqs2) (step 2) and the [WebLogo](https://weblogo.threeplusone.com/) web server (sequence logos). The CNN notebooks run on Kaggle with a GPU.

## How to run

Run from the repository root. Every script works without arguments; `--help` lists the options. Steps 1–2 rebuild the dataset and overwrite the committed files, so to reproduce the results start from step 3.

```bash
python 1_data_collection/data_collection.py                 # needs internet
python 2_data_preparation/remove_redundancy.py              # after MMseqs2, see 2_data_preparation/
python 2_data_preparation/datasplitting.py
python 3_data_analysis/data_analysis.py
python 4_method_validation/von_heijne/von_heijne_metrics.py
python 4_method_validation/svm/feature_extraction.py
python 4_method_validation/svm/feature_selection.py         # nested CV, about 1 hour
# CNN nested CV: 4_method_validation/cnn/cnn-onehot-nested.ipynb on Kaggle
python 5_final_models/von_heijne/von_heijne_final.py
python 5_final_models/svm/SVM_final.py
# CNN: 5_final_models/cnn/sigcnn_pipeline.ipynb on Kaggle
python 6_error_analysis/error_analysis.py
```

## Authors

Group 1: Piccoli V., Rammal A., Acazi D., Zarcone P., Giavatto L. I.
