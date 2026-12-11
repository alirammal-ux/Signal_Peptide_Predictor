# 5 · Final models

Each model is trained on the five training folds, with the settings chosen in cross-validation, and evaluated **once** on the test set.

```bash
python 5_final_models/von_heijne/von_heijne_final.py   # ~3 min
python 5_final_models/svm/SVM_final.py                 # ~40 min (grid search)
python 5_final_models/esm/layer_selection/select_layer.py   # ~3 min: chooses the ESM-2 layer
python 5_final_models/esm/tsne/tsne_layer.py                # ~1 min: t-SNE map of that layer (descriptive)
python 5_final_models/draw_model_diagrams.py           # the diagrams below
```

The CNN and the ESM-2 model are trained on Kaggle with a GPU, with [cnn/sigcnn_pipeline.ipynb](cnn/sigcnn_pipeline.ipynb) and [esm/esm_final.ipynb](esm/esm_final.ipynb); the first cells of each notebook explain the setup. The two ESM-2 scripts read `mean_embeddings.npy`, which is not in git: it is made by [esm-encoding.ipynb](../4_method_validation/esm/embeddings/esm-encoding.ipynb).

## Model comparison

| | von Heijne | SVM | CNN | ESM-2 |
|---|---|---|---|---|
| **Input** | 15-residue windows | 37 features of the N-terminus | one-hot sequence, 120 residues | ESM-2 embeddings of residues 1–100 (layer 33) |
| **Model** | position weight matrix | RBF-kernel SVM | 2 convolutional blocks + dense head | frozen ESM-2 650M + 1 convolutional block + dense head |
| **Tuned by** | best-F1 threshold, 5 folds | grid search, 5-fold CV | Optuna, 5-fold CV | layer and grid, 5-fold CV |
| **Test MCC** | 0.677 | 0.894 | 0.913 | 0.967 |

Each model folder has a `test_predictions.csv` (`UniprotID, true_class, pred_class, scores`), analysed in [6 · Error analysis](../6_error_analysis/).

## von Heijne

<table>
<tr>
<td width="300" align="center"><img src="von_heijne/von_heijne_architecture.png" width="270"></td>
<td>

- **Matrix**: the 15 residues around the cleavage site (−13 to +2) of the 883 training SPs, with pseudocount 1, as log₂ odds against the Swiss-Prot background.
- **Score**: the window slides over the first 90 residues; the best window counts.
- **Threshold 9.27**: the mean of 5 best-F1 thresholds, each found with the matrix built on 4 folds and the threshold chosen on the fifth.
- **Files**: `von_heijne_final.py`, `test_predictions.csv`, `test_metrics.csv`, `confusion_matrix.png`.

</td>
</tr>
</table>

## SVM

<table>
<tr>
<td width="420" align="center"><img src="svm/svm_architecture.png" width="400"></td>
<td>

- **Features**: 17 AAindex profile features and 20 composition features ([details](../4_method_validation/svm/)).
- **Setting**: the grid of the nested cross-validation, rerun on all 5 training folds, selects *k* = 35, *C* = 4, γ = 0.0143.
- **Score**: the SVM decision function.
- **Files**: `SVM_final.py`, `test_predictions.csv`, `SVM_performance.txt`, `trained_svm_model.pkl`, `trained_scaler.pkl`.

</td>
</tr>
</table>

## CNN

<table>
<tr>
<td width="340" align="center"><img src="cnn/cnn_architecture.png" width="317"></td>
<td>

- **Convolutions**: three parallel branches of 16 filters of width 5, 9 and 15, then 64 filters of width 9. Each block ends with ReLU, LayerNorm, dropout (0.21) and max-pooling.
- **Pooling**: the global max and mean are taken over the real residues only; the padding is masked.
- **Training**: binary cross-entropy and AdamW, with learning rate 5.0 × 10⁻³, weight decay 1.0 × 10⁻⁶, batch size 32 and 12 epochs. The network has 45,585 parameters.
- **Tuning**: Optuna, with 5-fold cross-validation on the training folds: `best_params.json`, `study.db`. The CV MCC of the best trial (0.918) is optimistic; the [nested cross-validation](../4_method_validation/cnn/) gives 0.875 ± 0.026.
- **Files**: `sigcnn_pipeline.ipynb`, `sigcnn_final_seed0.pt`, `test_predictions.csv`, and [`sigcnn_architecture.png`](cnn/sigcnn_architecture.png), a detailed diagram with tensor shapes and padding mask.

</td>
</tr>
</table>

## ESM-2

<table>
<tr>
<td width="420" align="center"><img src="esm/esm_architecture.png" width="400"></td>
<td>

- **Embeddings**: the first 200 residues go through ESM-2 650M (`facebook/esm2_t33_650M_UR50D`), which is not trained. The hidden state of its last layer, 33, is kept for residues 1–100: 1280 values per residue, computed once per protein.
- **Layer**: [`select_layer.py`](esm/layer_selection/select_layer.py) reruns the layer × *C* grid of model A with a 5-fold CV on the training folds; layer 33 has the best CV MCC (0.971).
- **Network**: model B of the [method validation](../4_method_validation/esm/). A width-1 convolution projects the 1280 values to 128 channels, then one convolutional block of width 9 (ReLU, LayerNorm, dropout 0.2), global max and mean over the real residues, and a dense head. 328,321 trained parameters.
- **Training**: the best of 8 configurations in a 5-fold CV (CV MCC 0.982), then one training on the 7782 training proteins: binary cross-entropy and AdamW, with learning rate 10⁻³, weight decay 0.01, batch size 32, 6 epochs and seed 0. Threshold 0.5.
- **Files**: `esm_final.ipynb` and its outputs (`test_predictions.csv`, `cv_scores.csv`, `final_config.json`, `esm_final_seed0.pt`); [`esm_detailed_architecture.png`](esm/esm_detailed_architecture.png), a detailed diagram with the 33 ESM-2 layers, tensor shapes and padding mask; [`tsne_layer33.png`](esm/tsne/tsne_layer33.png), the t-SNE map of layer 33.

</td>
</tr>
</table>

---

<p align="center"><a href="../4_method_validation/esm/">← 4d · ESM-2</a> &nbsp;·&nbsp; <a href="../README.md">Overview</a> &nbsp;·&nbsp; <a href="../6_error_analysis/">6 · Error analysis →</a></p>
