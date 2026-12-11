"""t-SNE of the ESM-2 layer used by the final model (descriptive figure).

Each protein is the masked mean of its layer embeddings over the first 100 residues (mean_embeddings.npy),
standardised and reduced to 50 dimensions by PCA before t-SNE. The map is computed once for all 9728 proteins
(t-SNE uses no label) and its coordinates are saved, so that 6_error_analysis can place the test errors on it
without the 847 MB embedding file. The figure shows the 7782 training proteins. Left: the two classes. Right: the
out-of-fold errors of model B in the nested cross-validation.
The layer is read from ../layer_selection/layer_selection.json (select_layer.py). t-SNE was not used for any choice (DECISIONS.md).

Outputs: tsne_layer<L>.png, tsne_layer<L>.csv (UniprotID, fold, class, tsne_1, tsne_2 for all proteins)
Run: python 5_final_models/esm/tsne/tsne_layer.py   (~1 min)
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EMB_DIR = ROOT / '4_method_validation' / 'esm' / 'embeddings'
B_OOF = ROOT / '4_method_validation' / 'esm' / 'model_b' / 'oof_predictions.csv'
TSV = ROOT / 'data' / 'Cleaned_merged_dataset.tsv'
LAYER = json.loads((HERE.parent / 'layer_selection' / 'layer_selection.json').read_text())['layer']
SEED = 0

# style of the project figures (3_data_analysis, 6_error_analysis)
CLASS_COLORS = {'SP': '#257de0', 'non-SP': '#f47230'}
FN_COLOR, CONTEXT_COLOR, INK, INK_2 = '#ec4647', '#c9c9c9', '#191919', '#666666'
plt.rcParams.update({
    'figure.facecolor': 'white', 'axes.facecolor': 'white', 'savefig.facecolor': 'white',
    'font.family': 'sans-serif', 'font.size': 10, 'axes.edgecolor': '#c2c2c2', 'axes.linewidth': 0.8,
    'axes.titlesize': 11, 'axes.titleweight': 'semibold', 'axes.titlecolor': INK, 'axes.titlelocation': 'left',
    'legend.frameon': False, 'legend.fontsize': 9, 'savefig.dpi': 200, 'savefig.bbox': 'tight',
})

ids = (EMB_DIR / 'ids.txt').read_text().split()
meta_all = pd.read_csv(TSV, sep='\t').set_index('ID').loc[ids]
X = np.asarray(np.load(EMB_DIR / 'mean_embeddings.npy', mmap_mode='r')[LAYER], dtype=np.float32)   # all proteins
Z = PCA(n_components=50, random_state=SEED).fit_transform(StandardScaler().fit_transform(X))
xy_all = TSNE(n_components=2, perplexity=30, init='pca', learning_rate='auto', random_state=SEED).fit_transform(Z)
pd.DataFrame({'UniprotID': ids, 'fold': meta_all['fold'].to_numpy(), 'class': meta_all['class'].to_numpy(),
              'tsne_1': xy_all[:, 0].round(3), 'tsne_2': xy_all[:, 1].round(3)}).to_csv(HERE / f'tsne_layer{LAYER}.csv', index=False)

train = (meta_all['fold'] != -1).to_numpy()                              # the figure shows the training proteins
meta, xy = meta_all[train], xy_all[train]
y = meta['class'].to_numpy()
oof = pd.read_csv(B_OOF).set_index('UniprotID').loc[meta.index]
fn = (y == 1) & (oof['pred_class'].to_numpy() == 0)
fp = (y == 0) & (oof['pred_class'].to_numpy() == 1)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 5.2))
for label, cls in (('non-SP', 0), ('SP', 1)):                           # SPs drawn on top
    s = y == cls
    ax1.scatter(*xy[s].T, s=4, color=CLASS_COLORS[label], alpha=0.6, linewidth=0,
                label=f'{label} (n = {s.sum():,})')
ax1.set_title('Classes')
ax1.legend(loc='upper left', markerscale=3, handletextpad=0.3)

ax2.scatter(*xy.T, s=4, color=CONTEXT_COLOR, alpha=0.5, linewidth=0, label='correct')
ax2.scatter(*xy[fn].T, s=26, color=FN_COLOR, edgecolor='white', linewidth=0.6, label=f'missed SP (n = {fn.sum()})')
ax2.scatter(*xy[fp].T, s=30, color=INK, marker='x', linewidth=1.2, label=f'false positive (n = {fp.sum()})')
ax2.set_title('Errors of model B in the nested CV (out-of-fold)')
ax2.legend(loc='upper left', markerscale=1.2, handletextpad=0.3)

for ax in (ax1, ax2):
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel('t-SNE 1', color=INK_2); ax.set_ylabel('t-SNE 2', color=INK_2)
fig.suptitle(f'ESM-2 layer {LAYER}, mean embedding of the first 100 residues: t-SNE map, the {len(y):,} training proteins',
             x=0.125, y=1.0, ha='left', fontsize=11, fontweight='semibold', color=INK)
fig.savefig(HERE / f'tsne_layer{LAYER}.png')
print(f'saved tsne_layer{LAYER}.png: {len(y)} proteins, {fn.sum()} missed SPs, {fp.sum()} false positives')
