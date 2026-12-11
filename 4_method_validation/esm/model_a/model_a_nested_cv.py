"""Model A (ESM-2 baseline): nested cross-validation of a logistic regression on mean embeddings.

Protocol: DECISIONS.md (repository root), D4, D7 and D8. Each protein is described by the masked mean of its
ESM-2 embeddings over its first 100 residues, one vector per hidden state (../embeddings/mean_embeddings.npy,
made by ../embeddings/esm-encoding.ipynb on Kaggle).

    outer loop: each training fold (1-5) is the test fold once
    └── inner loop: grid search, 4-fold CV on the other folds (each held out once)
          layer ∈ {0, ..., 33} × C ∈ {0.01, 0.1, 1, 10}
          pipeline: keep one layer → standardisation → logistic regression
        → best mean MCC → refit on the 4 folds → probability on the test fold, threshold 0.5

The test set (fold -1) is dropped right after loading.

Outputs (next to this script):
    oof_predictions.csv  UniprotID, fold, true_class, pred_class, scores: one row per training protein
    cv_metrics.csv       metrics, chosen layer and C for each outer fold
    inner_cv_scores.csv  inner-CV MCC of every (outer fold, layer, C)
    mcc_per_layer.png    inner-CV MCC per layer (descriptive)
    nested_cv_log.txt    the printed log

Run: python 4_method_validation/esm/model_a/model_a_nested_cv.py   (~11 min on 16 CPU cores, ~6 GB RAM)
"""
import time
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix, matthews_corrcoef
from sklearn.model_selection import GridSearchCV, LeaveOneGroupOut
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent          # 4_method_validation/esm/model_a
ESM_DIR = HERE.parent / 'embeddings'            # mean_embeddings.npy, ids.txt
ROOT = HERE.parents[2]
TSV = ROOT / 'data' / 'Cleaned_merged_dataset.tsv'
CNN_OOF = ROOT / '4_method_validation' / 'cnn' / 'oof_predictions.csv'
SVM_FOLD_MCC = [0.865, 0.843, 0.858, 0.863, 0.844]   # 4_method_validation/svm/nested_cv_results.txt, folds 1-5

LAYERS = list(range(34))        # 0 = embedding layer, 33 = last layer (D2)
CS = [0.01, 0.1, 1, 10]         # inverse regularisation strength (D4)
MAX_ITER = 2000                 # lbfgs needs < 50 iterations here; the margin avoids silent non-convergence
N_JOBS = 8                      # each worker copies the training rows of all 34 layers (~0.5 GB)
SEED = 0                        # D8
N_BOOT = 2000                   # paired-bootstrap resamples
LONG_SP = 30                    # H2: signal peptides longer than 30 residues

log_lines = []


def log(text=''):
    print(text, flush=True)
    log_lines.append(str(text))


class LayerSelector(BaseEstimator, TransformerMixin):
    """Keeps the mean embedding of one ESM-2 hidden state: (n, 34, 1280) -> (n, 1280)."""

    def __init__(self, layer=33):
        self.layer = layer

    def fit(self, X, y=None):
        return self #needed for pipe

    def transform(self, X):
        return X[:, self.layer].astype(np.float32)


def metrics(y, pred):
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    return {'mcc': matthews_corrcoef(y, pred), 'precision': tp / (tp + fp), 'recall': tp / (tp + fn),
            'f1': 2 * tp / (2 * tp + fp + fn), 'fpr': fp / (fp + tn), 'tp': tp, 'fp': fp, 'fn': fn, 'tn': tn}


def mcc_rows(y, pred):
    """MCC of each row of a (n_resamples, n) matrix of labels and predictions."""
    tp = ((y == 1) & (pred == 1)).sum(1).astype(float)
    tn = ((y == 0) & (pred == 0)).sum(1).astype(float)
    fp = ((y == 0) & (pred == 1)).sum(1).astype(float)
    fn = ((y == 1) & (pred == 0)).sum(1).astype(float)
    den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return np.where(den > 0, (tp * tn - fp * fn) / np.where(den > 0, den, 1), 0.0)


# ---------------------------------------------------------------- data
ids = (ESM_DIR / 'ids.txt').read_text().split()                     # order of the embedding rows
meta = pd.read_csv(TSV, sep='\t').set_index('ID').loc[ids]          # join by ID: the TSV has another order
train = (meta['fold'] != -1).to_numpy()                             # drop the test set (D1)
meta = meta[train]
emb = np.load(ESM_DIR / 'mean_embeddings.npy', mmap_mode='r')      # (34, 9728, 1280), float16 , mmap =r serve per caricare solo le componenti necessarie anxichè 874 mb
X = np.ascontiguousarray(emb[:, train].transpose(1, 0, 2))         # (7782, 34, 1280): proteins first, as sklearn expects
y = meta['class'].to_numpy()                                        # 1 = SP, 0 = non-SP
fold = meta['fold'].to_numpy()
early_tm = meta['early_trans'].astype(bool).to_numpy()
log(f'{len(y)} training proteins ({y.sum()} SP), {X.shape[1]} hidden states of {X.shape[2]} dimensions')

# ---------------------------------------------------------------- nested CV
pipe = Pipeline([('layer', LayerSelector()),
                 ('scale', StandardScaler()),
                 ('lr', LogisticRegression(max_iter=MAX_ITER, random_state=SEED))])
grid = {'layer__layer': LAYERS, 'lr__C': CS}

scores = np.zeros(len(y))
fold_rows, inner_rows = [], []
t0 = time.time()
for outer in sorted(set(fold)):
    tr, te = fold != outer, fold == outer
    search = GridSearchCV(pipe, grid, scoring='matthews_corrcoef', cv=LeaveOneGroupOut(), n_jobs=N_JOBS)
    search.fit(X[tr], y[tr], groups=fold[tr])                      # inner CV: the 4 folds, one held out at a time
    scores[te] = search.predict_proba(X[te])[:, 1]                  # refit on the 4 folds, then the outer fold

    best = search.best_params_
    res = search.cv_results_
    inner_rows += [{'outer_fold': outer, 'layer': l, 'C': c, 'inner_mcc': m, 'inner_mcc_sd': s}
                   for l, c, m, s in zip(res['param_layer__layer'], res['param_lr__C'],
                                         res['mean_test_score'], res['std_test_score'])]
    m = metrics(y[te], (scores[te] > 0.5).astype(int))
    fold_rows.append({'fold': outer, **m, 'inner_cv_mcc': search.best_score_,
                      'layer': best['layer__layer'], 'C': best['lr__C'],
                      'n_iter': int(search.best_estimator_[-1].n_iter_[0])})
    log(f'outer fold {outer}: layer {best["layer__layer"]:2d}, C {best["lr__C"]:<5} '
        f'inner MCC {search.best_score_:.4f} | test fold MCC {m["mcc"]:.4f}, recall {m["recall"]:.3f}, '
        f'FPR {m["fpr"]:.4f} | {time.time() - t0:.0f} s')

pred = (scores > 0.5).astype(int)
cv = pd.DataFrame(fold_rows)
inner = pd.DataFrame(inner_rows)
oof = pd.DataFrame({'UniprotID': meta.index, 'fold': fold, 'true_class': y, 'pred_class': pred, 'scores': scores})
oof.to_csv(HERE / 'oof_predictions.csv', index=False)
cv.to_csv(HERE / 'cv_metrics.csv', index=False)
inner.to_csv(HERE / 'inner_cv_scores.csv', index=False)
assert (cv['n_iter'] < MAX_ITER).all(), 'a refit did not converge'

# ---------------------------------------------------------------- results and guard metrics (D8)
pooled = metrics(y, pred)
neg = y == 0
log()
log(f'MCC {cv["mcc"].mean():.4f} ± {cv["mcc"].std(ddof=0):.4f} (mean ± SD over the 5 outer folds), '
    f'{pooled["mcc"]:.4f} pooled')
log(f'pooled: TP {pooled["tp"]}, FP {pooled["fp"]}, FN {pooled["fn"]}, TN {pooled["tn"]}; '
    f'recall {pooled["recall"]:.4f}, FPR {pooled["fpr"]:.4f}')
log(f'FPR on the {(neg & early_tm).sum()} negatives with an early transmembrane helix: '
    f'{pred[neg & early_tm].mean():.4f}; on the other negatives: {pred[neg & ~early_tm].mean():.4f}')
log(f'inner-CV MCC minus test-fold MCC: {(cv["inner_cv_mcc"] - cv["mcc"]).mean():+.4f} on average')
log()
log(cv[['fold', 'mcc', 'inner_cv_mcc', 'recall', 'fpr', 'layer', 'C']].round(4).to_string(index=False))

# ---------------------------------------------------------------- comparison with the CNN and the SVM (descriptive)
cnn = pd.read_csv(CNN_OOF).set_index('UniprotID').loc[meta.index]
assert (cnn['true_class'].to_numpy() == y).all() and (cnn['fold'].to_numpy() == fold).all()
cnn_pred = cnn['pred_class'].to_numpy()
cnn_fold = [matthews_corrcoef(y[fold == f], cnn_pred[fold == f]) for f in sorted(set(fold))]
table = pd.DataFrame({'model A': cv['mcc'].to_numpy(), 'CNN': cnn_fold, 'SVM': SVM_FOLD_MCC},
                     index=pd.Index(sorted(set(fold)), name='fold'))
table['A - CNN'] = table['model A'] - table['CNN']
table['A - SVM'] = table['model A'] - table['SVM']
log()
log('Descriptive comparison on the same outer folds (MCC):')
log(table.round(3).to_string())

rng = np.random.default_rng(SEED)
idx = rng.integers(0, len(y), size=(N_BOOT, len(y)))                # the same resamples for both models (paired)
diff = mcc_rows(y[idx], pred[idx]) - mcc_rows(y[idx], cnn_pred[idx])
lo, hi = np.percentile(diff, [2.5, 97.5])
log(f'pooled MCC, model A - CNN: {matthews_corrcoef(y, pred) - matthews_corrcoef(y, cnn_pred):+.4f} '
    f'(95% paired bootstrap, {N_BOOT} resamples: {lo:+.4f} to {hi:+.4f})')

long_sp = (y == 1) & (meta['cleavage_pos'].to_numpy() > LONG_SP)
log(f'H1, FPR on the early-TM negatives: model A {pred[neg & early_tm].mean():.4f}, '
    f'CNN {cnn_pred[neg & early_tm].mean():.4f}')
log(f'H2, recall on the {long_sp.sum()} SPs longer than {LONG_SP} residues: model A {pred[long_sp].mean():.4f}, '
    f'CNN {cnn_pred[long_sp].mean():.4f}')
log(f'\ntotal time {time.time() - t0:.0f} s')
(HERE / 'nested_cv_log.txt').write_text('\n'.join(log_lines) + '\n')

# ---------------------------------------------------------------- figure: inner-CV MCC per layer (descriptive)
INK, INK_2, LINE = '#191919', '#666666', '#2370cd'
plt.rcParams.update({
    'font.family': 'sans-serif', 'font.size': 10, 'axes.edgecolor': '#c2c2c2', 'axes.linewidth': 0.8,
    'axes.labelcolor': INK_2, 'axes.titlesize': 11, 'axes.titleweight': 'semibold', 'axes.titlecolor': INK,
    'axes.titlelocation': 'left', 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
    'axes.grid.axis': 'y', 'grid.color': '#e7e7e7', 'grid.linewidth': 0.8, 'axes.axisbelow': True,
    'xtick.color': INK_2, 'ytick.color': INK_2, 'savefig.dpi': 200, 'savefig.bbox': 'tight',
})
ZOOM_FROM = 5                   # right panel: the plateau where the layer is chosen
per_layer = inner.groupby(['outer_fold', 'layer'])['inner_mcc'].max().unstack('outer_fold')   # best C per layer
mean = per_layer.mean(axis=1)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.6), gridspec_kw={'width_ratios': [1, 1.6], 'wspace': 0.25})
for ax, layers in ((ax1, per_layer.index), (ax2, per_layer.index[per_layer.index >= ZOOM_FROM])):
    band = per_layer.loc[layers]
    ax.fill_between(layers, band.min(axis=1), band.max(axis=1), color=LINE, alpha=0.18, linewidth=0)
    ax.plot(layers, mean.loc[layers], color=LINE, linewidth=2)
ax1.set_xlabel('hidden state (0 = embedding layer)')
ax2.set_xlabel('hidden state   (dots: chosen layers; numbers: outer folds)')
ax1.set_xticks([0, 11, 22, 33])
ax1.set_ylabel('inner-CV MCC (best C)')
ax1.set_title('All 34 hidden states')
ax2.set_xticks(range(ZOOM_FROM, 34, 4))
ax2.set_title(f'Zoom on hidden states {ZOOM_FROM}–33')
for layer, folds in cv.groupby('layer')['fold']:            # the layer chosen in each outer fold
    ax2.plot(layer, mean[layer], 'o', color=LINE, markersize=8, markeredgecolor='white', markeredgewidth=2)
    ax2.annotate(', '.join(map(str, folds)), (layer, mean[layer]), xytext=(0, 9), textcoords='offset points',
                 ha='center', fontsize=8.5, color=INK)
fig.suptitle('Linear probe of each ESM-2 layer: mean over the 5 outer folds, band from min to max',
             x=0.125, y=1.05, ha='left', fontsize=11, fontweight='semibold', color=INK)
fig.savefig(HERE / 'mcc_per_layer.png')
