"""Final ESM model, step 1: choose the ESM-2 layer (DECISIONS.md, D7).

The grid of model A (layer ∈ {0, ..., 33} × C ∈ {0.01, 0.1, 1, 10}; masked mean embedding of the layer →
standardisation → logistic regression) is rerun with a 5-fold CV on the training folds 1-5, each fold held out once.
The layer with the best mean MCC is the input of the final model B (../esm_final.ipynb).
The test set (fold -1) is dropped right after loading.

Outputs (next to this script):
    layer_selection.csv   mean and SD of the 5-fold MCC of every (layer, C)
    layer_selection.json  the chosen layer and C, with their CV MCC

Run: python 5_final_models/esm/layer_selection/select_layer.py   (~3 min on 16 CPU cores)
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, LeaveOneGroupOut
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EMB_DIR = ROOT / '4_method_validation' / 'esm' / 'embeddings'
TSV = ROOT / 'data' / 'Cleaned_merged_dataset.tsv'
LAYERS = list(range(34))
CS = [0.01, 0.1, 1, 10]
N_JOBS = 8                      # each worker copies the training rows of all 34 layers (~0.7 GB)


class LayerSelector(BaseEstimator, TransformerMixin):
    """Keeps the mean embedding of one ESM-2 hidden state: (n, 34, 1280) -> (n, 1280), as in model A."""

    def __init__(self, layer=33):
        self.layer = layer

    def fit(self, X, y=None):
        return self

    def transform(self, X):
        return X[:, self.layer].astype(np.float32)


ids = (EMB_DIR / 'ids.txt').read_text().split()
meta = pd.read_csv(TSV, sep='\t').set_index('ID').loc[ids]
train = (meta['fold'] != -1).to_numpy()                             # drop the test set (D1)
meta = meta[train]
X = np.ascontiguousarray(np.load(EMB_DIR / 'mean_embeddings.npy', mmap_mode='r')[:, train].transpose(1, 0, 2))
y = meta['class'].to_numpy()
fold = meta['fold'].to_numpy()

pipe = Pipeline([('layer', LayerSelector()), ('scale', StandardScaler()),
                 ('lr', LogisticRegression(max_iter=2000, random_state=0))])
search = GridSearchCV(pipe, {'layer__layer': LAYERS, 'lr__C': CS}, scoring='matthews_corrcoef',
                      cv=LeaveOneGroupOut(), n_jobs=N_JOBS, refit=False)   # only the choice is needed
search.fit(X, y, groups=fold)

res = search.cv_results_
table = pd.DataFrame({'layer': res['param_layer__layer'], 'C': res['param_lr__C'],
                      'cv_mcc': res['mean_test_score'], 'cv_mcc_sd': res['std_test_score']})
table.to_csv(HERE / 'layer_selection.csv', index=False)
best = search.best_params_
choice = {'layer': int(best['layer__layer']), 'C': float(best['lr__C']), 'cv_mcc': float(search.best_score_),
          'n_proteins': int(len(y)), 'folds': sorted(int(f) for f in set(fold))}
(HERE / 'layer_selection.json').write_text(json.dumps(choice, indent=2) + '\n')

print(f'{len(y)} training proteins; 5-fold CV of {len(table)} (layer, C) combinations')
print(table.sort_values('cv_mcc', ascending=False).head(8).round(4).to_string(index=False))
print(f"chosen: layer {choice['layer']}, C {choice['C']} (CV MCC {choice['cv_mcc']:.4f})")
