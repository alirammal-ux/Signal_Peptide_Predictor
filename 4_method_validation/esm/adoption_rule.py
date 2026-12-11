"""Adoption rule of the ESM model (DECISIONS.md, repository root): model B against model A.

Model B becomes the ESM model only if both conditions hold:
    1. its out-of-fold MCC on the 7782 training proteins is higher than model A's;
    2. the paired-bootstrap 95% interval of the difference (2000 resamples) excludes zero.

The guard metrics of D8 (recall, FPR, FPR on the negatives with an early transmembrane helix) are reported with their
paired-bootstrap intervals; the comparison with the one-hot CNN is descriptive.

Inputs: model_a/oof_predictions.csv, model_b/oof_predictions.csv, ../cnn/oof_predictions.csv, data/Cleaned_merged_dataset.tsv
Output: adoption_rule.txt

Run: python 4_method_validation/esm/adoption_rule.py   (a few seconds)
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
N_BOOT, SEED = 2000, 0
LONG_SP = 30                    # H2: signal peptides longer than 30 residues

meta = pd.read_csv(ROOT / 'data' / 'Cleaned_merged_dataset.tsv', sep='\t').set_index('ID')
oof = {name: pd.read_csv(path).set_index('UniprotID')
       for name, path in [('A', HERE / 'model_a' / 'oof_predictions.csv'),
                          ('B', HERE / 'model_b' / 'oof_predictions.csv'),
                          ('CNN', ROOT / '4_method_validation' / 'cnn' / 'oof_predictions.csv')]}
ids = oof['A'].index
for name, df in oof.items():                                   # same proteins, folds and labels in every file
    assert set(df.index) == set(ids) and len(df) == len(ids), name
    oof[name] = df.loc[ids]
    assert (oof[name]['true_class'] == oof['A']['true_class']).all() and (oof[name]['fold'] == oof['A']['fold']).all()
meta = meta.loc[ids]
y = oof['A']['true_class'].to_numpy()
fold = oof['A']['fold'].to_numpy()
pred = {name: df['pred_class'].to_numpy() for name, df in oof.items()}
early_tm = meta['early_trans'].astype(bool).to_numpy() & (y == 0)
long_sp = (y == 1) & (meta['cleavage_pos'].to_numpy() > LONG_SP)

lines = []


def out(text=''):
    print(text)
    lines.append(str(text))


def counts(yy, pp):
    """TP, TN, FP, FN along the last axis."""
    return (((yy == 1) & (pp == 1)).sum(-1).astype(float), ((yy == 0) & (pp == 0)).sum(-1).astype(float),
            ((yy == 0) & (pp == 1)).sum(-1).astype(float), ((yy == 1) & (pp == 0)).sum(-1).astype(float))


def mcc(yy, pp):
    tp, tn, fp, fn = counts(yy, pp)
    den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return np.where(den > 0, (tp * tn - fp * fn) / np.where(den > 0, den, 1), 0.0)


def recall(yy, pp):
    tp, tn, fp, fn = counts(yy, pp)
    return tp / np.maximum(tp + fn, 1)


def fpr(yy, pp):
    tp, tn, fp, fn = counts(yy, pp)
    return fp / np.maximum(fp + tn, 1)


METRICS = {'MCC': (mcc, None), 'recall': (recall, None), 'FPR': (fpr, None), 'FPR, early-TM negatives': (fpr, early_tm)}

# the same resamples of proteins for every model and metric (paired)
idx = np.random.default_rng(SEED).integers(0, len(y), size=(N_BOOT, len(y)))


def compare(a, b):
    """Rows: metric of a, metric of b, difference b - a with its paired-bootstrap 95% interval."""
    rows = []
    for name, (f, subset) in METRICS.items():
        if subset is None:
            va, vb = float(f(y, pred[a])), float(f(y, pred[b]))
            boot = f(y[idx], pred[b][idx]) - f(y[idx], pred[a][idx])
        else:                                                  # metric restricted to a subset of proteins
            va, vb = float(f(y[subset], pred[a][subset])), float(f(y[subset], pred[b][subset]))
            w = subset[idx]
            boot = f(np.where(w, y[idx], 2), np.where(w, pred[b][idx], 2)) - f(np.where(w, y[idx], 2), np.where(w, pred[a][idx], 2))
        lo, hi = np.percentile(boot, [2.5, 97.5])
        rows.append({'metric': name, a: va, b: vb, f'{b} - {a}': vb - va, '95% CI low': lo, '95% CI high': hi})
    return pd.DataFrame(rows).set_index('metric')


# ---------------------------------------------------------------- the rule: B against A
out(f'{len(y)} training proteins ({y.sum()} SP), out-of-fold predictions of the nested cross-validations')
out()
per_fold = pd.DataFrame({name: [float(mcc(y[fold == f], pred[name][fold == f])) for f in sorted(set(fold))]
                         for name in ('A', 'B', 'CNN')}, index=pd.Index(sorted(set(fold)), name='outer fold'))
per_fold['B - A'] = per_fold['B'] - per_fold['A']
out('MCC per outer fold')
out(per_fold.round(4).to_string())
out(f"mean ± SD (ddof=0): A {per_fold['A'].mean():.4f} ± {per_fold['A'].std(ddof=0):.4f}, "
    f"B {per_fold['B'].mean():.4f} ± {per_fold['B'].std(ddof=0):.4f}")
out()
ab = compare('A', 'B')
out(f'Model B against model A, paired bootstrap ({N_BOOT} resamples, seed {SEED})')
out(ab.round(4).to_string())
d, lo, hi = ab.loc['MCC', 'B - A'], ab.loc['MCC', '95% CI low'], ab.loc['MCC', '95% CI high']
higher, excludes_zero = d > 0, lo > 0 or hi < 0
out()
out(f'rule 1, out-of-fold MCC of B higher than A: {"yes" if higher else "no"} ({d:+.4f})')
out(f'rule 2, 95% interval excludes zero: {"yes" if excludes_zero else "no"} ({lo:+.4f} to {hi:+.4f})')
out(f'VERDICT: {"model B is adopted" if higher and excludes_zero else "model A is kept"}')

# ---------------------------------------------------------------- descriptive
out()
out('Descriptive (not part of the rule)')
err = {name: pred[name] != y for name in pred}
out(f"errors: A {err['A'].sum()}, B {err['B'].sum()}, both {(err['A'] & err['B']).sum()}, "
    f"only A {(err['A'] & ~err['B']).sum()}, only B {(~err['A'] & err['B']).sum()}")
out(f"H1, FPR on the {early_tm.sum()} early-TM negatives: A {pred['A'][early_tm].mean():.4f}, "
    f"B {pred['B'][early_tm].mean():.4f}, CNN {pred['CNN'][early_tm].mean():.4f}")
out(f"H2, recall on the {long_sp.sum()} SPs longer than {LONG_SP} residues: A {pred['A'][long_sp].mean():.4f}, "
    f"B {pred['B'][long_sp].mean():.4f}, CNN {pred['CNN'][long_sp].mean():.4f}")
out()
out('Model B against the one-hot CNN')
out(compare('CNN', 'B').round(4).to_string())

(HERE / 'adoption_rule.txt').write_text('\n'.join(lines) + '\n')
