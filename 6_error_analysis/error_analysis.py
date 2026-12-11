"""Error analysis of the four final models (von Heijne, SVM, CNN, ESM-2) on the test set.

    python3 6_error_analysis/error_analysis.py

1. Benchmark: metrics, 95% bootstrap intervals of the MCC, confusion matrices, score distributions.
2. False positives: effect of an N-terminal transmembrane helix, kingdoms and species of the errors.
3. False negatives: SP length, N-terminal composition, the most important SVM features, cleavage region (von Heijne).
4. ESM-2 embedding space: the test errors of ESM-2 on the t-SNE map of its layer 33.

Reads 5_final_models/*/test_predictions.csv (UniprotID, true_class, pred_class, scores), data/Cleaned_merged_dataset.tsv,
data/merged.fasta, data/svm_features.csv, the feature ranking in 5_final_models/svm/SVM_performance.txt and the
t-SNE coordinates in 5_final_models/esm/tsne/tsne_layer33.csv.
Writes:
    6_error_analysis/figures/*.png       the figures
    6_error_analysis/metrics.tsv         test-set metrics of the four models
    6_error_analysis/summary.txt         every number quoted in the README
    6_error_analysis/weblogo/cleavage_region_{FN,positive}.txt   input of the WebLogo server (logos made by hand)
"""
import re
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import (balanced_accuracy_score, confusion_matrix, f1_score, matthews_corrcoef,
                             precision_score, recall_score)
from sklearn.neighbors import NearestNeighbors

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / 'data'
MODELS_DIR = ROOT / '5_final_models'
FIG_DIR = HERE / 'figures'
LOGO_DIR = HERE / 'weblogo'

MODELS = ['von Heijne', 'SVM', 'CNN', 'ESM-2']
FOLDERS = {'von Heijne': 'von_heijne', 'SVM': 'svm', 'CNN': 'cnn', 'ESM-2': 'esm'}
SCORE_NAMES = {'von Heijne': 'PSWM score', 'SVM': 'SVM decision function', 'CNN': 'CNN probability',
               'ESM-2': 'ESM-2 model probability'}
TSNE = MODELS_DIR / 'esm' / 'tsne' / 'tsne_layer33.csv'          # map of tsne_layer.py, all proteins
AA = 'ACDEFGHIKLMNPQRSTVWY'
AA_GROUPS = {'nonpolar': 'GAVLIMP', 'aromatic': 'FWY', 'polar': 'STCNQ', 'positive': 'KRH', 'negative': 'DE'}
KINGDOMS = ['Metazoa', 'Fungi', 'Plants', 'Other']
N_TERM = 40              # N-terminal residues used for the composition of FN and TP
N_BOOT = 2000            # bootstrap resamples
TOP_SPECIES = 4
SHORT_NAMES = {'Saccharomyces cerevisiae (strain ATCC 204508 / S288c)': 'Saccharomyces cerevisiae',
               'Schizosaccharomyces pombe (strain 972 / ATCC 24843)': 'Schizosaccharomyces pombe'}

# ---------------------------------------------------------------- style (same palette as 3_data_analysis)
CLASS_COLORS = {'SP': '#257de0', 'non-SP': '#f47230'}
TP_COLOR, FN_COLOR = '#257de0', '#ec4647'           # correctly found SPs vs missed SPs
CONTEXT_COLOR = '#a6a6a6'
TM_COLOR = '#f47230'                                # negatives with an N-terminal transmembrane helix
INK, INK_2 = '#191919', '#666666'
BLUES = matplotlib.colors.LinearSegmentedColormap.from_list('blues', ['#ffffff', '#cce3fd', '#6aabf1', '#2370cd', '#0e3d7e'])

plt.rcParams.update({
    'figure.facecolor': 'white', 'axes.facecolor': 'white', 'savefig.facecolor': 'white',
    'font.family': 'sans-serif', 'font.size': 10,
    'axes.edgecolor': '#c2c2c2', 'axes.linewidth': 0.8, 'axes.labelcolor': INK_2,
    'axes.titlesize': 11, 'axes.titleweight': 'semibold', 'axes.titlecolor': INK, 'axes.titlelocation': 'left',
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.grid': True, 'axes.grid.axis': 'y', 'grid.color': '#e7e7e7', 'grid.linewidth': 0.8, 'axes.axisbelow': True,
    'xtick.color': INK_2, 'ytick.color': INK_2, 'legend.frameon': False, 'legend.fontsize': 9,
    'lines.linewidth': 2, 'savefig.dpi': 200, 'savefig.bbox': 'tight',
})

summary = []


def report(title, obj):
    """Print a result and keep it for summary.txt."""
    text = obj if isinstance(obj, str) else obj.to_string()
    block = f'## {title}\n{text}\n'
    print(block)
    summary.append(block)


def save(fig, name):
    fig.savefig(FIG_DIR / f'{name}.png')
    plt.close(fig)


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                name = line[1:]
                seqs[name] = ''
            elif name:
                seqs[name] += line
    return seqs


def composition(sequences):
    counts = Counter()
    for s in sequences:
        counts.update(aa for aa in s if aa in AA)
    total = sum(counts.values())
    return pd.Series({aa: counts[aa] / total for aa in AA})


def mcc_from_counts(tp, tn, fp, fn):
    num = tp * tn - fp * fn
    den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return np.where(den > 0, num / np.where(den > 0, den, 1), 0.0)


def bootstrap_mcc(y, preds, idx):
    """MCC of each model on every bootstrap resample (rows of idx); the same resamples for all models (paired)."""
    yb = y[idx]
    out = {}
    for m, p in preds.items():
        pb = p[idx]
        tp = ((yb == 1) & (pb == 1)).sum(1)
        tn = ((yb == 0) & (pb == 0)).sum(1)
        fp = ((yb == 0) & (pb == 1)).sum(1)
        fn = ((yb == 1) & (pb == 0)).sum(1)
        out[m] = mcc_from_counts(tp, tn, fp, fn)
    return out


def boxplot(ax, groups, labels, colors):
    """Horizontal box plots, one colour per group, with a light wash of the same colour."""
    bp = ax.boxplot(groups, orientation='horizontal', widths=0.55, patch_artist=True, tick_labels=labels,
                    medianprops=dict(color=INK, linewidth=2))
    for i, color in enumerate(colors):
        bp['boxes'][i].set(facecolor=matplotlib.colors.to_rgba(color, 0.15), edgecolor=color)
        for part in ('whiskers', 'caps'):
            for line in bp[part][2 * i:2 * i + 2]:
                line.set_color(color)
        bp['fliers'][i].set(marker='o', markersize=3, markerfacecolor=color, markeredgecolor='white')
    ax.invert_yaxis()
    ax.grid(axis='x')
    ax.grid(axis='y', visible=False)


# ---------------------------------------------------------------- data
FIG_DIR.mkdir(exist_ok=True)
LOGO_DIR.mkdir(exist_ok=True)

data = pd.read_csv(DATA / 'Cleaned_merged_dataset.tsv', sep='\t').set_index('ID')
data['organism_name'] = data['organism_name'].replace(SHORT_NAMES)
sequences = read_fasta(DATA / 'merged.fasta')
features = pd.read_csv(DATA / 'svm_features.csv').set_index('id')

thresholds = {'von Heijne': float(pd.read_csv(MODELS_DIR / 'von_heijne' / 'test_metrics.csv')['threshold'].iloc[0]),
              'SVM': 0.0, 'CNN': 0.5, 'ESM-2': 0.5}
pred = {}
for m in MODELS:
    df = pd.read_csv(MODELS_DIR / FOLDERS[m] / 'test_predictions.csv').set_index('UniprotID').sort_index()
    df['category'] = np.select([(df.true_class == 1) & (df.pred_class == 1), (df.true_class == 0) & (df.pred_class == 0),
                                (df.true_class == 0) & (df.pred_class == 1)], ['TP', 'TN', 'FP'], 'FN')
    pred[m] = df
ids = pred['SVM'].index
assert all(pred[m].index.equals(ids) for m in MODELS), 'the models must predict the same test proteins'
y = pred['SVM']['true_class'].to_numpy()

# ---------------------------------------------------------------- 1. benchmark
rows = []
for m in MODELS:
    t, p = pred[m]['true_class'], pred[m]['pred_class']
    tn, fp, fn, tp = confusion_matrix(t, p).ravel()
    rows.append({'model': m, 'MCC': matthews_corrcoef(t, p), 'precision': precision_score(t, p),
                 'recall': recall_score(t, p), 'F1': f1_score(t, p), 'balanced_accuracy': balanced_accuracy_score(t, p),
                 'TP': tp, 'FP': fp, 'FN': fn, 'TN': tn, 'threshold': thresholds[m]})
metrics = pd.DataFrame(rows).set_index('model')

rng = np.random.default_rng(0)
idx = rng.integers(0, len(y), size=(N_BOOT, len(y)))
boot = bootstrap_mcc(y, {m: pred[m]['pred_class'].to_numpy() for m in MODELS}, idx)
metrics['MCC_CI_low'] = [np.percentile(boot[m], 2.5) for m in MODELS]
metrics['MCC_CI_high'] = [np.percentile(boot[m], 97.5) for m in MODELS]
metrics.round(4).to_csv(HERE / 'metrics.tsv', sep='\t')
report(f'1. Test-set metrics (n = {len(y)}: {int(y.sum())} SP, {int((y == 0).sum())} non-SP; '
       f'MCC interval: 95% bootstrap, {N_BOOT} resamples)', metrics.round(3))

diffs = []
for a, b in [('CNN', 'SVM'), ('SVM', 'von Heijne'), ('CNN', 'von Heijne'),
             ('ESM-2', 'CNN'), ('ESM-2', 'SVM'), ('ESM-2', 'von Heijne')]:
    d = boot[a] - boot[b]
    diffs.append({'comparison': f'{a} - {b}', 'MCC difference': metrics.loc[a, 'MCC'] - metrics.loc[b, 'MCC'],
                  'CI low': np.percentile(d, 2.5), 'CI high': np.percentile(d, 97.5),
                  'resamples with difference <= 0': (d <= 0).mean()})
report('1b. Paired bootstrap of the MCC differences', pd.DataFrame(diffs).set_index('comparison').round(3))

fig, ax = plt.subplots(figsize=(7, 0.5 + 0.5 * len(MODELS)))
ys = np.arange(len(MODELS))
ax.hlines(ys, metrics['MCC_CI_low'], metrics['MCC_CI_high'], color=INK_2, linewidth=2)
ax.scatter(metrics['MCC'], ys, s=60, color=INK, edgecolor='white', linewidth=2, zorder=3)
for yv, m in zip(ys, MODELS):
    ax.text(metrics.loc[m, 'MCC_CI_high'] + 0.008, yv, f"{metrics.loc[m, 'MCC']:.3f}", va='center', color=INK_2, fontsize=9)
ax.set_yticks(ys, MODELS)
ax.set_ylim(len(MODELS) - 0.4, -0.6)
ax.grid(axis='x')
ax.grid(axis='y', visible=False)
ax.tick_params(axis='y', length=0)
ax.set_xlabel('MCC on the test set (95% bootstrap interval)')
ax.set_title('Matthews correlation coefficient of the four models')
save(fig, 'benchmark_mcc')

fig, axes = plt.subplots(1, len(MODELS), figsize=(3.7 * len(MODELS), 3.4))
for ax, m in zip(axes, MODELS):
    cm = confusion_matrix(pred[m]['true_class'], pred[m]['pred_class'])
    rates = cm / cm.sum(axis=1, keepdims=True)
    ax.imshow(rates, cmap=BLUES, vmin=0, vmax=1)
    for i in range(2):
        for j in range(2):
            ax.text(j, i, f'{cm[i, j]}\n{100 * rates[i, j]:.1f}%', ha='center', va='center', fontsize=10,
                    color='white' if rates[i, j] > 0.5 else INK)
    ax.set_xticks([0, 1], ['non-SP', 'SP'])
    ax.set_yticks([0, 1], ['non-SP', 'SP'])
    ax.set_xlabel('Predicted class')
    ax.set_ylabel('True class' if m == MODELS[0] else '')
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title(m)
fig.suptitle('Confusion matrices on the test set (colour: % of the true class)', x=0.02, ha='left', fontweight='semibold', color=INK)
fig.tight_layout()
save(fig, 'confusion_matrices')

fig, axes = plt.subplots(1, len(MODELS), figsize=(3.7 * len(MODELS), 3.4))
for ax, m in zip(axes, MODELS):
    df = pred[m]
    bins = np.linspace(df['scores'].min(), df['scores'].max(), 41)
    for label, cls in [('non-SP', 0), ('SP', 1)]:
        values = df.loc[df['true_class'] == cls, 'scores']
        ax.hist(values, bins=bins, histtype='stepfilled', color=CLASS_COLORS[label], alpha=0.12)
        ax.hist(values, bins=bins, histtype='step', color=CLASS_COLORS[label], linewidth=1.5, label=f'true {label}')
    ax.axvline(thresholds[m], color=INK, linewidth=1.2, linestyle='--', label='threshold')
    ax.set_yscale('log')
    ax.set_xlabel(SCORE_NAMES[m])
    ax.set_ylabel('Proteins (log scale)' if m == MODELS[0] else '')
    ax.set_title(f'{m} (threshold {thresholds[m]:.2f})')
fig.legend(*axes[0].get_legend_handles_labels()[:1], ['true non-SP', 'true SP', 'threshold'], loc='lower center', ncol=3,
           bbox_to_anchor=(0.5, -0.08))
fig.suptitle('Score distributions on the test set: errors are the proteins on the wrong side of the threshold',
             x=0.02, ha='left', fontweight='semibold', color=INK)
fig.tight_layout()
save(fig, 'score_distributions')

# ---------------------------------------------------------------- 2. false positives
tm = data.loc[ids, 'early_trans'].astype(bool).to_numpy()
neg = y == 0
rows = []
for m in MODELS:
    p = pred[m]['pred_class'].to_numpy()
    fp_all, n_all = int((p[neg] == 1).sum()), int(neg.sum())
    fp_tm, n_tm = int((p[neg & tm] == 1).sum()), int((neg & tm).sum())
    fp_no, n_no = int((p[neg & ~tm] == 1).sum()), int((neg & ~tm).sum())
    rows.append({'model': m, 'FPR all negatives': fp_all / n_all, 'FP / negatives': f'{fp_all}/{n_all}',
                 'FPR with TM helix': fp_tm / n_tm, 'FP / TM negatives': f'{fp_tm}/{n_tm}',
                 'FPR without TM helix': fp_no / n_no, 'share of FP with TM helix': fp_tm / fp_all if fp_all else np.nan})
fpr = pd.DataFrame(rows).set_index('model')
report('2. False positive rate of all negatives vs negatives with a transmembrane helix starting before residue 90',
       fpr.round(4))

fig, ax = plt.subplots(figsize=(7, 0.9 + 0.5 * len(MODELS)))
ax.hlines(ys, fpr['FPR all negatives'], fpr['FPR with TM helix'], color='#e7e7e7', linewidth=3)
ax.scatter(fpr['FPR all negatives'], ys, s=60, color=CONTEXT_COLOR, edgecolor='white', linewidth=2, zorder=3,
           label=f'all negatives (n = {int(neg.sum())})')
ax.scatter(fpr['FPR with TM helix'], ys, s=60, color=TM_COLOR, edgecolor='white', linewidth=2, zorder=3,
           label=f'negatives with a TM helix before residue 90 (n = {int((neg & tm).sum())})')
for yv, m in zip(ys, MODELS):
    ax.text(fpr.loc[m, 'FPR with TM helix'] + 0.005, yv, f"{100 * fpr.loc[m, 'FPR with TM helix']:.1f}%",
            va='center', color=INK_2, fontsize=9)
    ax.text(fpr.loc[m, 'FPR all negatives'] - 0.005, yv, f"{100 * fpr.loc[m, 'FPR all negatives']:.1f}%",
            va='center', ha='right', color=INK_2, fontsize=9)
ax.set_yticks(ys, MODELS)
ax.set_xlim(-0.03, max(0.25, fpr['FPR with TM helix'].max() + 0.04))
ax.set_ylim(len(MODELS) - 0.4, -0.6)
ax.grid(axis='x')
ax.grid(axis='y', visible=False)
ax.tick_params(axis='y', length=0)
ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
ax.set_xlabel('False positive rate')
ax.set_title('An N-terminal transmembrane helix raises the false positive rate')
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.3), ncol=2)
save(fig, 'fpr_tm_helix')

# kingdoms of the errors, as counts: too few errors for a test, the figure is only descriptive
kingdom = data.loc[ids, 'kingdom'].to_numpy()
fig, axes = plt.subplots(1, 2, figsize=(11, 3.3))
kingdom_tables = []
for ax, (cat, title, cls, cls_name) in zip(axes, [('FP', 'False positives', 0, 'non-SP'),
                                                  ('FN', 'Missed SPs (false negatives)', 1, 'SP')]):
    tab = pd.DataFrame({m: pd.Series(kingdom[pred[m]['category'].to_numpy() == cat]).value_counts() for m in MODELS})
    tab = tab.T.reindex(index=MODELS, columns=KINGDOMS).fillna(0).astype(int)
    tab['Total'] = tab.sum(axis=1)
    n_test = pd.Series(kingdom[y == cls]).value_counts().reindex(KINGDOMS, fill_value=0)
    n_test['Total'] = n_test.sum()
    vmax = max(tab[KINGDOMS].to_numpy().max(), 1)
    for i, m in enumerate(MODELS):
        for j, k in enumerate(tab.columns):
            v = tab.loc[m, k]
            shade = 'white' if k == 'Total' else BLUES(0.35 * v / vmax)
            ax.add_patch(matplotlib.patches.Rectangle((j, i), 1, 1, facecolor=shade, edgecolor='#e7e7e7', linewidth=0.8))
            ax.text(j + 0.5, i + 0.5, str(v), ha='center', va='center', fontsize=10.5, color=INK,
                    fontweight='semibold' if k == 'Total' else 'normal')
    ax.set_xlim(0, len(tab.columns))
    ax.set_ylim(len(MODELS), 0)
    ax.xaxis.tick_top()
    ax.set_xticks(np.arange(len(tab.columns)) + 0.5, [f'{k}\nn = {n_test[k]:,}' for k in tab.columns])
    ax.set_yticks(np.arange(len(MODELS)) + 0.5, MODELS)
    ax.tick_params(length=0)
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title(title, pad=34)
    kingdom_tables.append(pd.concat([tab, n_test.to_frame(f'test {cls_name}').T]).rename(index=lambda r: f'{cat}  {r}'))
fig.text(0.5, -0.04, 'Numbers of test proteins. n: test non-SP proteins of the kingdom (false positives), test SPs of the kingdom (missed SPs).',
         ha='center', fontsize=9, color=INK_2)
fig.tight_layout(w_pad=3)
save(fig, 'errors_by_kingdom')
report('2b. Kingdoms of the test errors (counts; last row of each block: test proteins of the class)',
       pd.concat(kingdom_tables))

cats = ['TN', 'FP', 'TP', 'FN']
top = data.loc[ids, 'organism_name'].value_counts().head(TOP_SPECIES).index
species = data.loc[ids, 'organism_name'].where(data.loc[ids, 'organism_name'].isin(top), 'Other species').to_numpy()
species_tables = []
for m in MODELS:
    tab = pd.crosstab(pred[m]['category'].to_numpy(), species).reindex(index=cats, columns=list(top) + ['Other species'], fill_value=0)
    species_tables.append((100 * tab.div(tab.sum(axis=1), axis=0)).round(1).rename(index=lambda c: f'{m} {c}'))
report(f'2c. Top {TOP_SPECIES} species of TN, FP, TP and FN (% of the category)', pd.concat(species_tables))

# ---------------------------------------------------------------- 3. false negatives
positives = {m: pred[m][pred[m]['true_class'] == 1] for m in MODELS}
sp_len = {m: {c: data.loc[positives[m].index[positives[m]['category'] == c], 'cleavage_pos'] for c in ['TP', 'FN']}
          for m in MODELS}
rows = []
for m in MODELS:
    for c in ['TP', 'FN']:
        v = sp_len[m][c]
        rows.append({'model': m, 'group': c, 'n': len(v), 'median': v.median(), 'mean': v.mean(),
                     '% shorter than 20': 100 * (v < 20).mean(), '% longer than 30': 100 * (v > 30).mean()})
report('3. SP length of TP and FN', pd.DataFrame(rows).set_index(['model', 'group']).round(1))

fig, ax = plt.subplots(figsize=(7, 1.2 * len(MODELS)))
groups, labels, colors = [], [], []
for m in MODELS:
    for c, color in [('TP', TP_COLOR), ('FN', FN_COLOR)]:
        groups.append(sp_len[m][c])
        labels.append(f'{m} {c} (n = {len(sp_len[m][c])})')
        colors.append(color)
boxplot(ax, groups, labels, colors)
ax.set_xlabel('SP length (residues)')
ax.set_title('Signal peptide length of the found (TP) and missed (FN) SPs')
save(fig, 'fn_sp_length')

comp_rows, group_rows = {}, []
for m in MODELS:
    for c in ['TP', 'FN']:
        seqs = [sequences[i][:N_TERM] for i in positives[m].index[positives[m]['category'] == c]]
        comp = composition(seqs)
        comp_rows[(m, c)] = comp
        group_rows.append(pd.Series({g: comp[list(aas)].sum() for g, aas in AA_GROUPS.items()}, name=f'{m} {c}'))
comp_df = pd.DataFrame(comp_rows)
diff = pd.DataFrame({m: comp_df[(m, 'FN')] - comp_df[(m, 'TP')] for m in MODELS})
report(f'3b. Composition of the first {N_TERM} residues: FN - TP (largest differences)',
       diff.loc[diff.abs().max(axis=1).sort_values(ascending=False).index[:8]].round(3))
report(f'3c. Composition of the first {N_TERM} residues by physico-chemical group', pd.DataFrame(group_rows).round(3))

order = [aa for g in AA_GROUPS.values() for aa in g]
fig, axes = plt.subplots(len(MODELS), 1, figsize=(11, 2.4 * len(MODELS)), sharex=True, sharey=True)
xs = np.arange(len(order))
for ax, m in zip(axes, MODELS):
    ax.vlines(xs, comp_df.loc[order, (m, 'TP')], comp_df.loc[order, (m, 'FN')], color='#e7e7e7', linewidth=3)
    ax.scatter(xs, comp_df.loc[order, (m, 'TP')], s=40, color=TP_COLOR, edgecolor='white', linewidth=1.5, zorder=3,
               label=f"TP (n = {(positives[m]['category'] == 'TP').sum()})")
    ax.scatter(xs, comp_df.loc[order, (m, 'FN')], s=40, color=FN_COLOR, edgecolor='white', linewidth=1.5, zorder=3,
               label=f"FN (n = {(positives[m]['category'] == 'FN').sum()})")
    ax.set_title(m)
    ax.set_ylabel('Frequency')
    ax.legend(loc='upper right', ncol=2)
axes[-1].set_xticks(xs, order)
axes[-1].tick_params(axis='x', length=0)
fig.suptitle(f'Amino acid composition of the first {N_TERM} residues of the found (TP) and missed (FN) SPs',
             x=0.02, ha='left', fontweight='semibold', color=INK)
fig.tight_layout()
save(fig, 'fn_nterm_composition')

# the 3 most important SVM features (Random Forest ranking written by SVM_final.py)
perf = (MODELS_DIR / 'svm' / 'SVM_performance.txt').read_text()
ranking = [int(i) for i in re.search(r'Features ordered by RF importance: \[([\d\s]+)\]', perf).group(1).split()]
top_features = [features.columns[i] for i in ranking[:3]]
feature_labels = {'kd_len': 'residues around the hydropathy maximum with value >= 2',
                  'signal_max': 'max signal-sequence helical potential',
                  'max_kd': 'max Kyte-Doolittle hydropathy'}
svm_pos = positives['SVM']
rows = []
fig, axes = plt.subplots(1, 3, figsize=(11, 2.8), sharey=True)
for ax, f in zip(axes, top_features):
    vals = [features.loc[svm_pos.index[svm_pos['category'] == c], f] for c in ['TP', 'FN']]
    for c, v in zip(['TP', 'FN'], vals):
        rows.append({'feature': f, 'group': c, 'n': len(v), 'median': v.median(), 'mean': v.mean()})
    boxplot(ax, vals, [f'TP (n = {len(vals[0])})', f'FN (n = {len(vals[1])})'], [TP_COLOR, FN_COLOR])
    ax.set_title(f)
    ax.set_xlabel(feature_labels.get(f, ''), fontsize=9)
fig.suptitle('The three most important SVM features in found (TP) and missed (FN) SPs', x=0.02, ha='left',
             fontweight='semibold', color=INK)
fig.tight_layout()
save(fig, 'fn_svm_features')
report('3d. The 3 most important SVM features (Random Forest ranking) in SVM TP and FN',
       pd.DataFrame(rows).set_index(['feature', 'group']).round(3))

# von Heijne: cleavage region of the FN and of all the other SPs, for WebLogo
vh_fn = set(pred['von Heijne'].index[pred['von Heijne']['category'] == 'FN'])
sp_ids = set(data.index[data['class'] == 1])
with open(LOGO_DIR / 'cleavage_region_FN.txt', 'w') as f_fn, open(LOGO_DIR / 'cleavage_region_positive.txt', 'w') as f_pos:
    for name, seq in sequences.items():                    # merged.fasta order
        if name not in sp_ids:
            continue
        c = data.loc[name, 'cleavage_pos']
        print(seq[c - 13:c + 2], file=f_fn if name in vh_fn else f_pos)    # positions -13 to +2
report('3e. von Heijne cleavage regions written for WebLogo',
       f'FN: {len(vh_fn)} sequences, all the other SPs (training set and test TP): {len(sp_ids) - len(vh_fn)} sequences')

# ---------------------------------------------------------------- 4. ESM-2 embedding space
# t-SNE map of the mean embedding of ESM-2 layer 33 (5_final_models/esm/tsne/tsne_layer.py, all 9728 proteins; no label used)
tsne = pd.read_csv(TSNE).set_index('UniprotID')
train_map = tsne[tsne['fold'] != -1]
fig, ax = plt.subplots(figsize=(7, 5.6))
for label, cls in (('non-SP', 0), ('SP', 1)):                              # training proteins as the background
    s = train_map[train_map['class'] == cls]
    ax.scatter(s['tsne_1'], s['tsne_2'], s=4, color=CLASS_COLORS[label], alpha=0.45, linewidth=0)
cat = pred['ESM-2']['category']
fn_xy, fp_xy = tsne.loc[cat.index[cat == 'FN']], tsne.loc[cat.index[cat == 'FP']]
ax.scatter(fn_xy['tsne_1'], fn_xy['tsne_2'], s=60, color=FN_COLOR, edgecolor=INK, linewidth=1.0, zorder=3)
ax.scatter(fp_xy['tsne_1'], fp_xy['tsne_2'], s=70, color='white', marker='x', linewidth=4.0, zorder=3)   # white halo
ax.scatter(fp_xy['tsne_1'], fp_xy['tsne_2'], s=70, color=INK, marker='x', linewidth=2.0, zorder=4)
ax.set_xticks([]); ax.set_yticks([])
ax.grid(False)
for spine in ax.spines.values():
    spine.set_visible(True)
ax.set_xlabel('t-SNE 1'); ax.set_ylabel('t-SNE 2')
ax.set_title('ESM-2 test errors on the t-SNE map of its layer 33')
Line2D = matplotlib.lines.Line2D
ax.legend(handles=[Line2D([], [], marker='o', ls='', color=CLASS_COLORS['non-SP'], alpha=0.8, markersize=5, label='training non-SP'),
                   Line2D([], [], marker='o', ls='', color=CLASS_COLORS['SP'], alpha=0.8, markersize=5, label='training SP'),
                   Line2D([], [], marker='o', ls='', color=FN_COLOR, markeredgecolor=INK, markersize=8, label=f'test SP missed ({len(fn_xy)})'),
                   Line2D([], [], marker='x', ls='', color=INK, markeredgewidth=2.0, markersize=8, label=f'test false positive ({len(fp_xy)})')],
          loc='upper center', bbox_to_anchor=(0.5, -0.08), ncol=4, handletextpad=0.2, columnspacing=1.2)
save(fig, 'tsne_test_errors')
fp_tm = int(tm[cat.to_numpy() == 'FP'].sum())
errors = pd.concat([fn_xy.assign(error='FN'), fp_xy.assign(error='FP')])[['error', 'tsne_1', 'tsne_2']]
K_NEIGHBOURS = 15                                      # SP share among the nearest training proteins on the map
nn = NearestNeighbors(n_neighbors=K_NEIGHBOURS).fit(train_map[['tsne_1', 'tsne_2']].to_numpy())
_, idx = nn.kneighbors(errors[['tsne_1', 'tsne_2']].to_numpy())
errors[f'SP share of {K_NEIGHBOURS} nearest training proteins'] = train_map['class'].to_numpy()[idx].mean(axis=1).round(2)
report('4. ESM-2 test errors placed on the t-SNE map of layer 33',
       f'FN {len(fn_xy)}, FP {len(fp_xy)} ({fp_tm} with an N-terminal TM helix)\n{errors.to_string()}')

(HERE / 'summary.txt').write_text('\n'.join(summary))
print(f'figures written to {FIG_DIR}')
