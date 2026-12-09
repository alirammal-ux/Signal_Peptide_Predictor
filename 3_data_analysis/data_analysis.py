"""Data analysis of the signal peptide dataset.

Checks that the dataset is biologically sensible and that the 5 training folds and the test set are comparable:
amino acid composition, cleavage site, protein length, signal peptide (SP) length and taxonomy.

    python3 3_data_analysis/data_analysis.py

Reads data/Cleaned_merged_dataset.tsv, data/merged.fasta and data/reference/aa_composition_swissprot.tsv.
Writes:
    3_data_analysis/figures/*.png        the figures
    3_data_analysis/summary.txt          every number quoted in the README
    3_data_analysis/weblogo/cleavage_region_{train,test}.txt   input of the WebLogo server (logos made by hand)
    data/reference/background_freq.tsv   Swiss-Prot amino acid frequencies, the background of the von Heijne PSWM
"""
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / 'data'
FIG_DIR = HERE / 'figures'
LOGO_DIR = HERE / 'weblogo'

AA = 'ACDEFGHIKLMNPQRSTVWY'
AA_GROUPS = {'nonpolar': 'GAVLIMP', 'aromatic': 'FWY', 'polar': 'STCNQ', 'positive': 'KRH', 'negative': 'DE'}
SETS = ['Fold 1', 'Fold 2', 'Fold 3', 'Fold 4', 'Fold 5', 'Test']
KINGDOMS = ['Metazoa', 'Fungi', 'Plants', 'Other']
TOP_SPECIES = 6
SHORT_NAMES = {'Saccharomyces cerevisiae (strain ATCC 204508 / S288c)': 'Saccharomyces cerevisiae',
               'Schizosaccharomyces pombe (strain 972 / ATCC 24843)': 'Schizosaccharomyces pombe'}

# ---------------------------------------------------------------- style
# Colours checked for colour-vision deficiency; each entity keeps its colour in every figure.
CLASS_COLORS = {'SP': '#257de0', 'non-SP': '#f47230'}
CONTEXT_COLOR = '#a6a6a6'      # reference values and the 5 training folds
TEST_COLOR = '#ec4647'         # the test set
KINGDOM_COLORS = {'Metazoa': '#6a4ce2', 'Fungi': '#ee7fac', 'Plants': '#008a17', 'Other': '#a6a6a6'}
KINGDOM_TEXT = {'Metazoa': 'white', 'Fungi': '#0b0b0b', 'Plants': 'white', 'Other': '#0b0b0b'}
INK, INK_2 = '#191919', '#666666'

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
    """Frequency of the 20 standard amino acids in a list of sequences (other residues are not counted)."""
    counts = Counter()
    for s in sequences:
        counts.update(aa for aa in s if aa in AA)
    total = sum(counts.values())
    return pd.Series({aa: counts[aa] / total for aa in AA})


def mean_composition(sequences):
    """Average of the per-protein amino acid frequencies: every protein weighs the same, whatever its length."""
    return pd.DataFrame([composition([s]) for s in sequences]).mean()


# ---------------------------------------------------------------- data
FIG_DIR.mkdir(exist_ok=True)
LOGO_DIR.mkdir(exist_ok=True)

data = pd.read_csv(DATA / 'Cleaned_merged_dataset.tsv', sep='\t')
data['label'] = data['class'].map({1: 'SP', 0: 'non-SP'})
data['set'] = ['Test' if f == -1 else f'Fold {f}' for f in data['fold']]
data['organism_name'] = data['organism_name'].replace(SHORT_NAMES)
sequences = read_fasta(DATA / 'merged.fasta')

pos = data[data['class'] == 1].copy()
pos['seq'] = pos['ID'].map(sequences)
fasta_order = {name: i for i, name in enumerate(sequences)}
pos = pos.sort_values('ID', key=lambda ids: ids.map(fasta_order))         # same order as merged.fasta
pos['sp_region'] = [s[:c] for s, c in zip(pos['seq'], pos['cleavage_pos'])]   # residue 1 to the cleavage site

table = pd.crosstab(data['set'], data['label'], margins=True, margins_name='Total').reindex(SETS + ['Total'])
report('1. Dataset: proteins per set and class', table[['SP', 'non-SP', 'Total']])

# ---------------------------------------------------------------- 2. amino acid composition
# Swiss-Prot background (percentages -> frequencies), also used by the von Heijne PSWM
bg = pd.read_csv(DATA / 'reference' / 'aa_composition_swissprot.tsv', sep='\t')
bg.rename(columns={'Percent': 'freq_back', '1-letter code': 'aa'}, inplace=True)
bg['freq_back'] = bg['freq_back'].str.replace('%', '', regex=False).astype(float)
bg['freq_back'] /= 100
bg.to_csv(DATA / 'reference' / 'background_freq.tsv', sep='\t', index=False)

comp = pd.DataFrame({
    'SP': composition(pos['sp_region']),
    'SP from residue 2': composition(r[1:] for r in pos['sp_region']),
    'Swiss-Prot': bg.set_index('aa')['freq_back'],
})
comp['SP / Swiss-Prot'] = comp['SP'] / comp['Swiss-Prot']
report('2. Amino acid composition of the SP region (all positives) vs Swiss-Prot',
       comp.sort_values('SP / Swiss-Prot', ascending=False).round(3))

order = [aa for group in AA_GROUPS.values() for aa in group]
x, centers, pos_x = 0.0, {}, []
for name, group in AA_GROUPS.items():
    start = x
    for _ in group:
        pos_x.append(x)
        x += 1
    centers[name] = (start + x - 1) / 2
    x += 0.8                                   # gap between groups
pos_x = np.array(pos_x)

fig, ax = plt.subplots(figsize=(11, 4.2))
w = 0.38
ax.bar(pos_x - w / 2, comp.loc[order, 'SP'], w, color=CLASS_COLORS['SP'], label='Signal peptides (residue 1 to cleavage site)')
ax.bar(pos_x + w / 2, comp.loc[order, 'Swiss-Prot'], w, color=CONTEXT_COLOR, label='Swiss-Prot background')
ax.set_xticks(pos_x, order)
ax.tick_params(axis='x', length=0)
for name, cx in centers.items():
    ax.text(cx, -0.11, name, transform=ax.get_xaxis_transform(), ha='center', va='top', color=INK_2)
ax.set_ylabel('Frequency')
ax.set_title('Amino acid composition of the signal peptides')
ax.legend(loc='upper right')
save(fig, 'aa_composition_sp_vs_background')

# composition of the whole positive sequences in each set, averaged per protein (pooled counts would let one very
# long protein dominate a fold: P05790, 5263 residues and 2415 glycines, would raise glycine in fold 3 from 0.076 to 0.102)
by_set = pd.DataFrame({s: mean_composition(pos.loc[pos['set'] == s, 'seq']) for s in SETS})
spread = (by_set.max(axis=1) - by_set.min(axis=1))
report('2b. Amino acid composition of the positive sequences by set (mean per protein)',
       by_set.loc[order].round(3).to_string() + f'\nlargest difference between sets: {spread.max():.4f} ({spread.idxmax()})')

fig, ax = plt.subplots(figsize=(11, 3.8))
xs = np.arange(len(order))
for s in SETS[:-1]:
    ax.scatter(xs, by_set.loc[order, s], s=36, color=CONTEXT_COLOR, edgecolor='white', linewidth=1.5, zorder=2,
               label='Training folds (5)' if s == 'Fold 1' else None)
ax.scatter(xs, by_set.loc[order, 'Test'], s=44, color=TEST_COLOR, edgecolor='white', linewidth=1.5, zorder=3, label='Test set')
ax.set_xticks(xs, order)
ax.tick_params(axis='x', length=0)
ax.set_ylabel('Frequency')
ax.set_title('Amino acid composition of the positive sequences in each set (mean per protein)')
ax.legend(loc='upper right')
save(fig, 'aa_composition_by_set')

# ---------------------------------------------------------------- 3. cleavage site (input of WebLogo)
for name, subset in [('train', pos[pos['fold'] != -1]), ('test', pos[pos['fold'] == -1])]:
    with open(LOGO_DIR / f'cleavage_region_{name}.txt', 'w') as f:
        for seq, c in zip(subset['seq'], subset['cleavage_pos']):
            print(seq[c - 13:c + 2], file=f)       # positions -13 to +2 around the cleavage site
report('3. Cleavage regions written for WebLogo',
       f'training set: {(pos["fold"] != -1).sum()} sequences, test set: {(pos["fold"] == -1).sum()} sequences')

# ---------------------------------------------------------------- 4. protein length
report('4. Protein length by class', data.groupby('label')['length'].agg(['count', 'mean', 'median', 'min', 'max']).round(1))

fig, ax = plt.subplots(figsize=(7, 3.8))
bins = np.logspace(np.log10(data['length'].min()), np.log10(data['length'].max()), 40)
for label in ['non-SP', 'SP']:
    values = data.loc[data['label'] == label, 'length']
    color = CLASS_COLORS[label]
    ax.hist(values, bins=bins, density=True, histtype='stepfilled', color=color, alpha=0.12)
    median = values.median()
    ax.hist(values, bins=bins, density=True, histtype='step', color=color, linewidth=2,
            label=f'{label} (n = {len(values)}, median {median:.0f})')
    ax.axvline(median, color=color, linewidth=1)
ax.set_xscale('log')
ax.set_xlabel('Protein length (residues, log scale)')
ax.set_ylabel('Density')
ax.set_title('Protein length by class (vertical lines: medians)')
ax.legend(loc='upper right')
save(fig, 'protein_length_by_class')

# ---------------------------------------------------------------- 5. SP length (= cleavage position)
sp_len = pos['cleavage_pos']
report('5. SP length (residues)', f'median {sp_len.median():.0f}, range {sp_len.min()}-{sp_len.max()}, '
       f'interquartile range {sp_len.quantile(0.25):.0f}-{sp_len.quantile(0.75):.0f}')
report('5b. SP length by set', pos.groupby('set')['cleavage_pos'].agg(['count', 'median', 'mean']).reindex(SETS).round(1))
report('5c. SP length by kingdom', pos.groupby('kingdom')['cleavage_pos'].agg(['count', 'median', 'mean']).reindex(KINGDOMS).round(1))
rho = pos['cleavage_pos'].corr(pos['length'], method='spearman')
report('5d. SP length vs protein length', f'Spearman rho = {rho:.3f}')

fig, ax = plt.subplots(figsize=(7, 3.8))
for s in SETS:
    is_test = s == 'Test'
    sns.kdeplot(pos.loc[pos['set'] == s, 'cleavage_pos'], ax=ax, cut=0, bw_adjust=0.8,
                color=TEST_COLOR if is_test else CONTEXT_COLOR, linewidth=2 if is_test else 1.2, zorder=3 if is_test else 2,
                label='Test set' if is_test else ('Training folds (5)' if s == 'Fold 1' else None))
ax.set_xlabel('SP length (residues)')
ax.set_ylabel('Density')
ax.set_title('Signal peptide length in each set')
ax.legend(loc='upper right')
save(fig, 'sp_length_by_set')

fig, ax = plt.subplots(figsize=(7, 3.2))
groups = [pos.loc[pos['kingdom'] == k, 'cleavage_pos'] for k in KINGDOMS]
ax.boxplot(groups, orientation='horizontal', widths=0.5, patch_artist=True,
           tick_labels=[f'{k} (n = {len(g)})' for k, g in zip(KINGDOMS, groups)],
           boxprops=dict(facecolor='#cce3fd', edgecolor=CLASS_COLORS['SP']), whiskerprops=dict(color=CLASS_COLORS['SP']),
           capprops=dict(color=CLASS_COLORS['SP']), medianprops=dict(color=INK, linewidth=2),
           flierprops=dict(marker='o', markersize=3, markerfacecolor=CLASS_COLORS['SP'], markeredgecolor='white'))
ax.invert_yaxis()
ax.grid(axis='x')
ax.grid(axis='y', visible=False)
ax.set_xlabel('SP length (residues)')
ax.set_title('Signal peptide length by kingdom')
save(fig, 'sp_length_by_kingdom')

fig, ax = plt.subplots(figsize=(7, 3.8))
ax.scatter(pos['cleavage_pos'], pos['length'], s=14, color=CLASS_COLORS['SP'], alpha=0.45, edgecolor='none')
ax.set_yscale('log')
ax.grid(axis='x')
ax.set_xlabel('SP length (residues)')
ax.set_ylabel('Protein length (residues, log scale)')
ax.set_title(f'Signal peptide length vs protein length (Spearman rho = {rho:.2f})')
save(fig, 'sp_vs_protein_length')

# ---------------------------------------------------------------- 6. taxonomy
kingdom_counts = data['kingdom'].value_counts().reindex(KINGDOMS)
report('6. Kingdoms in the whole dataset',
       pd.DataFrame({'count': kingdom_counts, '%': (100 * kingdom_counts / len(data)).round(1)}))
by_set_k = (pd.crosstab(data['set'], data['kingdom'], normalize='index') * 100).reindex(index=SETS, columns=KINGDOMS)
by_class_k = (pd.crosstab(data['label'], data['kingdom'], normalize='index') * 100).reindex(index=['SP', 'non-SP'], columns=KINGDOMS)
report('6b. Kingdoms by set (% of the set)', by_set_k.round(1))
report('6c. Kingdoms by class (% of the class)', by_class_k.round(1))


fig, ax = plt.subplots(figsize=(8, 4.2))
rows = pd.concat([by_set_k, by_class_k])
ypos = list(range(len(SETS))) + [len(SETS) + 0.6, len(SETS) + 1.6]     # small gap between sets and classes
left = np.zeros(len(rows))
for k in KINGDOMS:
    values = rows[k].to_numpy()
    ax.barh(ypos, values, left=left, height=0.62, color=KINGDOM_COLORS[k], edgecolor='white', linewidth=1.5, label=k)
    for y, v, l in zip(ypos, values, left):
        if v >= 7:
            ax.text(l + v / 2, y, f'{v:.0f}%', ha='center', va='center', fontsize=8.5, color=KINGDOM_TEXT[k])
    left += values
ax.set_yticks(ypos, list(rows.index))
ax.set_xlim(0, 100)
ax.invert_yaxis()
ax.grid(False)
ax.spines['left'].set_visible(False)
ax.tick_params(axis='y', length=0)
ax.set_xlabel('% of proteins')
ax.set_title('Kingdoms in each set (top) and in each class (bottom)')
ax.legend(loc='upper center', ncol=4, bbox_to_anchor=(0.5, -0.16))
save(fig, 'kingdom_composition')

top = data['organism_name'].value_counts().head(TOP_SPECIES).index
species = data['organism_name'].where(data['organism_name'].isin(top), 'Other species')
species_pct = (pd.crosstab(species, data['label'], normalize='columns') * 100).reindex(list(top) + ['Other species'])[['SP', 'non-SP']]
report(f'6d. Top {TOP_SPECIES} species by class (% of the class)', species_pct.round(1))

fig, ax = plt.subplots(figsize=(7, 3.8))
ys = np.arange(len(top))
h = 0.36
for i, label in enumerate(['SP', 'non-SP']):
    ax.barh(ys + (i - 0.5) * h, species_pct.loc[top, label], h, color=CLASS_COLORS[label], edgecolor='white', linewidth=1, label=label)
ax.set_yticks(ys, [f'$\\it{{{name.replace(" ", "~")}}}$' for name in top])
ax.invert_yaxis()
ax.grid(axis='x')
ax.grid(axis='y', visible=False)
ax.tick_params(axis='y', length=0)
ax.set_xlabel('% of the class')
ax.set_title(f'The {TOP_SPECIES} most represented species')
ax.legend(loc='lower right')
save(fig, 'top_species_by_class')

(HERE / 'summary.txt').write_text('\n'.join(summary))
print(f'figures written to {FIG_DIR}')
