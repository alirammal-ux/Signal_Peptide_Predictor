from sklearn.model_selection import train_test_split,StratifiedKFold
import pandas as pd
import numpy as np
import argparse
from pathlib import Path

random_seed=42

DATA = Path(__file__).resolve().parent.parent / 'data'   # data/ folder of the repository

parser = argparse.ArgumentParser(description='Merge the non-redundant sets, split them into training and test set and assign the 5 cross-validation folds.')
parser.add_argument('--pos', default=DATA/'clustering'/'positive_nr.tsv', help='non-redundant positive set (output of remove_redundancy.py)')
parser.add_argument('--neg', default=DATA/'clustering'/'negative_nr.tsv', help='non-redundant negative set (output of remove_redundancy.py)')
parser.add_argument('--out_dir', type=Path, default=DATA, help='where Cleaned_merged_dataset.tsv and merged.fasta are written (default: data/)')
args = parser.parse_args()


# 1. Assign a label to each column and concatenate the negative and positive dataframes (negatives first, as in merged.fasta)
column_names = ["class", "ID", "organism_name", "kingdom", "length", "cleavage_pos", "early_trans"]


positive = pd.read_csv(args.pos, sep="\t", header = None, names = column_names)
negative = pd.read_csv(args.neg, sep="\t", header = None, names = column_names)

df = pd.concat([negative, positive], ignore_index=True)

y = df['class']
X = df.drop(['class'], axis=1)

# 2. Splitting into train (=0.8) and test (=0.2)

X_train, X_test, y_train, y_test = train_test_split(
    X,
    y,
    test_size=0.20,
    stratify=y,
    random_state=random_seed
    )

# 3. Splitting training set into 5 folds
skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=random_seed)

# 4. Create new column for fold labels and for each entry assign the corresponding fold label
df['fold'] = -1

for fold_idx, (train_index, val_index) in enumerate(skf.split(X_train, y_train), start=1):

    actual_val_indices = X_train.index[val_index]

    df.loc[actual_val_indices, 'fold'] = fold_idx

# 5. Save the dataset table
df.to_csv(args.out_dir/'Cleaned_merged_dataset.tsv', sep="\t",index=False)

# 6. Save the sequences of all the proteins in one FASTA file (negative representatives, then positive ones)
with open(args.out_dir/'merged.fasta', 'w') as merged:
    for name in ['negative', 'positive']:
        merged.write((DATA/'clustering'/f'{name}_rep_seq.fasta').read_text())

print(f'{len(df)} proteins -> {args.out_dir}/Cleaned_merged_dataset.tsv and merged.fasta')
