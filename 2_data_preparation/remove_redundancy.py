import argparse
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / 'data'   # data/ folder of the repository

def extract_ids_rep(clustered_fasta):
    '''This function extracts from a file the ids of the sequence and returns a set with them'''
    reps_ids=set()   # set: membership test in remove_redundancy is O(1) instead of scanning a list
    with open(clustered_fasta, 'r') as f:
        for line in f:
            if line.startswith('>'):
                reps_ids.add(line.split()[0][1:])
    return reps_ids

def remove_redundancy(original_tsv, representative, new_tsv):
    '''This function reads entries from original_tsv and if it is a representative it is written in the new tsv'''
    with open(original_tsv,'r') as tsv1:
        with open(new_tsv, 'w') as tsv2:
            for line in tsv1:
                if line.split('\t')[1] in representative:
                    print(line.rstrip(), file=tsv2)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description='Keep only the cluster representatives (MMseqs2 *_rep_seq.fasta) of a set downloaded by data_collection.py.')
    parser.add_argument('--set', choices=['positive', 'negative'], help='process only one set (default: both)')
    args = parser.parse_args()

    for name in ['positive', 'negative']:
        if args.set not in (None, name):
            continue
        rep_ids = extract_ids_rep(DATA / 'clustering' / f'{name}_rep_seq.fasta')
        remove_redundancy(DATA / 'raw' / f'{name}_set.tsv', rep_ids, DATA / 'clustering' / f'{name}_nr.tsv')
        print(f'{name}: {len(rep_ids)} representatives -> data/clustering/{name}_nr.tsv')
