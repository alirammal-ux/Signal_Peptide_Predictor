import numpy as np
from aaindex_parse import parse_aaindex_file
from collections import Counter
from pathlib import Path
import argparse


HERE = Path(__file__).resolve().parent   # 4_method_validation/svm/
DATA = HERE.parent.parent / 'data'       # data/ folder of the repository
AA_keys="ACDEFGHIKLMNPQRSTVWY"
N_TER_COMPOSITION=22 # composition window = median SP length in the training set (22 in every CV split)
N_TER=40 #range of first residues that we consider for extracting features

def profile_stat(profile):
    """It computes the max value and the corresponding normalized position."""
    return max(profile),np.argmax(profile)/N_TER


def count_aa(seq):
    dict_aa= Counter({aa: 0 for aa in AA_keys})

    for aa in seq:
        if aa in AA_keys:
            dict_aa[aa]+=1

    # fixed column order (A,C,D,...) and frequencies instead of raw counts
    return [dict_aa[aa]/len(seq) for aa in AA_keys] #FIXME: in this way it normalize considering also the unknown residues because we use the sequence lenght instead of the #residues we effectivelly consider



def profile(sequence, scale, w):
    """Computes the sliding window profile for the sequence."""
    # one value per residue; ends and unknown residues handled with the shrinking window
    L = len(sequence)
    d = w // 2
    profile = []
    for i in range(L):
        window = []
        for j in range(i - d, i + d + 1):
            if 0 <= j < L and sequence[j] in scale:     # inside the sequence AND a known residue
                window.append(scale[sequence[j]])
        profile.append(left_to_right_sum(window) / len(window) if window else np.nan) #append the mean
    return np.array(profile)


def left_to_right_sum(values):
    """Plain left-to-right sum. Since Python 3.12 the built-in sum() rounds floats differently, which can move
    the position of a maximum when two windows have (almost) the same value: this keeps the features identical
    on every Python version."""
    total = 0
    for v in values:
        total += v
    return total




def extract_f(seq,dict_f):
    '''takes the sequence and the dictionary of scales, returns a list of features'''
    #______kd_________
    kd=profile(seq[:N_TER],dict_f['kd'],5)
    kd_max,kd_max_p=profile_stat(kd)
    kd_th=2 #decision from literature
    kd_len = 0

    if kd_max>=kd_th:

        i=int(kd_max_p*N_TER)

        kd_len=0
        while i<len(kd) and kd[i]>=kd_th:
            kd_len+=1
            i+=1

        i=int(kd_max_p*N_TER-1)
        while i>=0 and kd[i]>=kd_th:
            kd_len+=1
            i-=1

    kd_dekay=kd_max-kd[-1]

    #______charge_________
    charge_pos=profile(seq[:N_TER],dict_f['p'],3)
    max_charge_pos,max_charge_pos_p=profile_stat(charge_pos)

    charge_neg=profile(seq[:N_TER],dict_f['n'],3)
    max_charge_neg,max_charge_neg_p=profile_stat(charge_neg)

    #_____nfh_&_nfb____________
    nfh=profile(seq[:N_TER],dict_f['nfh'],9)
    max_nfh,max_nfh_p=profile_stat(nfh)

    nfb=profile(seq[:N_TER],dict_f['nfb'],9)
    max_nfb,max_nfb_p=profile_stat(nfb)

    #____res_vol_____
    res_vol_mean=np.mean(profile(seq[:N_TER],dict_f['v'],5))

    #____signal_seq_h_potential____
    signal=profile(seq[:N_TER],dict_f['s'],9)
    signal_max,signal_max_p=profile_stat(signal)

    #___flexibility___
    flexibility_mean=np.mean(profile(seq[:N_TER],dict_f['f'],9))

    #___mut____
    mut_mean=np.mean(profile(seq[:N_TER],dict_f['rm'],9))

    #___N-ter_comp_____
    n_ter_comp=count_aa(seq[:N_TER_COMPOSITION])

    return [kd_max,kd_max_p,kd_len,kd_dekay,max_charge_pos,max_charge_pos_p,max_charge_neg,max_charge_neg_p,max_nfh,max_nfh_p,max_nfb,max_nfb_p,res_vol_mean,signal_max,signal_max_p,flexibility_mean,mut_mean]+n_ter_comp



if __name__=='__main__':

    parser = argparse.ArgumentParser(description="Extract the 37 SVM features of every protein")
    parser.add_argument('--scale_selected_file',type=str,default=str(DATA/'reference'/'AAindex_scales.txt'),help='AAindex scales used (ID, short name, description)')
    parser.add_argument('--fasta',type=str,default=str(DATA/'merged.fasta'))
    parser.add_argument('--aaindex_file',type=str,default=str(DATA/'reference'/'aaindex1'),help='AAindex1 database (from https://www.genome.jp/aaindex/)')
    parser.add_argument('--out',type=str,default=str(DATA/'svm_features.csv'),help='output csv, one row of features per protein')
    args=parser.parse_args()

    #extracts the scales from the aaindex file and saves them in a dictionary
    with open(args.scale_selected_file,'r') as f:
        dict_f={}
        for line in f:
            line=line.strip().split()
            dict_f[line[1]]=parse_aaindex_file(args.aaindex_file,line[0])



    #For each sequence in the fasta file, extract all the features and save them in a cvs file
    with open(args.out,'w') as feature_file:
        print('id,max_kd,p_max_kd,kd_len,kd_dakay,max_charge_pos,max_charge_pos_p,max_charge_neg,max_charge_neg_p,nfh_max,nfh_p,nfb_max,nfb_p,res_vol_mean,signal_max,signal_max_p,flexibility_mean,mut_mean,A,C,D,E,F,G,H,I,K,L,M,N,P,Q,R,S,T,V,W,Y',file=feature_file)
    
        with open(args.fasta,'r') as fasta:
            for line in fasta:
                line=line.strip()
                if line.startswith('>'):
                    id=line[1:]
                    seq=fasta.readline().strip()
                    f=[id]+extract_f(seq,dict_f)
                    print(*f,sep=',',file=feature_file)
