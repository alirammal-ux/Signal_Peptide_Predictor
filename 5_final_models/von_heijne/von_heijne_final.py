import numpy as np
import pandas as pd
from sklearn.metrics import precision_recall_curve,confusion_matrix,matthews_corrcoef, f1_score,precision_score, recall_score,accuracy_score,ConfusionMatrixDisplay
import argparse
from pathlib import Path
import matplotlib.pyplot as plt 


AA_keys="ACDEFGHIKLMNPQRSTVWY"
N_TER=90
HERE = Path(__file__).resolve().parent   # 5_final_models/von_heijne/: results are written here
DATA = HERE.parent.parent / 'data'       # data/ folder of the repository


def count(fasta,data,j=None,final=False):
    set1=list()
    set2=list()


    with open(fasta, 'r') as fasta:
        for line in fasta:
            if line.startswith('>'):
                UniprotID = line.rstrip()[1:]

                #take the fold 
                fold = data.loc[data['ID'] == UniprotID, 'fold'].values[0] # fold of the protein: decides which set it belongs to

                #take the class
                clas=data.loc[data['ID'] == UniprotID, 'class'].values[0]

                #take the context
                cleavage_pos = data.loc[data['ID'] == UniprotID, 'cleavage_pos'].values[0]


                start_pos = cleavage_pos - 13
                end_pos = cleavage_pos + 2

                seq = fasta.readline().strip()


                if final:
                    if fold==-1:
                        set2.append((seq,clas,UniprotID))
                    else:
                        if clas==1: 
                            set1.append(seq[start_pos:end_pos])

                else:

                    # folds used to build the PSWM
                    fold_train=[1,2,3,4,5]
                    fold_train.remove(j)

                    if fold in fold_train and clas==1: 
                        set1.append(seq[start_pos:end_pos])
                    elif fold==j:
                        set2.append((seq,clas))


    return set1,set2

# PSWM with pseudocount 1

def create_pswm(train_set,freq):
    pspm=np.ones([15,20])

    for seq in train_set:
        for i in range(len(seq)):
            pos_aa=AA_keys.find(seq[i])
            # non-standard residues (X, U, ...): find() returns -1, which would count them as Y
            if pos_aa == -1:
                continue
            pspm[i,pos_aa]+=1

    # without skipped residues every row sums to N+20, i.e. this divides by (len(train_set)+20)
    pspm/=pspm.sum(axis=1, keepdims=True)


    return np.log2(pspm/freq)


def score_seq(seq,pswm):

    best_win_score,pos_best=float('-inf'),0
    final_pos=min(len(seq),N_TER)-15
    
    # slide the window over the first N_TER residues
    for i in range(0,final_pos+1):
        score=0
        
        # add up the PSWM weights of the residues in the window
        for row in range(0,len(pswm[:,0])):


            col=AA_keys.find(seq[row+i])

            # non-standard residue (X, U, ...): adds nothing to the score
            if col == -1:
                continue
            
            score+=pswm[row,col]

        # keep the best window score
        if best_win_score < score:
            best_win_score=score
            pos_best=i

    return best_win_score,pos_best


def opt_th(y_val , y_val_scores):
    # y: 0=NO_SP, 1=SP ; scores from PSWM scanning on validation data
    precision, recall, thresholds = precision_recall_curve(y_val , y_val_scores)
    f1 = (2 * precision * recall) / (precision + recall)

    # f1 is NaN when precision+recall=0: nanargmax ignores it (argmax would return the NaN)
    optimal_threshold = thresholds[np.nanargmax(f1)]

    return optimal_threshold



def metrics_test(th,y_test_scores,y_test):
    y_pred = [int(s >= th) for s in y_test_scores]

    cm= confusion_matrix(y_test, y_pred)
    mcc=matthews_corrcoef(y_test,y_pred)
    f1=f1_score(y_test,y_pred)
    precision=precision_score(y_test,y_pred)
    recall=recall_score(y_test,y_pred)
    acc=accuracy_score(y_test,y_pred)

    return (mcc,f1,precision,recall,acc),cm




if __name__=='__main__':
    
    #argparse
    parser = argparse.ArgumentParser(description="Final von Heijne model: PSWM built on the whole training set, evaluated on the test set")
    parser.add_argument('--df_back',type=str,default=str(DATA/'reference'/'background_freq.tsv'),help='background amino acid frequencies')
    parser.add_argument('--fasta',type=str,default=str(DATA/'merged.fasta'))
    parser.add_argument('--data',type=str,default=str(DATA/'Cleaned_merged_dataset.tsv'),help='class, cleavage position and fold of each protein')
    parser.add_argument('--out_dir',type=str,default=str(HERE))
    parser.add_argument('--cm',type=str,default='y',help='y: save the confusion matrix (default y)')
    args=parser.parse_args()
    out_dir=Path(args.out_dir)
    df_background=pd.read_table(args.df_back)
    df_background.sort_values(by='aa',inplace=True)
    fasta=args.fasta
    df=pd.read_table(args.data)

    freq=df_background['freq_back'].to_numpy()

    list_th=[]
    


    df_metrics = pd.DataFrame(columns=['mcc', 'f1', 'precision', 'recall', 'acc','tn', 'fp', 'fn', 'tp', 'threshold'])
    
    ####### THRESHOLD: best-F1 threshold of each fold (PSWM built on the other 4), then their mean #######
    for run in range(1,6):
        
        train_set,val_set=count(fasta,df,run)
        pswm=create_pswm(train_set,freq)

        y_val_scores=[]
        y_val=[]
        
        for (seq,clas) in val_set:
            y_val_scores.append(score_seq(seq,pswm)[0])
            y_val.append(clas)


        th=opt_th(y_val , y_val_scores)

        list_th.append(th)

    ####### TEST: PSWM built on the whole training set #######
    train_set,test_set_with_ID=count(fasta,df,final=True)
    pswm=create_pswm(train_set,freq)
    y_test_scores=[]
    y_test=[]

    #mean of fold_threshold
    best_threshold=np.mean(list_th)
            
    for (seq,clas,_) in test_set_with_ID:
        y_test_scores.append(score_seq(seq,pswm)[0])
        y_test.append(clas)
    

    m,cm=metrics_test(best_threshold,y_test_scores,y_test)
    tn, fp, fn, tp = cm.ravel()
    mcc,f1,precision,recall,acc=m
    df_metrics.loc[len(df_metrics)]=mcc,f1,precision,recall,acc,tn, fp, fn, tp, best_threshold

    df_pred = pd.DataFrame({
        'UniprotID': [item[2] for item in test_set_with_ID],
        'true_class': [item[1] for item in test_set_with_ID],
        'pred_class': [int(score >= best_threshold) for score in y_test_scores],
        'scores':y_test_scores
    })
    df_pred.to_csv(out_dir / 'test_predictions.csv', index=False)

    if args.cm == 'y':
        disp = ConfusionMatrixDisplay(cm, display_labels=["non-SP", "SP"])
        fig, ax = plt.subplots(figsize=(5, 4))
        disp.plot(ax=ax, cmap="Blues", colorbar=False, values_format="d")
        ax.set_title("Confusion matrix – test set")
        fig.savefig(out_dir / "confusion_matrix.png", dpi=300, bbox_inches="tight")
        plt.close(fig)


    #save df 
    df_metrics.to_csv(out_dir/'test_metrics.csv',index=False)
