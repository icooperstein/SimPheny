import pandas as pd
import numpy as np
from sklearn.metrics import roc_curve, auc

hits_table_benchmarking_udn = pd.read_csv('udn_input.tsv', sep='\t')
hits_table_benchmarking_clin = pd.read_csv('clinvar_input.tsv', sep='\t')
hits_table_benchmarking_pp = pd.read_csv('phenopacketstore_input.tsv', sep='\t')
hits_table_benchmarking_decipher = pd.read_csv('decipher_input.csv', sep='\t')

udn_only = hits_table_benchmarking_udn.copy()
udn_only['Ref'] = ['UDN_Only']*len(udn_only)

udn_decipher =  pd.concat([hits_table_benchmarking_udn, hits_table_benchmarking_decipher])
udn_decipher['Ref'] = ['UDN_DECIPHER']*len(udn_decipher)

udn_ppstore =  pd.concat([hits_table_benchmarking_udn, hits_table_benchmarking_pp])
udn_ppstore['Ref'] = ['UDN_ppstore']*len(udn_ppstore)

udn_clinvar =  pd.concat([hits_table_benchmarking_udn, hits_table_benchmarking_clin])
udn_clinvar['Ref'] = ['UDN_ClinVar']*len(udn_clinvar)

all_combined =  pd.concat([hits_table_benchmarking_udn, hits_table_benchmarking_clin, hits_table_benchmarking_pp,hits_table_benchmarking_decipher])
all_combined['Ref'] = ['Combined']*len(all_combined)

all_combined
data=[]
for hits_table_benchmarking in [udn_only, udn_decipher, udn_ppstore, udn_clinvar, all_combined]:
    label = hits_table_benchmarking.head(1)['Ref'].item()
    print(label)
    # comparing = ['Score', 'SimPheny_Score', 'EBM_adj']##by hit
    comparing=['SimPheny_Score']
    df = hits_table_benchmarking.copy()
    classes = []
    for item in list(df['Class']):
        if item == 'False_Pos':
            new_class = 0
        elif item =='True_Pos':
            new_class = 1
        classes.append(new_class)
    df['Binary_Class'] = classes
    # df
    for p in comparing:
        y=np.array(df['Binary_Class'])
        if 'Score' in p:
            scores = np.array(df[str(p)])
        else:
            scores = np.array(1-df[str(p)])
        fpr, tpr, thresholds = roc_curve(y, scores)
        print(str(p))
        print(auc(fpr,tpr))

        i=0
        while i < len(fpr):
            data.append([fpr[i], tpr[i], thresholds[i], str(p), label])
            i+=1
source=pd.DataFrame(data, columns=['fpr', 'tpr', 'thresholds', 'Group','Reference'])

source.to_csv('roc_source.csv', index=None)