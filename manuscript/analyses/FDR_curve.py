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

##random line
ran =[]
for hits_table_benchmarking in [udn_only, udn_decipher, udn_ppstore, udn_clinvar, all_combined]:
    label = hits_table_benchmarking.head(1)['Ref'].item()
    total_hits = len(hits_table_benchmarking)
    neg_hits = len(hits_table_benchmarking[hits_table_benchmarking['Class']=='False_Pos'])
    print(total_hits)
    print(neg_hits)
    max_tp=1
    for num in np.arange(0,max_tp+0.001, 0.001):
        ran.append([neg_hits/total_hits, num, label])
    print(label,neg_hits/total_hits)
ran_source = pd.DataFrame(ran, columns=['x', 'y','Ref'])

ran_source.to_csv('fdr_source_ran.csv', index=None)


comparing = ['SimPheny_Score']
thresholds = np.arange(0, 7.3, 0.1)

all_results = []

for hits_table_benchmarking in [
    udn_only, udn_decipher, udn_ppstore, udn_clinvar, all_combined
]:
    label = hits_table_benchmarking.head(1)['Ref'].item()
    print(f'\nReference: {label}')

    table = hits_table_benchmarking.copy()

    total_TP = (table['Class'] == 'True_Pos').sum()
    total_FP = (table['Class'] == 'False_Pos').sum()

    print(f'Total TP: {total_TP}')
    print(f'Total FP: {total_FP}')

    for n in comparing:
        for threshold in thresholds:

            if 'Score' in n:
                above_threshold = table[table[n] >= threshold]
            else:
                above_threshold = table[table[n] <= threshold]

            true_pos = (above_threshold['Class'] == 'True_Pos').sum()
            false_pos = (above_threshold['Class'] == 'False_Pos').sum()

            # Skip thresholds with no matches
            if true_pos + false_pos == 0:
                continue

            FDR = false_pos / (false_pos + true_pos)
            TPR = true_pos / total_TP if total_TP > 0 else np.nan
            FPR = false_pos / total_FP if total_FP > 0 else np.nan

            all_results.append({
                'Ref': label,
                'Group': n,
                'threshold': threshold,
                'FDR': FDR,
                'TPR': TPR,
                'FPR': FPR,
                'TPs': true_pos,
                'FPs': false_pos,
                'totals': true_pos + false_pos
            })

source = pd.DataFrame(all_results)

source.to_csv('fdr_source.csv', index=None)


fdr_source =source[source['Ref']=='Combined']
fdr_source['TPR'] = fdr_source['TPR'] * 100
fdr_source['FDR'] = fdr_source['FDR'] * 100
fdr_source[(fdr_source['threshold'].isin([0.0,0.5,1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6])) & (fdr_source['Group']=='SimPheny_Score')].sort_values(by='threshold', ascending=False)
