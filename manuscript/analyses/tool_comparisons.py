import pandas as pd
import altair as alt
import numpy as np
import os
from statistics import mean, median


### determine benchmarking proband ids and wes/wgs
sequencing_info = pd.read_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/UDN_2025/01_VUS_matches/579_dx_genes_sequencing_table_1.17.25.tsv', sep='\t')
success = sequencing_info[sequencing_info['Result']!='not_prioritized']
len(set(success['ID']))
benchmarking_probands = list(set(success['ID']))
benchmarking_gene_data = sequencing_info[sequencing_info['ID'].isin(benchmarking_probands)]
benchmarking_gene_data['ID_Gene'] = np.array(benchmarking_gene_data['ID']) + '_' + np.array(benchmarking_gene_data['Gene'])
benchmarking_gene_data = benchmarking_gene_data[['ID', 'Diagnosis', 'Sequencing', 'Gene', 'WES_Family_Type', 'WGS_Family_Type', 'WES_Rank', 'WGS_Rank', 'ID_Gene','Not_Prioritized_Cat']]
print(len(set(benchmarking_gene_data['ID'])), 'patients')
print(len(set(benchmarking_gene_data['ID_Gene'])), 'gene-patient pairs')
print(len(set(benchmarking_gene_data[benchmarking_gene_data['Not_Prioritized_Cat'] == '.']['ID_Gene'])), 'gene_patient pairs prioritized')
benchmarking_gene_data.groupby('Sequencing').count()
len(set(benchmarking_gene_data[benchmarking_gene_data['Sequencing']!='wes_only']['ID']))
wes_probands = list(set(benchmarking_gene_data[benchmarking_gene_data['Sequencing']=='wes_only']['ID']))
wgs_probands = list(set(benchmarking_gene_data[benchmarking_gene_data['Sequencing']!='wes_only']['ID']))
print(len(wes_probands), 'probands with wes')
print(len(wgs_probands), 'probands with wes')

### load match data
simpheny_benchmarking_udn = pd.read_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/01_simpheny_manuscript/manuscript_scripts/10000_iterations_404_UDN_x767Dx_hits_table_filtered_prioritized_jaccard_omim_no_prenatal_v2_EBM_SimPhenyScores_6.15.25.tsv', sep='\t')
simpheny_benchmarking_clin = pd.read_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/01_simpheny_manuscript/manuscript_scripts/ClinVar/10000_iterations_404_UDN_x11808_ClinVar_hits_table_filtered_prioritized_jaccard_omim_no_prenatal_v2_EBM_SimPhenyScores_6.16.25.tsv', sep='\t')
simpheny_benchmarking = pd.concat([simpheny_benchmarking_udn, ])
print(simpheny_benchmarking.columns)
simpheny_benchmarking = simpheny_benchmarking[['Patient', 'Patient2', 'Class', 'Rank', 'Score', 'Gene_Hit','Correct_Diagnosis',  'Exomiser_Rank','Family_Type', 'Num_Prioritized_Genes', 'Num_HPO_Terms','Hit_Num', 'SimPheny_Score',]]



### calculate a gene score for ranking

def simpheny_gene_score(all_hits_df_input):
    all_results_output = pd.DataFrame()
    patient_list = list(set(all_hits_df_input['Patient']))
    for patient in patient_list:
        patient_hits = all_hits_df_input[all_hits_df_input['Patient']==patient]
        gene_list = list(set(patient_hits['Gene_Hit']))
        num_genes = len(gene_list)
        patient_hits['Num_Gene_Hits'] = [num_genes] * len(patient_hits)
        for gene in gene_list:
           # print(gene, len(patient_hits[patient_hits['Gene_Hit']==gene]))
            gene_hits = patient_hits[patient_hits['Gene_Hit']==gene].sort_values(by='SimPheny_Score', ascending = False)
            num_hits_in_gene = len(gene_hits)
            gene_hits['Num_Hits_in_Gene'] = [num_hits_in_gene] * len(gene_hits)

            best_score = gene_hits.head(1)['SimPheny_Score'].item()
            print(best_score)
            best_score_index = gene_hits.head(1).index.item()
            gene_hits_minus_best = gene_hits.drop(best_score_index)
            # num_hits_over_2 = len(gene_hits_minus_best[gene_hits_minus_best['SimPheny_Score']>2])

            ###Calculate SimPheny Gene Score
            # 1. Average SimPheny Score
            simpheny_gene_score = sum(gene_hits['SimPheny_Score'])/num_hits_in_gene 
            gene_hits['SimPheny_Gene_Score_Avg'] = [simpheny_gene_score] * len(gene_hits)

            # 2. Average SimPheny Score if hits >2
            hits_over_2 = gene_hits[gene_hits['SimPheny_Score'] > 2]
            try:
                average2 = sum(hits_over_2['SimPheny_Score'])/len(hits_over_2)
            except ZeroDivisionError:
                average2 = best_score
            gene_hits['SimPheny_Gene_Score_Avg_over2'] = [average2] * len(gene_hits)

            # 3. Best score + 1 point for ever other hit in gene (minus best score)
            score = best_score+(num_hits_in_gene-1)
            gene_hits['SimPheny_Gene_Score_extra_point'] = [score] * len(gene_hits)

            # 4. Best score + 1 point for any other hit > 2:
            score2 = best_score + len(gene_hits_minus_best[gene_hits_minus_best['SimPheny_Score']>2])
            gene_hits['SimPheny_Gene_Score_extra_point_over2']=[score2] * len(gene_hits)

            print(f"{gene}: Hits in gene:{num_hits_in_gene} Best_Score:{best_score} Avg:{simpheny_gene_score} Avg>2:{average2} +1 for extra:{score} +1 for extra>2: {score2}" )

            running_results = pd.concat([all_results_output, gene_hits])
            all_results_output = running_results.copy()
    return all_results_output

simpheny_benchmarking = simpheny_gene_score(simpheny_benchmarking)

def add_candidate_gene_rankings(all_hits_df_input, score_type):
    print(score_type)
    all_results_output = pd.DataFrame()
    for patient in list(set(simpheny_benchmarking['Patient'])):
        patient_hits = simpheny_benchmarking[simpheny_benchmarking['Patient']==patient].sort_values(by='SimPheny_' + str(score_type),ascending=False).reset_index(drop=True)
        genes = list(patient_hits['Gene_Hit'])
       # print(genes)
        ranked_gene_nums = list(pd.factorize(np.array(genes))[0] + 1)
        #print(ranked_gene_nums)
        patient_hits['Candidate_Num_' + str(score_type)] = ranked_gene_nums
        running_results = pd.concat([all_results_output, patient_hits])
        all_results_output = running_results.copy()
    return all_results_output

for score_type in ['Score', 'Gene_Score_Avg', 'Gene_Score_Avg_over2','Gene_Score_extra_point','Gene_Score_extra_point_over2']:
    simpheny_benchmarking=add_candidate_gene_rankings(simpheny_benchmarking, score_type)

print('done')

simpheny_benchmarking['ID_Gene'] = simpheny_benchmarking['Patient'] + '_' + simpheny_benchmarking['Gene_Hit']
simpheny_results = simpheny_benchmarking[simpheny_benchmarking['ID_Gene'].isin(benchmarking_gene_data['ID_Gene'])]
len(set(simpheny_results['ID_Gene']))
simpheny_results



### add SimPheny ranking results
data =[]
for score_type in ['Score', 'Gene_Score_Avg', 'Gene_Score_Avg_over2','Gene_Score_extra_point','Gene_Score_extra_point_over2']:
    for gene_pair in set(simpheny_results['ID_Gene']):
        results = simpheny_results[simpheny_results['ID_Gene']==gene_pair]
        if len(results) >1:
            simpheny_rank = list(simpheny_results[simpheny_results['ID_Gene']==gene_pair].sort_values(by='Candidate_Num_' + str(score_type))['Candidate_Num_' + str(score_type)])[0]
        else:
            simpheny_rank = results['Candidate_Num_'+str(score_type)].item()
        print(gene_pair, simpheny_rank)
        data.append([gene_pair, int(simpheny_rank), 'SimPheny_' + str(score_type)])

pd.DataFrame(data)

## phrank
phrank_ranks = pd.read_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/phrank/udn/404_benchmarking_phrank_ranks_7.30.25.tsv', sep='\t')
phrank_ranks['ID_Gene'] = phrank_ranks['Patient'] + '_' + phrank_ranks['gene']
for gene_pair in set(simpheny_results['ID_Gene']):
    results = phrank_ranks[phrank_ranks['ID_Gene']==gene_pair]
    if len(results) == 0:
        phrank_rank =0
    elif len(results) >1:
        phrank_rank = list(results.sort_values(by='phrank_rank')['phrank_rank'])[0]
    else:
        phrank_rank = results['phrank_rank'].item()
    print(gene_pair, phrank_rank)
    data.append([gene_pair, int(phrank_rank), 'phrank'])
print(len(data))


## AI -MARRVEL
wes_results = pd.read_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/AI_MARRVEL_2025/AIM_wes_results_singleton_no0_8.19.25.tsv', sep='\t')
wgs_results = pd.read_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/AI_MARRVEL_2025/AIM_wgs_results_singleton_8.19.25.tsv', sep='\t')
AIM_results = pd.concat([wes_results, wgs_results])
AIM_results['ID_Gene'] = AIM_results['ID'] + '_' + AIM_results['Gene']
AIM_results = AIM_results.fillna('0')
for gene_pair in set(simpheny_results['ID_Gene']):
    try:
        marrvel_rank = AIM_results[AIM_results['ID_Gene']==gene_pair]['AIM_Rank'].item()
    except:
        marrvel_rank=0
    print(gene_pair, marrvel_rank)
    data.append([gene_pair, int(marrvel_rank), 'AI-MARRVEL'])

df = pd.DataFrame(data, columns=['ID', 'Rank', 'Tool'])
len(set(df['ID'])) ##156 SP


tools = ['SimPheny_Score','SimPheny_Gene_Score_Avg', 'SimPheny_Gene_Score_Avg_over2', 'SimPheny_Gene_Score_extra_point', 'SimPheny_Gene_Score_extra_point_over2',
'AI-MARRVEL',  'phrank']
new_data = []
for tool in tools:
    result_1 = len(df[(df['Rank'] == 1) & (df['Tool']==tool)])
    new_data.append([result_1, 1, tool])
    
    result_3 = len(df[(df['Rank'] <= 3) &(df['Rank'] > 1)& (df['Tool']==tool)])
    new_data.append([result_3, 3, tool])
    
    result_5 = len(df[(df['Rank'] <= 5) &(df['Rank'] > 3)& (df['Tool']==tool)])
    new_data.append([result_5, 5, tool])
    
    result_10 = len(df[(df['Rank'] <= 10) &(df['Rank'] > 5)& (df['Tool']==tool)])
    new_data.append([result_10, 10, tool])
    
    result_20 = len(df[(df['Rank'] <= 20) &(df['Rank'] > 10)& (df['Tool']==tool)])
    new_data.append([result_20, 20, tool])

    result_100 = len(df[(df['Rank'] <= 100) &(df['Rank'] > 20)& (df['Tool']==tool)])
    new_data.append([result_100, 100, tool])
    
    result_over_20 = len(df[(df['Rank'] >100) & (df['Tool']==tool)])
    new_data.append([result_over_20, '>100', tool])
    
    result_not_ranked = len(df[(df['Rank'] == 0) &(df['Tool']==tool)])
    new_data.append([result_not_ranked, 'not_ranked', tool])
df2 = pd.DataFrame(new_data, columns=['Num', 'Rank', 'Tool'])

df2


for gene_pair in df['ID']:
    results = df[df['ID']==gene_pair]
    ranks = list(results['Rank'])
    simpheny_score_rank = results[results['Tool']=='SimPheny_Score']['Rank'].item()
    simpheny_score_avg_rank = results[results['Tool']=='SimPheny_Gene_Score_Avg']['Rank'].item()
    simpheny_score_avg_2_rank = results[results['Tool']=='SimPheny_Gene_Score_Avg_over2']['Rank'].item()
    simpheny_score_xtra_rank = results[results['Tool']=='SimPheny_Gene_Score_extra_point']['Rank'].item()
    simpheny_score_xtra_2rank = results[results['Tool']=='SimPheny_Gene_Score_extra_point_over2']['Rank'].item()
    if simpheny_score_rank != simpheny_score_avg_rank:
        print(results)



results
    