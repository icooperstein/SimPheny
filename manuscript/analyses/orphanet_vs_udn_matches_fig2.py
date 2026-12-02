import pandas as pd
import altair as alt
from scipy.stats import rankdata
import numpy as np

def main():

    ### Load phenotypic similarity matrix and diagnosis data
    sim_table = pd.read_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/ORPHANET_2024/2698_UDN_4120_Orphanet_jaccard_omim_prenatal_v2_4.24.25_similarity_table.csv', index_col=0)
    phenotype_data = pd.read_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/ORPHANET_2024/2698_UDN_4120_Orphanet_forSim_no_prenatal_v2_4.23.25.csv')
    phenotype_data = phenotype_data[~phenotype_data['Genes'].isin(['NONE', 'Undiagnosed'])]

    id_list = list(phenotype_data['ID'])
    udn_ids = list(phenotype_data[phenotype_data['DataSet']=='UDN']['ID'])
    print(len(udn_ids), 'diagnosed ID participants')

    orph_ids = list(phenotype_data[phenotype_data['DataSet']=='Orphanet']['ID'])
    print(len(orph_ids), 'Orphanet disease descriptions with associated genes')

    udn_vs_udn_data =sim_table.loc[udn_ids][udn_ids]
    udn_vs_orph_data = sim_table.loc[udn_ids][orph_ids]


    ### Create dictionary of genetic diagnoses for patients/diseases
    diagnosis_dict ={}
    for patient_disease in set(phenotype_data['ID']):
        diagnosis = phenotype_data[phenotype_data['ID']==patient_disease]['Genes'].item().split('; ')
        diagnosis_dict[patient_disease] = diagnosis

    ### Identify best match between a UDN patient and another UDN patient diagnosed in the same gene
    udn_udn_ranks = range(1,len(udn_vs_udn_data))
    udn_udn_rank_dict = percentile_ranks_inverted_dict(udn_udn_ranks)
    udn_vs_udn_df, have_match_udn = find_matches(udn_ids, udn_vs_udn_data,diagnosis_dict, 'UDN_vs_UDN', udn_udn_rank_dict)

    ### Identify best match between a UDN patient and an Orphanet disease description associated with their diagnostic gene
    udn_orph_ranks = range(1,len(udn_vs_orph_data.columns)+1)
    udn_orph_rank_dict = percentile_ranks_inverted_dict(udn_orph_ranks)
    orph_vs_udn_df, have_match_orph = find_matches(udn_ids, udn_vs_orph_data, diagnosis_dict, 'UDN_vs_Orph',udn_orph_rank_dict)

    df_best_matches = pd.concat([udn_vs_udn_df, orph_vs_udn_df])
    #df_best_matches.to_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/01_simpheny_manuscript/figure_02/best_matches_df_all_udn_df_fig2.tsv', sep='\t', index=None)

    '''Only look at best matches of patients with both a UDN and Orphanet match'''
    subset_ids = list(set(have_match_udn) & set(have_match_orph))
    print(len(subset_ids), 'patients w UDN and Orphanet match')
    subset_udn_vs_udn_df, have_match_udn_sub = find_matches(subset_ids, udn_vs_udn_data,diagnosis_dict, 'UDN_vs_UDN', udn_udn_rank_dict)
    subset_orph_vs_udn_df, have_match_orph_sub = find_matches(subset_ids, udn_vs_orph_data, diagnosis_dict, 'UDN_vs_Orph',udn_orph_rank_dict)
    df_best_matches_subset = pd.concat([subset_udn_vs_udn_df, subset_orph_vs_udn_df])
    #df_best_matches_subset.to_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/01_simpheny_manuscript/figure_02/best_matches_df_175_subset_df_fig2.tsv', sep='\t', index=None)

    
    ''' y-lists for curves'''

    ## ALL UDN ##
    df_udn_udn=y_list_table(udn_ids, udn_vs_udn_df, 'udn_udn')
    df_udn_orph=y_list_table(orph_ids, orph_vs_udn_df, 'udn_orph', False)
    df = pd.concat([df_udn_udn, df_udn_orph])
    # df.to_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/01_simpheny_manuscript/figure_02/y_table_all_udn_df_fig2.tsv', sep='\t', index=None)
    ##SCORE
    df_score_udn_udn = y_list_table_scores(udn_vs_udn_df, 'udn_udn')
    df_score_udn_orph = y_list_table_scores(orph_vs_udn_df, 'udn_orph')
    df_score = pd.concat([df_score_udn_udn, df_score_udn_orph])
    # df_score.to_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/01_simpheny_manuscript/figure_02/y_table_score_all_udn_df_fig2.tsv', sep='\t', index=None)


    ## SUBSET 175 ##
    df_udn_udn_subset=y_list_table(udn_ids, subset_udn_vs_udn_df, 'udn_udn')
    df_udn_orph_subset=y_list_table(orph_ids, subset_orph_vs_udn_df, 'udn_orph', False)
    df = pd.concat([df_udn_udn_subset, df_udn_orph_subset])
    # df.to_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/01_simpheny_manuscript/figure_02/y_table_subset_df_fig2.tsv', sep='\t', index=None)
    ##SCORE
    df_score_udn_udn_subset = y_list_table_scores(subset_udn_vs_udn_df, 'udn_udn')
    df_score_udn_orph_subset = y_list_table_scores(subset_orph_vs_udn_df, 'udn_orph')
    df_score = pd.concat([df_score_udn_udn_subset, df_score_udn_orph_subset])
    # df_score.to_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/01_simpheny_manuscript/figure_02/y_table_score_subset_df_fig2.tsv', sep='\t', index=None)

    ''' ALL Scores (not just best match)'''
    print(len(udn_ids))
    print(len(have_match_orph), 'have a gene match in orphanet')
    print(len(have_match_udn), 'have a gene match in UDN')
    print(len(set(have_match_udn) & set(have_match_orph)), 'have a match in both')
    print(len(set(have_match_udn) - set(have_match_orph)), 'have a match only in udn')
    print(len(set(have_match_orph)-set(have_match_udn)), 'have a match in only in orph')

    udn_match_df = all_scores(udn_ids, udn_vs_udn_data, diagnosis_dict, 'udn_vs_udn')    
    orph_match_df = all_scores(udn_ids, udn_vs_orph_data, diagnosis_dict, 'udn_vs_orph')
    match_df = pd.concat([udn_match_df, orph_match_df])
   # match_df.to_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/01_simpheny_manuscript/figure_03_supp_7_8/all_match_scores_allUDN_8.20.25.tsv', sep='\t', index=None)    

    ## subset 175
    udn_match_df_subset = all_scores(subset_ids, udn_vs_udn_data, diagnosis_dict, 'udn_vs_udn')    
    orph_match_df_subset = all_scores(subset_ids, udn_vs_orph_data, diagnosis_dict, 'udn_vs_orph')
    match_df_subset = pd.concat([udn_match_df_subset, orph_match_df_subset])
    #match_df_subset.to_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/01_simpheny_manuscript/figure_03_supp_7_8/all_match_scores_175subset_8.20.25.tsv', sep='\t', index=None)    
    match_df_subset.to_csv('/scratch/ucgd/lustre-labs/marth/scratch/u6013141/01_simpheny_manuscript/new_new_figure_02_supp_5/all_match_scores_175subset_IDs_8.10.26.tsv', sep='\t', index=None)    

def y_list_table(id_list, df, dataset, drop=True):
    if not drop:
        length = len(id_list)+1
    else:
        length = len(id_list)
    y_list_rank_udn =createy_list(length,list(df['Rank']))
    x=range(1,length)
    output_df = pd.DataFrame(x, columns=['rank'])
    output_df['y'] = np.array(y_list_rank_udn)/len(df) * 100
    output_df['dataset'] = [dataset] * (len(output_df))
    output_df['percentile_rank'] = percentile_rank(list(output_df['rank']))
    output_df['inverted_percentile_rank'] = percentile_ranks_inverted(list(output_df['rank']))
    return output_df

def y_list_table_scores(df, dataset):
    y_list_rank_udn =createy_list_score(list(df['Score']))
    x=np.arange(0,1.0,0.01)
    output_df = pd.DataFrame(x, columns=['Score'])
    output_df['y'] = np.array(y_list_rank_udn)/len(df) * 100
    output_df['dataset'] = [dataset] * (len(output_df))
    return output_df


### y for x=rank
def createy_list(numPatients: int, i_list):
    x= range(1,numPatients)
    y=[]
    for num in x:
        count = 0
        for i in i_list:
            if i <= num:
                count +=1
        y.append(count)
    return y

## y for x=score
def createy_list_score(score_list):
    x= np.arange(0,1, 0.01)
    y=[]
    for num in x:
        count = 0
        for i in score_list:
            if i >= num:
                count +=1
        y.append(count)
    return y


def percentile_rank(data):
    sorted_data = sorted(data)
    return [(sorted_data.index(x) / len(data)) * 100 for x in data]


def percentile_ranks_inverted(ranks):
    # rankdata gives lowest rank = 1
    rank_vals = rankdata(ranks, method='average')
    return [(1-(r - 1) / (len(ranks) - 1)) * 100 for r in rank_vals]

def percentile_ranks_inverted_dict(ranks):
    rank_dict={}
    for r in ranks:
        percentile_rank = (1-(r - 1) / (len(ranks) - 1)) * 100
        rank_dict[r] = percentile_rank
    return rank_dict


### Identify best match between a UDN patient and an Orphanet disease description associated with their diagnostic gene
def find_matches(id_list:list, data, diagnoses_dict, kind, dict:dict):    
    have_match=[]
    results = []
    for patient in id_list:
        row = data.loc[patient]
        if kind == 'UDN_vs_Orph':
            sorted_row = row.sort_values(ascending=False)
        elif kind =='UDN_vs_UDN':
            sorted_row = row.sort_values(ascending=False).drop(patient)
        else:
            print('error')

        background_list = sorted_row.index.tolist()
        sim_values = sorted_row.values
        patient_diagnosis = diagnoses_dict[patient]

        i=0
        while i < len(sorted_row):
            hit = background_list[i]
            hit_genes = diagnoses_dict[hit]
            overlap = list(set(patient_diagnosis) & set(hit_genes))
            if len(overlap) != 0:
                #print(overlap)
                #print(patient, hit, patient_diagnosis, hit_genes, i+1, sim_values[i])
                rank = i+1
                have_match.append(patient)
                results.append([patient, hit, patient_diagnosis, hit_genes, rank, sim_values[i], kind, dict[rank]])
            
                break
            i+=1

    df = pd.DataFrame(results, columns = ['Patient', 'Disease', 'Pt_Dx', 'Orph_Gene', 'Rank', 'Score', 'Comparison', 'Percentile_Rank'])
    return df, have_match
def all_scores(id_list:list, data, diagnosis_dict, kind):
    done = []
    match_data = []
    for patient in id_list:
        row = data.loc[patient]
        if kind == 'udn_vs_udn':
            sorted_row = row.sort_values(ascending=False).drop([patient] + done)
        else:
            sorted_row = row.sort_values(ascending=False)
        background_list = sorted_row.index.tolist()
        sim_values = sorted_row.values
        patient_diagnosis = diagnosis_dict[patient]

        i=0
        while i < len(sorted_row):
            hit = background_list[i]
            hit_genes = diagnosis_dict[hit]
            overlap = list(set(patient_diagnosis) & set(hit_genes))
            if len(overlap) != 0:
                match_data.append([patient,hit,'match',sim_values[i], i+1, str(kind)+'_match'])
            else:
                match_data.append([patient,hit,'nonmatch',sim_values[i], i+1, str(kind)+'_non_match'])
            i+=1

        done.append(patient)
    match_df = pd.DataFrame(match_data, columns = ['Patient', 'Patient2','Class', 'Score', 'Rank', 'Comparison'])
    return match_df



if __name__ == "__main__":
    main()