import pandas as pd
import altair as alt
import numpy as np
def main():
    # load diagnoses and similarity table
    diagnoses = pd.read_csv('2698_diagnoses_UDN.csv')
    ## file containing a patient identifier and diagnosis for each patient (if undiagnosed, dx ='Undiagnosed')
    sim_table = pd.read_csv('2698_UDN_similarity_table.csv', index_col=0)
    ## 2698 x 2698 matrix with pairwise jaccard similarity scores
    dx_patient_list = list(diagnoses[diagnoses['Genes']!='Undiagnosed']['ID'])
    print(len(dx_patient_list), 'diagnosed patients to use in background dataset')

    # load sequencing data/info
    sequencing_info = pd.read_csv('sequencing_table.tsv', sep='\t')
    ##benchmarking probands include only those whose true diagnostic gene is in their prioritized list
    success = sequencing_info[sequencing_info['Result']!='not_prioritized']
    len(set(success['ID']))
    benchmarking_probands = list(set(success['ID']))
    benchmarking_gene_data = sequencing_info[sequencing_info['ID'].isin(benchmarking_probands)]
    benchmarking_gene_data['ID_Gene'] = np.array(benchmarking_gene_data['ID']) + '_' + np.array(benchmarking_gene_data['Gene'])
    print(len(set(benchmarking_gene_data['ID'])), 'patients')
    print(len(set(benchmarking_gene_data['ID_Gene'])), 'gene-patient pairs')
    print(len(set(benchmarking_gene_data[benchmarking_gene_data['Not_Prioritized_Cat'] == '.']['ID_Gene'])), 'gene_patient pairs prioritized')

    # load exomiser results
    # summary
    exomiser_results = pd.read_csv('2004_probands_prioritized_results.tsv', sep='\t')
    exomiser_results=exomiser_results[exomiser_results['ID'].isin(benchmarking_probands)]
    len(exomiser_results['ID'])
    # all results (so can get rank, scores, etc)
    all_wgs_exomiser_results = pd.read_csv('WGS_exomiser_results_.tsv', sep='\t')
    all_wgs_exomiser_results = all_wgs_exomiser_results[all_wgs_exomiser_results['Patient_ID'].isin(benchmarking_probands)]
    all_wes_exomiser_results = pd.read_csv('WES_exomiser_results_', sep='\t')
    all_wes_exomiser_results = all_wes_exomiser_results[all_wes_exomiser_results['Patient_ID'].isin(benchmarking_probands)]
    # create dictionary of proband IDs with list of prioritized genes

    prioritized_dict = create_prioritized_genes_dict(exomiser_results, 'Filtered_Prioritized')
    prioritized_dict_all = create_prioritized_genes_dict(exomiser_results, 'All_Prioritized')
    len(prioritized_dict)

    # create dictionary of all diagnoses
    diagnosis_dict = create_diagnosis_dict(dx_patient_list, diagnoses)
    len(diagnosis_dict)

    # create dictinary of number of terms for each proband
    term_dict = create_term_dict(prioritized_dict, diagnoses)
    len(term_dict)

    # subset similarity table to diagnosed data only'''
    data = sim_table.loc[dx_patient_list][dx_patient_list]

    ''' find matches '''
    all_hits = []
    hit_stats=[]
    for patient in benchmarking_probands:
        wes=False
        gene_hits = []
        num_hits = 0
        num_true_hits = 0
        num_false_hits = 0
        patient1_diagnosis = diagnosis_dict[patient]
        patient_match_list, scores = patient_df(patient, data)
        prioritized_gene_list = prioritized_dict[patient]
        num_prioritized_genes = len(prioritized_gene_list)
        num_prioritized_genes_all = len(prioritized_dict_all[patient])
        sequencing = sequencing_info[sequencing_info['ID']==patient]
        if list(sequencing['Sequencing'])[0] == 'wes_only':
            wes=True
        if wes:
            family_type = list(sequencing['WES_Family_Type'])[0]
            exomiser_results = all_wes_exomiser_results.copy()
        else:
            family_type = list(sequencing['WGS_Family_Type'])[0]
            exomiser_results = all_wgs_exomiser_results.copy()
            
        exomiser_results=exomiser_results[exomiser_results['Patient_ID']==patient]
        num_hpo_terms = term_dict[patient]
        i =0
        genes=[]
        hits_score_rank = []
        for patient2 in patient_match_list:
            patient2_diagnosis = diagnosis_dict[patient2]
            score = scores[i]
            hits, true_hits, false_hits,matches = check_match(patient1_diagnosis, prioritized_gene_list, patient2_diagnosis)
            if hits:
                num_true_hits += len(true_hits)
                num_false_hits += len(false_hits)
                num_hits += (len(true_hits) + len(false_hits))
                
                for gene in true_hits:
                    genes.append(gene)
                    exomiser_gene, exomiser_p, exomiser_rank = get_exomiser_info(exomiser_results, gene, patient)
                    hits_score_rank.append([patient, patient2, 'True_Pos', i+1, score, gene, str(patient1_diagnosis).replace(',',';'), exomiser_gene, exomiser_p, exomiser_rank, family_type, num_prioritized_genes, num_hpo_terms,num_prioritized_genes_all])
                for gene in false_hits:
                    genes.append(gene)
                    exomiser_gene, exomiser_p, exomiser_rank = get_exomiser_info(exomiser_results, gene, patient)
                    hits_score_rank.append([patient, patient2, 'False_Pos', i+1, score, gene, str(patient1_diagnosis).replace(',',';'), exomiser_gene, exomiser_p, exomiser_rank, family_type, num_prioritized_genes, num_hpo_terms,num_prioritized_genes_all])

            i+=1
        all_hits += hits_score_rank
        patient_hit_list = [patient, num_hits, genes, num_true_hits, num_false_hits, patient1_diagnosis]
        hit_stats.append(patient_hit_list)
        print(patient_hit_list)
        

    ## hit summary table
    hit_stats_df = pd.DataFrame(hit_stats, columns=['Patient', 'Hits', 'Genes', 'True_Hits', 'False_Hits', 'Diagnosis'])
    hit_stats_df

    ## all hits table
    all_hits_df=  pd.DataFrame(all_hits, columns=['Patient', 'Patient2','Class','Rank', 'Score', 'Gene_Hit','Correct_Diagnosis', 'Exomiser_Gene', 'Exomiser_p', 'Exomiser_Rank', 'Family_Type', 'Num_Prioritized_Genes', 'Num_HPO_Terms', 'Num_Prioritized_Genes_All'])
    all_hits_df

    ## add hit numbers for each proband
    all_results = add_hit_num(all_hits_df)
    all_hits_df.groupby('Class').describe()


    '''Save match table outputs'''
    all_results.to_csv('hits_table.tsv', sep='\t', index=None)
    hit_stats_df.to_csv('hits_stats.tsv', sep='\t', index=None)
    


def add_hit_num(all_hits_df_input):
    all_results_output = pd.DataFrame()
    for patient in set(all_hits_df_input['Patient']):
        patient_hits = all_hits_df_input[all_hits_df_input['Patient']==patient].sort_values(by='Score',ascending=False).reset_index(drop=True)
        patient_hits['Hit_Num'] = [x+1 for x in list(patient_hits.index)]
        running_results = pd.concat([all_results_output, patient_hits])
        all_results_output = running_results.copy()
    return all_results_output


def create_prioritized_genes_dict(exomiser_results_input, prioritized_type):
    prioritized_dict_output = {}
    for proband in list(exomiser_results_input['ID']):
        try:
            gene_list = exomiser_results_input[exomiser_results_input['ID']==proband][prioritized_type].item().split('; ')
        except:
            print(proband, 'no genes in prioritized list')
            gene_list = []
        prioritized_dict_output[proband] = gene_list
    
    return prioritized_dict_output


def create_diagnosis_dict(dx_patient_list_input, diagnoses_input):
    diagnosis_dict_output = {}
    all_genes=[]
    for patient in dx_patient_list_input:
        gen_diagnosis = diagnoses_input[diagnoses_input['ID']==patient]['Genes'].item()
        if ',' in gen_diagnosis:
            print(gen_diagnosis)
        diagnosis_dict_output[patient] = gen_diagnosis.split('; ')
        all_genes+= gen_diagnosis.split('; ')
    return diagnosis_dict_output


def create_term_dict(prioritized_dict_input, diagnoses_inut):
    term_dict = {}
    for patient in list(prioritized_dict_input.keys()):
        num_terms = len(diagnoses_inut[diagnoses_inut['ID']==patient]['Terms_no_prenatal_v2'].item().split('; '))
        term_dict[patient] = num_terms
    return term_dict


def patient_df(patient, sim_table):
    simScoreSubset = sim_table[patient]
    simScoreSubset_sorted = simScoreSubset.sort_values(ascending = False)
    simScoreSubset_sorted = simScoreSubset_sorted.drop(patient)
    patient_match_list = simScoreSubset_sorted.index
    scores = simScoreSubset_sorted.values
    return patient_match_list, scores


def check_match(patient1_diagnosis, prioritized_genes, patient2_diagnosis):
    true_hits = []
    false_hits = []
    matches = set(prioritized_genes) & set(patient2_diagnosis)
    if len(matches) >0:
        hits=True
        for hit_gene in matches:
            if hit_gene in patient1_diagnosis:
                true_hits.append(hit_gene) 
            else:
                false_hits.append(hit_gene)
    else:
        hits=False
    return hits, true_hits, false_hits,matches

def get_exomiser_info(exomiser_results, hit_gene, patient):
    exomiserInfo = exomiser_results.loc[(exomiser_results['Patient_ID']==patient) & (exomiser_results['GENE_SYMBOL']==hit_gene)]
    exomiser_gene = list(exomiserInfo['GENE_SYMBOL'])[0]
    exomiser_p =list(exomiserInfo['P-VALUE'])[0]
    exomiser_rank=list(exomiserInfo['#RANK'])[0]
    return exomiser_gene, exomiser_p, exomiser_rank

if __name__ == "__main__":
    main()


