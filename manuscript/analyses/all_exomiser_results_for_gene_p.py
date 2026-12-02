import pandas as pd
path='/scratch/ucgd/lustre-labs/marth/scratch/u6013141/UDN_2025/'

all_wgs_exomiser_results = pd.read_csv(path + 'Exomiser_WGS/1694_WGS_all_results_no_prenatal_v2_4.28.25.tsv', sep='\t')
all_wes_exomiser_results = pd.read_csv(path + 'Exomiser_WES/444_WES_all_results_no_prenatal_v2_4.28.25.tsv', sep='\t')
diagnoses = pd.read_csv(path +'1.10.25_update/2698_All_UDN_for_similarity_no_prenatal_phenocats_4.23.25.csv')



sequencing_info = pd.read_csv(path+'/01_VUS_matches/579_dx_genes_sequencing_table_1.17.25.tsv', sep='\t')
success = sequencing_info[sequencing_info['Result']!='not_prioritized']
len(set(success['ID']))
benchmarking_probands = list(set(success['ID']))

 # load sequencing data/info
sequencing_info = pd.read_csv(path+'/2027_all_genes_wgs_vs_wes_1.15.25.tsv', sep='\t')
udx_probands = list(set(sequencing_info[sequencing_info['Diagnosis']=='Undiagnosed']['ID']) & set(diagnoses['ID']))
len(udx_probands)

all_sequencing = sequencing_info[sequencing_info['ID'].isin(udx_probands + benchmarking_probands)]

wgs_probands = list(set(all_sequencing[all_sequencing['Sequencing'].isin(['both','wgs_only'])]['ID']))
print(len(wgs_probands), 'probands with WGS')
wes_probands = list(set(all_sequencing[all_sequencing['Sequencing']=='wes_only']['ID']))
print(len(wes_probands), 'probands with WES')

print(len(wgs_probands) + len(wes_probands), 'total probands')

all_wgs_exomiser_results = all_wgs_exomiser_results[all_wgs_exomiser_results['Patient_ID'].isin(wgs_probands)]
len(set(all_wgs_exomiser_results['Patient_ID']))
all_wes_exomiser_results = all_wes_exomiser_results[all_wes_exomiser_results['Patient_ID'].isin(wes_probands)]


all_exomiser_results = pd.concat([all_wgs_exomiser_results, all_wes_exomiser_results])
len(set(all_exomiser_results['Patient_ID']))
all_exomiser_results = all_exomiser_results[all_exomiser_results['Patient_ID'].isin(udx_probands + benchmarking_probands)]
len(set(all_exomiser_results['Patient_ID']))

all_exomiser_results.to_csv(path+ '02_p_values/282_WES_1569_WGS_ALL_exomiser_results_no_prenatal_v2_5.28.25.tsv', sep='\t', index=None)


all_exomiser_results