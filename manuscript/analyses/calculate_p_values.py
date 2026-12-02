import pandas as pd
pd.options.mode.chained_assignment = None
from pyhpo import Ontology, HPOSet
import random
from typing import List
import time
import sys

def main():
    for line in sys.stdin:
    # Process each line from the Bash output
        row = line.strip().split('\t')
    _=Ontology()
    registerScore()
    iterations = 10000
    ###load Exomiser results for gene p###
    exomiser_results = pd.read_csv('WES_WGS_all_exomiser_results.tsv', sep='\t')
    ## if want only filtered
    #exomiser_results = exomiser_results[(exomiser_results['EXOMISER_GENE_PHENO_SCORE']>0.5) | ((exomiser_results['EXOMISER_GENE_VARIANT_SCORE']>0.5) )]
    #print(len(set(exomiser_results['Patient_ID'])), 'UDN probands')
    all_genes = list(exomiser_results['GENE_SYMBOL'])
    # print(len(all_genes), 'genes prioritized by Exomiser in cohort')

    ##Load background diagnosed dataset for phenotype p##
    background_data = pd.read_csv('phenotype_table.csv')
    background_data = background_data[(background_data['ID'].isin(list(exomiser_results['Patient_ID']))) | (background_data['Genes']!='Undiagnosed')]
    all_terms = []
    background_dict = {}
    for patient in list(background_data['ID']):
        term_list = background_data[background_data['ID']==patient]['Terms_no_prenatal_v2'].item().split('; ')
        all_terms += term_list
        background_dict[patient] = term_list

    patient_of_interest = row[0]
    hit_patient = row[1]
    num_hpo_terms =int(row[12])
    hit_gene = row[5]
    real_score = float(row[4])
    #num_prioritized_genes = int(row[13]) ## ALL prioritized genes
    num_prioritized_genes = int(row[11]) ## length of gene list with pheno/variant > 0.5

    patient_terms = background_dict[patient_of_interest]
    
    if num_hpo_terms > 10:
        num_hpo_terms=10

    pheno_p, gene_p = calculate_p(background_dict, hit_patient, hit_gene, real_score, all_terms, num_hpo_terms, all_genes, num_prioritized_genes, iterations, patient_terms)
    row.append(pheno_p)
    row.append(gene_p)
    row.append(iterations)
    print(row)



def extract_row(hits_table, i):
    row = hits_table.loc[i]
    return row


def calculate_p(background_dict, hit_patient,hit_gene, real_score,all_terms, num_hpo_terms, all_genes, num_prioritized_genes, iterations, patient_terms):
    i=0
    all_rand = []
    randomized_scores = []
    patient2_ontology_object = HPOSet.from_queries(background_dict[hit_patient])
    ## remove all HPO terms in all terms that query patient actually already has
    #all_terms_minus_patient = [term for term in all_terms if term not in patient_terms]

    while i < iterations:
        random_terms = []
        random_terms = random.sample(all_terms, num_hpo_terms)
       # print(len(set(random_terms)), num_hpo_terms)
        while len(set(random_terms)) != num_hpo_terms:
            sample_num = num_hpo_terms - len(set(random_terms))
            random_terms += random.sample(all_terms, sample_num)
            #print(sample_num, 'terms added')
            #print('now',len(set(random_terms)), num_hpo_terms)

        
        random_ontology_object = HPOSet.from_queries(random_terms)
        score = random_ontology_object.similarity(patient2_ontology_object, method='custom_jaccardIC', kind='omim', combine='funSimAvg')
        randomized_scores.append(score)


    ####gene p-value
        random_gene_sample = random.sample(all_genes, num_prioritized_genes)
        all_rand += list(set(random_gene_sample))
        i+=1
    #print(time.time()-start_time, 'seconds to complete', iterations, 'iterations')

    x = [s for s in randomized_scores if s>= real_score]
    pheno_p = (len(x) + 1) / (len(randomized_scores)+1)

    gene_p = (all_rand.count(hit_gene) + 1)/(iterations+1)
    return pheno_p, gene_p




def registerScore():
    from pyhpo.similarity.base import SimScore, SimilarityBase

    class CustomJaccardIC(SimilarityBase):
        # For demo purposes, we will just check for equality

        #dependencies = ['resnik', 'lin']

        def __call__(
            self,
            term1: 'pyhpo.HPOTerm',
            term2: 'pyhpo.HPOTerm',
            kind: str,
            dependencies: List[float]
        ) -> float:

            if term1 == term2:
                return 1.0

            common = sum([
                x.information_content[kind] for x in
                term1.common_ancestors(term2)
            ])
            union = sum([
                x.information_content[kind] for x in
                (term1.all_parents | term2.all_parents)
            ])
            if term1 in term2.all_parents and term2 in term1.all_parents:
                union +=0
            elif term1 in term2.all_parents:
                union += term2.information_content[kind]
            elif term2 in term1.all_parents:
                union+= term1.information_content[kind]
            else:
                union += (term1.information_content[kind] + term2.information_content[kind])
            try:
                return common/union
            except ZeroDivisionError:
                return 0.0
    SimScore.register('custom_jaccardIC', CustomJaccardIC)


if __name__ == "__main__":
    main()