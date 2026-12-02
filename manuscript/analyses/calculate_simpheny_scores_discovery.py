import pandas as pd
import numpy as np
import ast
import re
import scipy.stats as stats
import numpy as np
from scipy.stats import chi2, norm
from statsmodels.stats.multitest import multipletests

def main():
    hits_table = pd.read_csv('match_table.tsv', sep='\t')
    columns = list(hits_table.columns) + ['pheno_p', 'gene_p', 'iterations']
    clean_rows = []
    with open('p_value_output.tsv', 'r') as file:
        for line in file:
            clean_rows.append(re.sub(r"[\[\]']", '', line.strip()).split(', '))
    hits_table = pd.DataFrame(clean_rows, columns=columns)
    parse_str = lambda x: float(x)
    hits_table["Score"] = hits_table["Score"].map(parse_str)
    hits_table["gene_p"] = hits_table["gene_p"].map(parse_str)
    hits_table["pheno_p"] = hits_table["pheno_p"].map(parse_str)
    hits_table["Exomiser_Rank"] = hits_table["Exomiser_Rank"].map(parse_str)
    hits_table["Hit_Num"] = hits_table["Hit_Num"].map(parse_str)
    hits_table['log(pheno_p)'] = -np.log10(hits_table['pheno_p'])
    hits_table['log(gene_p)'] = -np.log10(hits_table['gene_p'])
    len(hits_table)

    '''Summarize how many patients have any hits'''
    udx_with_hits = list(set(hits_table['Patient']))
    print(len(udx_with_hits), 'Undiagnosed patients with hits')

    ''' Calculate combined p-values using Brown's Empirical Method (EBM) and rho/scale/dof for use in udx matches'''
    ## set EBM parameters from benchmarking cohort
    rho= 0.1406540894656076
    scale= 1.0703270447328037
    dof =3.737175491999793
##ClinVar
    # rho=0.06694913859450671
    # scale= 1.0334745692972533
    # dof= 3.8704387305049393

## phenopackets
    # rho=0.16390782006306615
    # scale=1.0819539100315332
    # dof=3.6970151527835613
## DECIPHER

    # rho=0.12171835819912691
    # scale= 1.0608591790995634
    # dof =3.7705287174826747

    print('correlation/rho:', rho)
    print('scale:', scale)
    print('dof', dof)
    
    pheno_pvals = list(hits_table['pheno_p'])
    print(min(pheno_pvals))
    print(max(pheno_pvals))
    gene_pvals = list(hits_table['gene_p'])
    print(min(gene_pvals))
    print(max(gene_pvals))

    ### can't have any p-values of 1 
    pheno_pvals=replace_all(pheno_pvals, 1, 0.9999999999)

    combined_pvals = empirical_browns_method(pheno_pvals, gene_pvals, rho, scale, dof)
    

    hits_table['EBM'] = combined_pvals
    hits_table['SimPheny_Score'] =-np.log10(hits_table['EBM'])


    '''Adjust EBM combined p-values using Benjamini-Hochberg correction for FDR'''
    adjusted_pvalues = multipletests(np.array(combined_pvals), alpha=0.05, method='fdr_bh')[1]
    hits_table['EBM_adj'] = adjusted_pvalues
    hits_table['log(EBM_adj)'] = -np.log10(adjusted_pvalues)#
    significant = np.sum(np.array(adjusted_pvalues) < 0.01)
    print(f'Number of significant p-values (EBM_adj): {significant}')

    #hits_table[hits_table['SimPheny_Score'] > 4.5].sort_values(by='SimPheny_Score', ascending=False)

    hits_table['rho'] = [rho] * len(hits_table)
    hits_table['scale'] = [scale] * len(hits_table)
    hits_table['dof'] = [dof] * len(hits_table)
    hits_table.to_csv('EBM_SimPhenyScores.tsv', sep='\t', index=None)



def empirical_browns_method(pheno_pvals, gene_pvals, rho, scale,dof):
    """
    Computes combined p-values using Empirical Brown's Method for matched pheno and gene p-values.
    Assumes pheno_pvals and gene_pvals are equal-length lists or arrays of empirical p-values.
    Returns a list of combined p-values.
    """
    

    # Combine each pair of p-values using Brown's method
    combined_pvals = []
    for p1, p2 in zip(pheno_pvals, gene_pvals):
        stat = -2 * (np.log(p1) + np.log(p2))
        adjusted_stat = stat / scale
        combined_p = 1 - chi2.cdf(adjusted_stat, dof)
        combined_pvals.append(combined_p)

    return combined_pvals

def replace_all(list_of_values, x, y):
        for i in range(len(list_of_values)):
            if list_of_values[i] == x:
                list_of_values[i] = y
        return list_of_values