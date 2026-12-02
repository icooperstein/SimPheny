import pandas as pd
import numpy as np
import ast
import re
import scipy.stats as stats
import numpy as np
from scipy.stats import chi2, norm
from statsmodels.stats.multitest import multipletests

max_diagnostic_genes = 412
def main():
    ''' Load benchmarking "hits table" and create table from p-value calculation results '''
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


    '''Summarize how many patients have any hits; how many have TRUE hits '''

    dx_with_hits = list(set(hits_table['Patient']))
    print(len(dx_with_hits), 'Diagnosed patients with hits')

    true_hits = hits_table[hits_table['Class']=='True_Pos']
    true_hits_genes = true_hits[['Patient', 'Gene_Hit']].drop_duplicates()
    print(len(set(true_hits['Patient'])), 'patients with true hits')
    print(len(true_hits_genes['Patient']), 'genes with true hits')
    print(len(true_hits_genes['Patient'])/max_diagnostic_genes, 'percent of diagnostic genes hit')
    num_hits=[]
    num_hits_genes=[]
    for patient in set(true_hits['Patient']):
        num_hits.append(len(true_hits[true_hits['Patient']==patient]))
        for gene in list(true_hits_genes[true_hits_genes['Patient']==patient]['Gene_Hit']):
            num_hits_genes.append(len(true_hits[(true_hits['Patient']==patient) & (true_hits['Gene_Hit']==gene)]))
    from statistics import mean, median
    print('Mean true hits:', mean(num_hits))
    print('Mean true gene hits', mean(num_hits_genes))
    print('Median true hits:', median(num_hits))
    print('Median true gene hits', median(num_hits_genes))

    ''' Calculate combined p-values using Brown's Empirical Method (EBM) and rho/scale/dof for use in udx matches'''
    pheno_pvals = list(hits_table['pheno_p'])
    print(min(pheno_pvals))
    print(max(pheno_pvals))
    gene_pvals = list(hits_table['gene_p'])
    print(min(gene_pvals))
    print(max(gene_pvals))

    ### can't have any p-values of 1 
    pheno_pvals=replace_all(pheno_pvals, 1, 0.9999999999)

    combined_pvals, rho, scale, dof = empirical_browns_method(pheno_pvals, gene_pvals)
    print('correlation/rho:', rho)
    print('scale:', scale)
    print('dof', dof)

    hits_table['EBM'] = combined_pvals
    hits_table['SimPheny_Score'] =-np.log10(hits_table['EBM'])


    '''Adjust EBM combined p-values using Benjamini-Hochberg correction for FDR'''
    adjusted_pvalues = multipletests(np.array(combined_pvals), alpha=0.05, method='fdr_bh')[1]
    hits_table['EBM_adj'] = adjusted_pvalues
    hits_table['log(EBM_adj)'] = -np.log10(adjusted_pvalues)#
    significant = np.sum(np.array(adjusted_pvalues) < 0.01)
    print(f'Number of significant p-values (EBM_adj): {significant}')


    hits_table['rho'] = [rho] * len(hits_table)
    hits_table['scale'] = [scale] * len(hits_table)
    hits_table['dof'] = [dof] * len(hits_table)

    hits_table.groupby('Class')[['Score', 'gene_p', 'pheno_p', 'EBM', 'SimPheny_Score']].describe()

    hits_table.to_csv('EBM_SimPhenyScores.tsv', sep='\t', index=None)



def empirical_browns_method(pheno_pvals, gene_pvals):
    """
    Computes combined p-values using Empirical Brown's Method for matched pheno and gene p-values.
    Assumes pheno_pvals and gene_pvals are equal-length lists or arrays of empirical p-values.
    Returns a list of combined p-values.
    """
    
    # Convert to z-scores (normal inverse)
    z1 = norm.isf(pheno_pvals)
    z2 = norm.isf(gene_pvals)
    print("std(z1):", np.std(z1))
    print("std(z2):", np.std(z2))

    # Estimate correlation between z-scores across all data
    rho = np.corrcoef(z1, z2)[0, 1]
    
    # Number of p-values to combine
    k = 2

    # Precompute adjustment terms
    expected = 2 * k
    variance = 4 * k + 2 * (k * (k - 1)) * rho
    scale = variance / (2 * expected)
    dof = (2 * expected**2) / variance

    # Combine each pair of p-values using Brown's method
    combined_pvals = []
    for p1, p2 in zip(pheno_pvals, gene_pvals):
        stat = -2 * (np.log(p1) + np.log(p2))
        adjusted_stat = stat / scale
        combined_p = 1 - chi2.cdf(adjusted_stat, dof)
        combined_pvals.append(combined_p)

    return combined_pvals, rho, scale, dof

def replace_all(list_of_values, x, y):
        for i in range(len(list_of_values)):
            if list_of_values[i] == x:
                list_of_values[i] = y
        return list_of_values


if __name__ == "__main__":
    main()