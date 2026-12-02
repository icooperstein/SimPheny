### Supporting analyses and figure scripts for the manuscript "Phenotype-first patient matching with SimPheny identifies diagnostic candidates beyond curated gene associations"

## Contents
- [Analyses](analyses)
    - [Phenotype Curation](analyses/phenotype_curation.py): Remove HPO terms relating to prenatal/perinatal history
    - [Disease Category Assignment](analyses/disease_category_assignment.py): Assign HPO sets to 1 of 23 top-level HPO categoriesy
    - [Calculate jaccard similarity matrix](analyses/jaccard_similarity_calc.py): Calculate pairwise Jaccard scores for cohort. Custom scoring method defined in [jaccard_custom_scoring_def.py](analyses/jaccard_custom_scoring_def.py). Submit as slurm script via [submit_similarity_calc.sh](analyses/submit_similarity_calc.sh)
        - Inputs:
            - Method: "custom_jaccardIC" (scoring method)
            - File name: path to file a patient ID column and phenotype list column
            - Data info: output naming convention 
            - Kind: "omim" (information content source)
            - Term row: header of column with phenotype list
            - ID row: header of column with patient identifier
    - [Identify SimPheny Matches (benchmarking)](analyses/identify_matches_benchmarking.py): Identify SimPheny Matches between diagnosed patients
    - [Identify SimPheny Matches (candidate discovery)](analyses/identify_matches_candidates.py): Identify SimPheny Matches between the candidate lists of undiagosed patients against a background of diagnosed patients
    - [p-value Calculation](analyses/calculate_p_values.py): Calculate gene_p, pheno_p for each SimPheny Match. Run as slurm script via [calculate_p_values_slurm.sh](analyses/calculate_p_values_slurm.sh)
    - [Calculate SimPheny Scores and EBM parameters (benchmarking)](analyses/calculate_simpheny_scores_benchmarking.py): Calculate combined p-values using Brown's Empirical Method (EBM), SimPheny Scores, and rho/scale/dof for use udx candidate matches
    - [Calculate SimPheny Scores for Candidate Matches](analyses/calculate_simpheny_scores_discovery.py): Calculate SimPheny Scores for UDx Candidate Matches using rho/scale/dof defined in benchmarking

- [Running Exomiser](exomiser)

- #### Figures
    - [Figure 1](figures/Figure_01.ipynb): Patient-to-patient phenotype matching framework for candidate gene prioritization.
    - [Figure 2](figures/Figure_02.ipynb): PhenoSimJaccard measures phenotypic similarity in disease models and patients.
    - [Figure 3](figures/Figure_03.ipynb): Establishing confidence thresholds for SimPheny Matches in the benchmarking cohort.
    - [Figure 4](figures/Figure_04.ipynb): SimPheny outperforms state-of-the-art candidate gene prioritization methods.
    - [Figure 5](figures/Figure_05.ipynb): SimPheny prioritizes candidate genes for diagnostic review in the UDN discovery cohort.
    - [Figure 6](figures/Figure_06.ipynb): Expanding the diagnosed reference cohort increases recovery of diagnostic genes and high-confidence SimPheny candidates.

- #### Supplementary Figures
    - [Supplementary Figure 1](figures/Supplementary_Figure_01.ipynb): Derivation of UDN reference, discovery, and benchmarking cohorts used in SimPheny analyses.
    - [Supplementary Figure 2](figures/Supplementary_Figure_02.ipynb): Summary of phenotype annotations in 2,214 UDN probands with jointly called variant data.
    - Supplementary Figure 3:The Human Phenotype Ontology (HPO) is organized as a directed acyclic graph. (flow chart created in Adobe Illustrator)
    - [Supplementary Figure 4](figures/Supplementary_Figure_04.ipynb): Summary of phenotype annotations in 4,120 Orphanet disease descriptions.
    - [Supplementary Figure 5](figures/Supplementary_Figure_05.ipynb): PhenoSimJaccard separates rare diseases by primary system involvement.
    - [Supplementary Figure 6](figures/Supplementary_Figure_06.ipynb): Diagnostic gene instances excluded from SimPheny benchmarking cohort.
    - [Supplementary Figure 7](figures/Supplementary_Figure_07.ipynb): Distribution of Exomiser-prioritized gene list lengths across diagnosed and undiagnosed probands.
    - [Supplementary Figure 8](figures/Supplementary_Figure_08.ipynb): SimPheny matches and candidate genes identified against the UDN diagnosed reference dataset.
    - [Supplementary Figure 9](figures/Supplementary_Figure_09.ipynb): Benchmarking PhenoSimJaccard against Phrank.
    - [Supplementary Figure 10](figures/Supplementary_Figure_10.ipynb): Expanding reference datasets increases SimPheny matches and candidate genes.
    - [Supplementary Figure 11](figures/Supplementary_Figure_11.ipynb): Benchmarking SimPheny Scores using expanded reference datasets.
    - [Supplementary Figure 12](figures/Supplementary_Figure_12.ipynb): Expanding the diagnosed reference set increases medium- and low-confidence SimPheny matches.
    - [Supplementary Figure 13](figures/Supplementary_Figure_13.ipynb): Benchmarking phenotype-only patient matching using PhenoSimJaccard score thresholds.
