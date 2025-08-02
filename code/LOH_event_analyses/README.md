# LOH detection from genotype data
This directory contains the code for performing analyses and generating the figures (with three exceptions) for the paper 'Improved Genotype Inference Reveals Cis- and Trans-Driven Variation in the Loss-of-Heterozygosity Rates in Yeast'. 
Zenodo DOI: 10.5281/zenodo.15748320. 

To use this code, you will need a recent version of R (code was written in R 4.4.1 and Rstudio 2024.04.2+764). The scripts require that you:
1. Install all packages listed at the top of the script 01_initialize.R
2. Copy relevant files to the locations given below
3. You update the working directory to pathto/LOH_methods/ 

## Directory structure

```
LOH_methods/
    code/
        hybridCall/                 # Process raw sequencing reads to reconciled and filtered genotype data
        LOH_event_analyses/         # Detect and analyze LOH events from genotype data
    experiments/                    # Each hybrid MA family represents an independent experiment
        Overton/                    # Each experiment consists of the same directory structure
            code/01_initialize.R    # Loads packages and generates R objects of metadata and filenames
            data/ 
                int/                # Intermediate data (all .RData, e.g. ) files are stored here
                    BYxRM_hetFilter.RData       # Output from hybridCall after reconciliation and marking dubious het calls 
                                                ## Data from other experiments: BYxRM should be replaced with parent 1 and 2
                    S288C_singleRef_SNPs.RData  # Output from hybridCall after single reference pipeline with S288C reference
                    RM_singleRef_SNPs.RData  
                    ...                         # The scripts in LOH_event_analyses/code generate several RData files for 
                                                # each experiment    
            results/
                figures/                        # Figures relevant to the present dataset will be saved here
        Sui/
        Pankajam/
        Dutta/                                  # Dutta et al is unique in structure. Contains all study-wide information/data
        Dutta_H01/
        ...
        Dutta_H09/
        allStudies/                  # Analyses across studies require a dedicated directory             
            code/
            data/
                int/                 # LOH events are first detected in each experiment, they are combined into a master set
                    LOHbounds.RData
                    BPrates_byClone_Rev.RData
                    ...
                    LOHrates_IvT_byHybrid_Rev.RData
                    ...
                    hybrid_order.RData
            results/
                figures/              # Across-experiment analyses figures will be saved here

```

## Script files in LOH_event_analyses/
    01_initialize.R  
A copy of this file must be in each experiment directory and modified to match experiment metadata and other information

    01a_initialize_allStudies.R
A copy of this file must be in the allStudies directory and modified to match metadata and other information

    02_prep_LOH_SNPs.R
Identifies heterozygous marker sites and filters genotype calls to these positions (LOH_SNPs) 

    02b_het_filter_Figures_3A_S4_S5.R
Marking dubious heterozygous calls is performed in the hybridCall section. This code replicates that procedure and creates the associated figures.

    03_error_stats_Figure_2A.R
Calculates the Hetero- and Homo-FDR statistics for the four methods: S288C single-reference, RM single-reference, dual-reference, and dual-reference het filtered.

    04_get_LOH_bounds.R
Detects LOH events (all_LOHbounds_merge) from LOH_SNPs table. Must provide the method of the dataset (i.e. ref_type <- one of "type", "P2", "dual" pr "dualFilt"). Removes HCHB markers with filter_HCHBs <- TRUE

    04a_HCHBwindows_Figures_1_3B_S1_S3.R
Detects HCHB regions and markers, creates relevant figures

    04b_get_LOH_bounds_reported.R
Parses the LOH event tables to same format as all_LOHbounds_merge_Rev provided by each study and saves as a .RData file with suffux "_Rep"

    04c_remove_RTG_clones.R
From all_LOHbounds_merge, remove clones with greater than RTG_thresh <- 0.75 fraction of their genomes under LOH

    05_count_and_correct_LOH_rates_allStudies.R
Get LOH event statistics and apply undetected event corrections for each experiment LOH dataset. Merge tables of each type across experiments.

The following scripts generate the figures noted in each:

    06_plot_Figure_5AB.R
    06_plot_Figure_5CD.R
    06_plot_Figure_6.R
    06_plot_Figure_S11.R
    06_plot_Figure_S8_S9_S10_S12.R
    06_plot_Figures_4_S7.R

Note that scripts were inteded to be run in order, as they often have dependencies in the preceeding scripts. 
