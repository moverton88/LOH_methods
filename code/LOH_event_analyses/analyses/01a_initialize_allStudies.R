#------------------------------------------------------------------------------#
# The 01_initialize.R file loads all of the required packages, directories and
# filenames for detecting and analyzing LOH events from a single experiment
# This template file should be edited to indicate the base directory
# and parameters of the experiment, including project and hybrid identities
# number of generations, ect.

# Each script in the LOH_event_analyses directory will source this file for 
# a given experiment. For the 01_initialize.R script to operate, three variables 
# must be set in a session
#------------------------------------------------------------------------------#
# Inputs required ------
## base_dir -----
# The path to the LOH_methods directory
## proj_id -----
# The name of the experiment. The paper first author (+ Line ID)
## ref_type
# The reference used during genotyping, one of type, P1, P2, dual, or dualFilt

#------------------------------------------------------------------------------#
# Load required packages -----
# Packages are ordered such that required functions mask duplicates from other 
# packages
require(boot)
require(patchwork)
require(htmlTable)
require(kableExtra)
require(magick)
require(reshape2)
require(IRanges)
require(seqinr)
require(plyr)
require(pammtools)
require(slider)
require(cowplot)
require(RColorBrewer)
require(ggrepel)
require(coin)
require(ggpubr)
require(DescTools)
require(lsr)
require(rcompanion)
require(permute)
require(gridExtra)
require(data.table)
require(bedr, verbose = T)
require(kSamples)
require(uniftest)
require(effsize)
require(foreach)
require(twosamples)
require(doParallel)
require(scales)
require(gt)
require(tidyverse)

#------------------------------------------------------------------------------#
# Yeast genome parameters -----
centrom_POS <- c(151515, 238255, 114435, 449760,
                 152040, 148560, 496985, 105650,
                 355680, 436375, 440195, 150895,
                 268085, 628810, 326650, 556010)

centrom_POSi <- centrom_POS + chrom_bounds_Ref$start - 1

telo_length <- 7500
repeats_length <- 1534809 # Sum of regions excluded with RepeatMasker

hybrid_n_het <- data.frame(hybrid = c("BYxRM", "S288CxRM",  "W303xYJM789", 
                                      "ABSxBKL", "ABPxBFQ", "BAPxBAN",
                                      "BTIxABA", "ACDxAKQ", "ACKxCMQ",
                                      "ACGxBAK", "CGDxAKE", "BAMxCPG"),
                           n_het = c(40485, 41162, 46642, 
                                     9972, 18789, 20875, 49412, 52223, 55570, 69456, 113241, 116475))

# Set experiment parameters -----
# Set 'ref_type' according to the genotyping pipeline and reference(s) used
if(missing("ref_type")) {
  print("Object 'ref_type' not set, default is 'dualFilt'")
  ref_type <- ref_type <- c("type", "P1", "P2", "dual", "dualFilt")[5]
}

## Project IDs -----
proj_id <-  "allStudies"

y_m <- Today() %>% 
  {str_split(., "-")[[1]][1:2]} %>% paste(., collapse = "_") %>%
  paste0("_", .)

#------------------------------------------------------------------------------#
# Define options and aesthetics -----
options(scipen = 3, max.print = 100)

theme_set(theme_minimal() + 
            theme(plot.background = element_rect(fill = "white", colour = NA)))

lineagePal <- c("#3C3C3C", "#E69F00", "#56B4E9", "#009C71", 
                "#F0E442", "#0057B2", "#D52000", "#CC79A7",
                "#D4B382", "#823DAF", "#0C5A5F", "#8EEC9F")

txPal <- c("#444444", "#BAD600", "#40B0A6")
# allelePal <- c("orange2", "grey20", "blue3")
allelePal <- c("#FFBB37", "grey30", "#00C0EE")
allelePal_gradient <- c("#10B0EE", "#00C0EE", 
                        "grey80", "#FFBB37", "#F3A000")

GT_levels <- c("0/0", "0/1", "1/1")

#------------------------------------------------------------------------------#
# Set directory paths -----

## Base directories -----
base_dir <- "~/SK_Lab/PhD_Projects/LOH_methods/code/code_upload/LOH_methods/"
# base_dir <- "./"
codeDir <- paste0(base_dir, "code/LOH_event_analyses/")
analyses_dir <- paste0(codeDir, "/functions/import_functions.R")
functions_dir <- paste0(codeDir, "/functions/analysis_functions.R")

## Project directories -----
proj_dir <- paste0(base_dir, "experiments/", proj_id, "/")
meta_dir <- paste0(proj_dir,"metadata/")

data_dir <- paste0(proj_dir, "data/")
all_data_dir <- paste0(data_dir, "int/") # Intermediate data directory

## Output directories -----
out_dir <- paste0(proj_dir,"results/")
out_int_dir <- paste0(proj_dir, "results/int/")
figures_dir_allStudies <- paste0(out_dir, "figures/")
figure_objects_dir <- paste0(figures_dir, "ggplot_objects/")

## Functions directories -----
fun_import <- paste0(functions_dir,"import_functions.R")
fun_analysis <- paste0(functions_dir,"analysis_functions.R")

#------------------------------------------------------------------------------#
# File names for loading objects -----

n_gens_allStudies_file <- paste0(all_data_dir, glue("n_gens_allStudies.RData"))
n_clones_allStudies_file <- paste0(all_data_dir, glue("n_clones_allStudies.RData"))
hybrid_levels_file <- paste0(all_data_dir, glue("hybrid_levels.RData"))
proj_hybrids_file <- paste0(all_data_dir, glue("proj_hybrids.RData"))
proj_lines_file <- paste0(all_data_dir, glue("proj_lines.RData"))

LOHbounds_Rep_file <- paste0(all_data_dir, glue("LOHbounds_Rep.RData"))
LOHbounds_Rev_file <- paste0(all_data_dir, glue("LOHbounds_Rev.RData"))

LOHbounds_crct_Rep_file <- paste0(all_data_dir, glue("LOHbounds_crct_Rep.RData"))
LOHbounds_crct_Rev_file <- paste0(all_data_dir, glue("LOHbounds_crct_Rev.RData"))

markers_allStudies_Rep_file <- paste0(all_data_dir, glue("markers_allStudies_Rep.RData"))
markers_allStudies_Rev_file <- paste0(all_data_dir, glue("markers_allStudies_Rev.RData"))

BPrates_byClone_Rep_file <- paste0(all_data_dir, glue("BPrates_byClone_Rep.RData"))
BPrates_byClone_Rev_file <- paste0(all_data_dir, glue("BPrates_byClone_Rev.RData"))
BPrates_byHybrid_Rep_file <- paste0(all_data_dir, glue("BPrates_byHybrid_Rep.RData"))
BPrates_byHybrid_Rev_file <- paste0(all_data_dir, glue("BPrates_byHybrid_Rev.RData"))

LOHrates_byClone_Rep_file <- paste0(all_data_dir, glue("LOHrates_byClone_Rep.RData"))
LOHrates_byClone_Rev_file <- paste0(all_data_dir, glue("LOHrates_byClone_Rev.RData"))
LOHrates_byHybrid_Rep_file <- paste0(all_data_dir, glue("LOHrates_byHybrid_Rep.RData"))
LOHrates_byHybrid_Rev_file <- paste0(all_data_dir, glue("LOHrates_byHybrid_Rev.RData"))

BPrates_IvT_byClone_Rep_file <- paste0(all_data_dir, glue("BPrates_IvT_byClone_Rep.RData"))
BPrates_IvT_byClone_Rev_file <- paste0(all_data_dir, glue("BPrates_IvT_byClone_Rev.RData"))
BPrates_IvT_byHybrid_Rep_file <- paste0(all_data_dir, glue("BPrates_IvT_byHybrid_Rep.RData"))
BPrates_IvT_byHybrid_Rev_file <- paste0(all_data_dir, glue("BPrates_IvT_byHybrid_Rev.RData"))

LOHrates_IvT_byClone_Rep_file <- paste0(all_data_dir, glue("LOHrates_IvT_byClone_Rep.RData"))
LOHrates_IvT_byClone_Rev_file <- paste0(all_data_dir, glue("LOHrates_IvT_byClone_Rev.RData"))
LOHrates_IvT_byHybrid_Rep_file <- paste0(all_data_dir, glue("LOHrates_IvT_byHybrid_Rep.RData"))
LOHrates_IvT_byHybrid_Rev_file <- paste0(all_data_dir, glue("LOHrates_IvT_byHybrid_Rev.RData"))

LOHlengths_crct_hist_Rep_file <- paste0(all_data_dir, glue("LOHlengths_crct_hist_Rep.RData"))
LOHlengths_crct_hist_Rev_file <- paste0(all_data_dir, glue("LOHlengths_crct_hist_Rev.RData"))

LOHlengths_crct_IvT_hist_Rep_file <- paste0(all_data_dir, glue("LOHlengths_crct_IvT_hist_Rep.RData"))
LOHlengths_crct_IvT_hist_Rev_file <- paste0(all_data_dir, glue("LOHlengths_crct_IvT_hist_Rev.RData"))

hybrid_order_file <- paste0(all_data_dir, glue("hybrid_order.RData"))

#------------------------------------------------------------------------------#
# Load import and analyses functions -----
# source(fun_import)
# source(fun_analysis)

#------------------------------------------------------------------------------#
# Chromosome indexing objects ------
g_length <- sum(chrom_bounds_Ref$length)
g_length_eff <- g_length - 32 * telo_length - repeats_length


