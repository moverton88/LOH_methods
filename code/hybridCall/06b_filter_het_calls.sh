#!/bin/bash

###############################################################################
# Section start ###############################################################

filter_hets_script=${codeDir}/06b_filter_het_calls.R

# SNPs_input <- "./experiments/Overton_etal/variants/final/S288C/H01_S288C_singlRef_SNPs.RData"
# model_input <- "./experiments/Overton_etal/variants/final/Dual/all_BYxRM_hetTrain.RData"
# model_type <- "v"
# FE_rate <- 0.05
# SNPs_output <- "./experiments/Overton_etal/variants/final/S288C/H01_S288C_singlRef_SNPs.RData"

Rscript $filter_hets_script -s $SNPs_input -m $model_input -t $model_type -r $FE_rate -S $SNPs_output

