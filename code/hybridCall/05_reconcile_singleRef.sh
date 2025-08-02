#!/bin/bash

###############################################################################
# Section start ###############################################################

reconcile_script=${codeDir}/05b_reconcile_singleRef.R
# reconcile_script=${codeDir}/05b_reconcile_callsets_build.R

# P1_VCF=${finalVarDir}/${P1}/${line}_${P1}.filter.vcf
# P1_chain=${refDir}/final/${P1}/${P1}x${typeRef}.chain
# repeats_bed=${refDir}/final/${typeRef}/repeats/${typeRef}_repeats.bed
# SNPs_output=${finalVarDir}/Dual/${line}_${P1}x${P2}_SNPs.RData

Rscript $reconcile_script -o $P1_VCF -c $P1_chain -r $repeats_bed -S $SNPs_output

