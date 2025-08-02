#!/bin/bash

###############################################################################
# Section start ###############################################################

reconcile_script=${codeDir}/05b_reconcile_callsets.R
# reconcile_script=${codeDir}/05b_reconcile_callsets_build.R

# P1_VCF=${finalVarDir}/${P1}/${line}_${P1}.filter.vcf
# P2_VCF=${finalVarDir}/${P2}/${line}_${P2}.filter.vcf
# P1_chain=${refDir}/final/${P1}/${P1}x${typeRef}.chain
# P2_chain=${refDir}/final/${P2}/${P2}x${typeRef}.chain
# repeats_bed=${refDir}/final/${typeRef}/repeats/${typeRef}_repeats.bed
# SNPs_output=${finalVarDir}/Dual/${line}_${P1}x${P2}_SNPs.RData

Rscript $reconcile_script -o $P1_VCF -t $P2_VCF -c $P1_chain -h $P2_chain -r $repeats_bed -S $SNPs_output

