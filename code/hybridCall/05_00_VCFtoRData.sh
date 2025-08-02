#!/bin/bash

###############################################################################
# Section start ###############################################################

import_script=${codeDir}/05_00_VCFtoRData.R
# reconcile_script=${codeDir}/05b_reconcile_callsets_build.R

# VCF_in=${finalVarDir}/${P1}/${line}_${P1}.filter.vcf
# RData_out=${VCF_in/filter.vcf/RData}

Rscript $import_script -i $VCF_in -o $RData_out
