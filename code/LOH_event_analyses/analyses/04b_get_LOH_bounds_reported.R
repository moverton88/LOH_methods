# 04b_get_LOH_bounds_reported.R ----
#------------------------------------------------------------------------------#
# The 04b_get_LOH_bounds_reported.R script takes the tables of each project,
# converts them to the all_LOHbounds_merge format, and saves it.

#------------------------------------------------------------------------------#
# Inputs required from ini_script ------
## LOH_SNPs_file ----
## win_tract_file ----

# Initialization script
# ini_script <- paste0(proj_dir, "code/01_initialize.R")

source(ini_script)

study_LOH_file <- paste0(data_int_dir, glue("{proj_ID}_LOH_SNPs_{Line}_{ref_type}.RData"))

if(proj_id == "Sui") {
  all_GT_bounds <- ImportSuiLOH(Ref_LOH_file = study_LOH_file)
  
  all_LOH_tracts <- all_GT_bounds %>% filter(GT != "0/1")
  
  all_LOHbounds_merge <- all_GT_bounds %>%
    MarkLOHcomplexes(., gap = 10000) %>%
    MergeComplexLOHs() %>% filter(GT != "0/1")
  
  all_LOHbounds_merge <- all_LOHbounds_merge %>%
    rowwise() %>%
    mutate(isTerm = (est_start_POS == 1 | est_end_POS < 20000 |
                       est_end_POS == chrom_bounds_Ref$length[chrom_bounds_Ref$CHROM == CHROM] |
                       est_start_POS > chrom_bounds_Ref$length[chrom_bounds_Ref$CHROM == CHROM] - 20000))
  
  save(all_GT_bounds, file = paste0(data_dir, "int/", proj_id, "_", Line, "_GTtracts_reported", ".RData"))
  save(all_LOH_tracts, file = paste0(data_dir, "int/", proj_id, "_", Line, "_LOHtracts_reported", ".RData"))
  save(all_LOHbounds_merge, file = paste0(data_dir, "int/", proj_id, "_", Line, "_LOHbounds_reported", ".RData"))
  
} else if(proj_id == "Dutta") {
  all_GT_bounds_D <- ImportDuttaLOH(study_LOH_file)
  
  for(L in levels(all_GT_bounds_D$Line)) {
    # L <- levels(all_GT_bounds_D$Line)[9]
    all_GT_bounds <- all_GT_bounds_D %>% filter(Line == L) %>% mutate(ID = factor(ID))
    all_LOH_tracts <- all_GT_bounds %>% filter(GT != "0/1")
    all_LOHbounds_merge <- all_GT_bounds %>% filter(GT != "0/1")
    
    save(all_GT_bounds, file = paste0(data_dir, "int/", proj_id, "_", Line, "_GTtracts_reported", ".RData"))
    save(all_LOH_tracts, file = paste0(data_dir, "int/", proj_id, "_", Line, "_LOHtracts_reported", ".RData"))
    save(all_LOHbounds_merge, file = paste0(data_dir, "int/", proj_id, "_", Line, "_LOHbounds_reported", ".RData"))
    
  }
  
} else if(proj_id == "Pankajam") {
  all_GT_bounds <- ImportPankajamLOH(study_LOH_file) %>% arrange(ID, est_start)
  all_GT_bounds <- all_GT_bounds %>% mutate(Line = "L", ID = paste0(Line, Rep))
  all_LOH_tracts <- all_GT_bounds %>% filter(GT != "0/1")
  all_LOHbounds_merge <- all_GT_bounds %>% filter(GT != "0/1")
  all_LOHbounds_merge <- all_LOHbounds_merge %>%
    rowwise() %>%
    mutate(isTerm = (est_start_POS == 1 | est_end_POS < 20000 |
                       est_end_POS == chrom_bounds_Ref$length[chrom_bounds_Ref$CHROM == CHROM] |
                       est_start_POS > chrom_bounds_Ref$length[chrom_bounds_Ref$CHROM == CHROM] - 20000))
  
  save(all_GT_bounds, file = paste0(data_dir, "int/", proj_id, "_", Line, "_GTtracts_reported", ".RData"))
  save(all_LOH_tracts, file = paste0(data_dir, "int/", proj_id, "_", Line, "_LOHtracts_reported", ".RData"))
  save(all_LOHbounds_merge, file = paste0(data_dir, "int/", proj_id, "_", Line, "_LOHbounds_reported", ".RData"))
  
} else {
  cat("Project ID `", proj_id, "` not recognized. Try: Pankajam, Sui, or Dutta")
}

