# 04c_remove_RTG_clones.R ----
#------------------------------------------------------------------------------#
# The 04c_remove_RTG_clones.R script removes clones that are nearly homozygous
# across their genomes, which is thought to be due to aborted meiosis (also
# known as return-to-growth or RTG).

# This script loops along all hybrids, filters out RTGs clones in the LOH bounds
# object, and saves the object with the same file name. 

# You must declare whether the LOH bounds objects are from the reported datasets
# or revised pipeline
#------------------------------------------------------------------------------#
# Inputs required from ini_script ------
## LOHbounds_Rep_file or LOHbounds_Rev_file ----
## Optional: LOH_SNPs_file ----

reported_dataset <- T
ID_levels_from_SNPs_df <- T # If any clones have 0 events, need to keep as factors for LOH event counts
RTG_thresh <- 0.75

# Studies -----
study <- c("Overton", "Pankajam", "Sui",  paste0("Dutta_H0", 1:9))

# Loop through experiments -----
for(i in seq_along(study)) {
  # i <- 4
  proj_id <- study_id[i]
  proj_dir <- paste0(base_dir, proj_name, "/")
  ini_script <- paste0(proj_dir, "code/01_initialize.R")
  ## Initialize -----
  source(ini_script)
  L <- Line
  ## Filter RTGs from Reported LOH events -----
  if(reported_dataset) {
    ### Load LOH bounds -----
    load(LOHbounds_Rep_file)
    all_LOHbounds_merge_Rep <- all_LOHbounds_merge
    
    ### Get all IDs -----
    # From either the LOH_SNPs object, the set of unique IDs in 
    # the LOH bounds object, or from the ID factors in the LOH bounds object
    if(ID_levels_from_SNPs_df) {
      load(LOH_SNPs_file)
      if(proj_id == "Sui") {
        IDs_Rep <- LOH_SNPs %>% distinct(ID) %>% filter(!grepl("000", ID)) %>% 
          arrange(ID) %>% pull(ID) %>% as.character()
      } else {
        IDs_Rep <- LOH_SNPs %>% distinct(ID) %>% filter(!grepl("00", ID)) %>% 
          arrange(ID) %>% pull(ID) %>% as.character()
      }
      rm(LOH_SNPs)
    } else {
      if(is.character(all_LOHbounds_merge_Rep$ID)) {
        all_LOHbounds_merge_Rep$ID <- factor(all_LOHbounds_merge_Rep$ID)
      } else {
        IDs_Rep <- levels(all_LOHbounds_merge_Rev$ID)
      }
    }
    
    ### Detect RTG clones -----
    RTG_clones_Rep <- all_LOHbounds_merge_Rep %>% 
      filter(ID %in% IDs_Rep) %>%
      group_by(ID) %>% 
      summarise(f_Conv = sum(est_length)/g_length) %>% 
      filter(f_Conv > 0.75) %>%
      pull(ID) %>% as.character()
    
    ### Filter out RTG clones -----
    # If RTG clones are present, filter out IDs, refactor IDs, 
    # and re-save object.
    # Otherwise, do nothing.
    if(length(RTG_clones_Rep > 0)) {
      #### Re-factor IDs -----
      all_LOHbounds_merge <- all_LOHbounds_merge_Rep %>% 
        filter(!ID %in% RTG_clones_Rep) %>%
        mutate(ID = factor(ID, IDs_Rep[!IDs_Rep %in% RTG_clones_Rep]))
      
      #### Save LOH bounds object -----
      save(all_LOHbounds_merge, file = LOHbounds_Rep_file)
    } else {
      print("No RTG clones detected, LOHbounds file has not been modified")
    }
  } else {
    ## Filter RTGs from Reported LOH events -----
    ### Load LOH bounds -----
    load(LOHbounds_Rev_file)
    all_LOHbounds_merge_Rev <- all_LOHbounds_merge
    
    ### Get all IDs -----
    # From either the LOH_SNPs object, the set of unique IDs in 
    # the LOH bounds object, or from the ID factors in the LOH bounds object
    if(ID_levels_from_SNPs_df) {
      load(LOH_SNPs_file)
      if(proj_id == "Sui") {
        IDs_Rev <- LOH_SNPs %>% distinct(ID) %>% filter(!grepl("000", ID)) %>% 
          arrange(ID) %>% pull(ID) %>% as.character()
      } else {
        IDs_Rev <- LOH_SNPs %>% distinct(ID) %>% filter(!grepl("00", ID)) %>% 
          arrange(ID) %>% pull(ID) %>% as.character()
      }
      rm(LOH_SNPs)
    } else {
      IDs_Rev <- levels(all_LOHbounds_merge_Rev$ID)
    }
    
    ### Detect RTG clones -----
    RTG_clones_Rev <- all_LOHbounds_merge_Rev %>% 
      group_by(ID) %>% 
      summarise(f_Conv = sum(est_length)/g_length) %>% 
      filter(f_Conv > RTG_thresh) %>%
      pull(ID) %>% as.character()
    
    ### Filter out RTG clones -----
    # If RTG clones are present, filter out IDs, refactor IDs, 
    # and re-save object.
    # Otherwise, do nothing.
    if(length(RTG_clones_Rev > 0)) {
      #### Re-factor IDs -----
      all_LOHbounds_merge <- all_LOHbounds_merge_Rev %>% 
        filter(!ID %in% RTG_clones_Rev) %>%
        mutate(ID = factor(ID, IDs_Rev[!IDs_Rev %in% RTG_clones_Rev]))
      #### Save LOH bounds object -----
      save(all_LOHbounds_merge, file = LOHbounds_Rev_file)
    } else {
      print("No RTG clones detected, LOHbounds file has not been modified")
    }
    
  }
}
