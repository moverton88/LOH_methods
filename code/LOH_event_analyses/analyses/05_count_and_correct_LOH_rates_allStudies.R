# 05_count_and_correct_LOH_rates.R ----
#------------------------------------------------------------------------------#
# The 05_count_and_correct_LOH_rates.R script operates on the Reported and 
# Revised 'all_LOHbounds_merge' objects for each experiment, counts the 
# detected events among clones, calculates the number of undetected events 
# for each length bin, calculates the detected and corrected LOH event rates,
# and merges all experiments together for each output object.
#------------------------------------------------------------------------------#
# Inputs required from ini_script ------
## all_LOHbounds_merge -----
## n_gens -----

#------------------------------------------------------------------------------#
# Input parameters -----
# ref_type <- "dualFilt"
bin_width <- 1/3
bin_max <- 7
min_bin_n <- 0

## LOH length bins for survival bias correction -----
log_bins <- seq(-bin_width/2, bin_max + bin_width/2, bin_width)
log_bins_df <- data.frame(bin = log_bins, upper_bin = c(log_bins[-1], bin_max + 3 * bin_width/2))
log_bins_df$label <- paste0(round(log_bins_df$bin, 3), " - ", round(log_bins_df$upper_bin, 3))

#------------------------------------------------------------------------------#
# Directories and studies -----
# Initialize -----
base_dir <- "./"
allStudies_dir <- paste0(base_dir, "experiments/allStudies/")
ini_script <- paste0(allStudies_dir, "code/01a_initialize_allStudies.R")
source(ini_script)

studies <- c("Overton", "Pankajam", "Sui",  paste0("Dutta_H0", 1:9))

## Input files -----

#------------------------------------------------------------------------------#
## Output files -----
# n_gens_allStudies_file <- paste0(all_data_dir, glue("n_gens_allStudies.RData"))
# n_clones_allStudies_file <- paste0(all_data_dir, glue("n_clones_allStudies.RData"))
# hybrid_levels_file <- paste0(all_data_dir, glue("hybrid_levels.RData"))
# proj_hybrids_file <- paste0(all_data_dir, glue("proj_hybrids.RData"))
# proj_lines_file <- paste0(all_data_dir, glue("proj_lines.RData"))
# 
# LOHbounds_Rep_file <- paste0(all_data_dir, glue("LOHbounds_Rep.RData"))
# LOHbounds_Rev_file <- paste0(all_data_dir, glue("LOHbounds_Rev.RData"))
# 
# LOHbounds_crct_Rep_file <- paste0(all_data_dir, glue("LOHbounds_crct_Rep.RData"))
# LOHbounds_crct_Rev_file <- paste0(all_data_dir, glue("LOHbounds_crct_Rev.RData"))
# 
# markers_allStudies_Rep_file <- paste0(all_data_dir, glue("markers_allStudies_Rep.RData"))
# markers_allStudies_Rev_file <- paste0(all_data_dir, glue("markers_allStudies_Rev.RData"))
# 
# BPrates_byClone_Rep_file <- paste0(all_data_dir, glue("BPrates_byClone_Rep.RData"))
# BPrates_byClone_Rev_file <- paste0(all_data_dir, glue("BPrates_byClone_Rev.RData"))
# BPrates_byHybrid_Rep_file <- paste0(all_data_dir, glue("BPrates_byHybrid_Rep.RData"))
# BPrates_byHybrid_Rev_file <- paste0(all_data_dir, glue("BPrates_byHybrid_Rev.RData"))
# 
# LOHrates_byClone_Rep_file <- paste0(all_data_dir, glue("LOHrates_byClone_Rep.RData"))
# LOHrates_byClone_Rev_file <- paste0(all_data_dir, glue("LOHrates_byClone_Rev.RData"))
# LOHrates_byHybrid_Rep_file <- paste0(all_data_dir, glue("LOHrates_byHybrid_Rep.RData"))
# LOHrates_byHybrid_Rev_file <- paste0(all_data_dir, glue("LOHrates_byHybrid_Rev.RData"))
# 
# BPrates_IvT_byClone_Rep_file <- paste0(all_data_dir, glue("BPrates_IvT_byClone_Rep.RData"))
# BPrates_IvT_byClone_Rev_file <- paste0(all_data_dir, glue("BPrates_IvT_byClone_Rev.RData"))
# BPrates_IvT_byHybrid_Rep_file <- paste0(all_data_dir, glue("BPrates_IvT_byHybrid_Rep.RData"))
# BPrates_IvT_byHybrid_Rev_file <- paste0(all_data_dir, glue("BPrates_IvT_byHybrid_Rev.RData"))
# 
# LOHrates_IvT_byClone_Rep_file <- paste0(all_data_dir, glue("LOHrates_IvT_byClone_Rep.RData"))
# LOHrates_IvT_byClone_Rev_file <- paste0(all_data_dir, glue("LOHrates_IvT_byClone_Rev.RData"))
# LOHrates_IvT_byHybrid_Rep_file <- paste0(all_data_dir, glue("LOHrates_IvT_byHybrid_Rep.RData"))
# LOHrates_IvT_byHybrid_Rev_file <- paste0(all_data_dir, glue("LOHrates_IvT_byHybrid_Rev.RData"))
# 
# LOHlengths_crct_hist_Rep_file <- paste0(all_data_dir, glue("LOHlengths_crct_hist_Rep.RData"))
# LOHlengths_crct_hist_Rev_file <- paste0(all_data_dir, glue("LOHlengths_crct_hist_Rev.RData"))
# 
# LOHlengths_crct_IvT_hist_Rep_file <- paste0(all_data_dir, glue("LOHlengths_crct_IvT_hist_Rep.RData"))
# LOHlengths_crct_IvT_hist_Rev_file <- paste0(all_data_dir, glue("LOHlengths_crct_IvT_hist_Rev.RData"))
# 
# hybrid_order_file <- paste0(all_data_dir, glue("hybrid_order.RData"))

#------------------------------------------------------------------------------#
## Set objects to assemble -----
proj_lines <- c()
hybrid_levels <- c()
proj_hybrids <- c()

n_clones_allStudies <- data.frame(NULL)
n_gens_allStudies <- data.frame(NULL)

LOHbounds_Rep <- data.frame(NULL)
LOHbounds_crct_Rep <- data.frame(NULL)
BPrates_byClone_Rep <- data.frame(NULL)
BPrates_byHybrid_Rep <- data.frame(NULL)
BPrates_IvT_byClone_Rep <- data.frame(NULL)
BPrates_IvT_byHybrid_Rep <- data.frame(NULL)
LOHrates_byClone_Rep <- data.frame(NULL)
LOHrates_byHybrid_Rep <- data.frame(NULL)
LOHrates_IvT_byClone_Rep <- data.frame(NULL)
LOHrates_IvT_byHybrid_Rep <- data.frame(NULL)
LOHlengths_crct_IvT_Rep <- data.frame(NULL)

LOHbounds_Rev <- data.frame(NULL)
LOHbounds_crct_Rev <- data.frame(NULL)
BPrates_byClone_Rev <- data.frame(NULL)
BPrates_byHybrid_Rev <- data.frame(NULL)
BPrates_IvT_byClone_Rev <- data.frame(NULL)
BPrates_IvT_byHybrid_Rev <- data.frame(NULL)
LOHrates_byClone_Rev <- data.frame(NULL)
LOHrates_byHybrid_Rev <- data.frame(NULL)
LOHrates_IvT_byClone_Rev <- data.frame(NULL)
LOHrates_IvT_byHybrid_Rev <- data.frame(NULL)
LOHlengths_crct_IvT_Rev <- data.frame(NULL)

# Loop thru Reported/Revised -----
for(ds in c("Reported", "Revised")) {
  # Loop thru project and hybrid datasets -----
  for(i in seq_along(studies)) {
    # i <- 1
    proj_id <- studies[i]
    proj_dir <- paste0(base_dir, "experiments/" proj_id, "/")
    ini_script <- paste0(proj_dir, "code/01_initialize.R")
    
    source(ini_script)
    
    #------------------------------------------------------------------------------#
    ## Get project and hybrid info -----
    #### names -----
    .hybrid <- paste0(P1, "x", P2)
    
    .proj_hybrid <- paste0(proj_id, "_", .hybrid)
    
    #### number of generations and clones -----
    .n_gens <- n_gens
    
    if(ds == "Revised") {
      
      load(markers_file)
      n_markers <- length(markers)

      # all_LOHbounds_merge <- LOHbounds_Rev %>% 
      #   filter(hybrid == .hybrid, proj_line == proj_id) %>%
      #   mutate(ID = factor(ID, IDs))
      
    } else {
      
      n_markers <- n_markers_Rep
 
      # all_LOHbounds_merge <- LOHbounds_Rep %>% 
      #   filter(hybrid == .hybrid, proj_line == proj_id) %>%
      #   mutate(ID = factor(ID, IDs))
    }
    
    #------------------------------------------------------------------------------#
    ## Load LOH bounds object -----
    load(LOHbounds_file)
    
    cols_rm <- c("value", "LOH_k", "est_conv_length")
    
    all_LOHbounds_merge <- all_LOHbounds_merge %>%
      data.frame() %>%
      select(!any_of(cols_rm)) %>%
      select(ID, CHROM, est_start, est_end, est_start_POS, est_end_POS, 
             est_length, GT, isTerm) %>%
      mutate(hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds) 

    IDs <- levels(all_LOHbounds_merge$ID)
    .n_clones <- length(IDs)

    # Calculate rates -----
    ### Fraction of genome affected by tLOH events -----
    mean_term_Conv <- all_LOHbounds_merge %>%
      filter(isTerm) %>%
      group_by(ID) %>%
      summarize(conv_length = sum(est_length)) %>%
      ungroup() %>%
      mutate(f_Conv = conv_length/g_length_eff) %>%
      summarize(mean_Conv = mean(f_Conv)) %>%
      pull(mean_Conv)
    
    ## perClone iLOH event rate with correction -----
    iLOHcounts_normalized_byClone <- all_LOHbounds_merge %>%
      filter(!isTerm) %>%
      CorrectLengthSurvivalBias(., .log_bins_df = log_bins_df, 
                                .n_markers = n_markers_Rev,
                                .g_length = g_length_eff) %>%
      mutate(n_LOH_crct = n_LOH_crct / (1 - mean_term_Conv),
        event_per_gnm_rate = n_LOH / .n_gens / (1 - mean_term_Conv),
             event_per_gnm_crct = n_LOH_crct / .n_gens / (1 - mean_term_Conv),
             isTerm = F) %>%
      mutate(hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds)
    
    ### perHybrid iLOH event rate with correction -----
    iLOHcounts_normalized_byHybrid <- iLOHcounts_normalized_byClone %>% 
      rename(n_LOH_ID = n_LOH,
             n_LOH_crct_ID = n_LOH_crct) %>%
      ungroup() %>%
      summarize(isTerm = F,
                n_LOH = sum(n_LOH_ID),
                n_LOH_crct = sum(n_LOH_crct_ID),
                event_per_gnm_rate = mean(n_LOH_ID / .n_gens),
                event_per_gnm_se = se(n_LOH_ID / .n_gens),
                event_per_gnm_crct = mean(n_LOH_crct_ID / .n_gens),
                event_per_gnm_crct_se = se(n_LOH_crct_ID / .n_gens)) %>%
      mutate(hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds)
    
    ### perArm tLOH event rate with correction -----
    # Calculate perClone tLOH count using P0 method
    # Lamda_arm = -ln(fraction of clones with 0 count on arm)
    tLOHcounts_normalized_perArm <- all_LOHbounds_merge %>%
      GetLOHcoordinates() %>%
      filter(isTerm) %>% 
      mutate(CHROM_arm = factor(paste0(CHROM, "_", ifelse(dist_cent_mid < 0, "L", "R")))) %>%
      select(ID, CHROM_arm, est_length) %>%
      rbind(., data.frame(ID = "PC", 
                          CHROM_arm = paste0(rep(str_pad(1:16, 2, pad = "0"),
                                                 each = 2), c("_L", "_R")),
                          est_length = 1E4)) %>%
      ungroup() %>%
      mutate(ID = factor(ID, levels = c(IDs, "PC"))) %>%
      count(ID, CHROM_arm, .drop = F) %>%
      group_by(CHROM_arm) %>%
      summarize(CHROM_arm_n = sum(n),
                CHROM_arm_P0 = -log(sum(n == 0)/n()) * (.n_clones + 1),
                CHROM_arm_mean = sum(n)/(.n_clones + 1),
                CHROM_arm_P0_rate = -log(sum(n == 0)/n()))
    
    #### tLOH rate correction factor -----
    tLOH_crctFactor <- tLOHcounts_normalized_perArm %>%
      ungroup() %>%
      summarize(isTerm = T,
                tot_LOH = sum(CHROM_arm_n),
                tot_LOH_crct = sum(CHROM_arm_P0),
                crct_factor = tot_LOH_crct/tot_LOH)
    
    tLOHcounts_normalized_byClone <- all_LOHbounds_merge %>%
      filter(isTerm) %>%
      count(ID, .drop = F) %>%
      mutate(n_LOH = n,
             n_LOH_crct = n * tLOH_crctFactor$crct_factor,
             event_per_gnm_rate = n_LOH / .n_gens,
             event_per_gnm_crct = n_LOH_crct / .n_gens,
             isTerm = T) %>%
      select(-n) %>%
      mutate(hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds)
    
    ### perHybrid tLOH event rate with correction -----
    tLOHcounts_normalized_byHybrid <- tLOHcounts_normalized_byClone %>% 
      rename(n_LOH_ID = n_LOH,
             n_LOH_crct_ID = n_LOH_crct) %>%
      ungroup() %>%
      summarize(isTerm = T,
                n_LOH = sum(n_LOH_ID),
                n_LOH_crct = sum(n_LOH_crct_ID),
                event_per_gnm_rate = mean(n_LOH_ID / .n_gens),
                event_per_gnm_se = se(n_LOH_ID / .n_gens),
                event_per_gnm_crct = mean(n_LOH_crct_ID / .n_gens),
                event_per_gnm_crct_se = se(n_LOH_crct_ID / .n_gens)) %>%
      mutate(hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds)
    
    # Construct IvT corrected dataset tables -----
    LOHcounts_normalized_IvT_byClone <- rbind(iLOHcounts_normalized_byClone,
                                     tLOHcounts_normalized_byClone)
    
    LOHcounts_normalized_IvT_byHybrid <- rbind(iLOHcounts_normalized_byHybrid,
                                               tLOHcounts_normalized_byHybrid)
    
    # Construct overall corrected dataset tables -----
    # For total BPrates, sum iLOH and tLOH events for each clone
    LOHcounts_normalized_byClone <- rbind(iLOHcounts_normalized_byClone,
                                              tLOHcounts_normalized_byClone) %>%
      rename(n_LOH_ID = n_LOH,
             n_LOH_crct_ID = n_LOH_crct) %>%
      group_by(ID) %>%
      summarize(n_LOH = sum(n_LOH_ID),
                n_LOH_crct = sum(n_LOH_crct_ID),
                event_per_gnm_rate = sum(n_LOH_ID) / .n_gens,
                event_per_gnm_crct = sum(n_LOH_crct_ID) / .n_gens) %>%
      mutate(hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds)
 
    # Overall BP rate for focal hybrid -----
    LOHcounts_normalized_byHybrid <- LOHcounts_normalized_byClone %>%
      rename(n_LOH_ID = n_LOH,
             n_LOH_crct_ID = n_LOH_crct) %>%
      group_by() %>%
      summarize(n_LOH = sum(n_LOH_ID),
                n_LOH_crct = sum(n_LOH_crct_ID),
                event_per_gnm_rate = mean(n_LOH_ID / .n_gens),
                event_per_gnm_se = se(n_LOH_ID / .n_gens),
                event_per_gnm_crct = mean(n_LOH_crct_ID / .n_gens),
                event_per_gnm_crct_se = se(n_LOH_crct_ID / .n_gens)) %>%
      mutate(hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds)
  
    ## Construct corrected length histogram tables -----
    p_detect_IvT <- all_LOHbounds_merge %>%
      group_by(isTerm, .drop = F) %>%
      group_modify(.f = ~ CalcPrDetectLOH(.x, .n_markers = n_markers_Rep, 
                                          .log_bins_df = log_bins_df, 
                                          .min_bin_n = min_bin_n,
                                          .g_length = g_length_eff)) %>%
      mutate(n_undetect = round(n_crct) - n,
             hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds)
    
    all_LOHbounds_crct <- p_detect_IvT %>%
      ungroup() %>%
      filter(!isTerm) %>%
      reframe(AddUndetectedLOHbounds(., all_LOHbounds_merge)) %>%
      mutate(hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds)
    
    ## (If needed) Correct LOHrates due to undetected events -----
    # Length_LOHdetected <- all_LOHbounds_merge %>% 
    #   ungroup() %>% 
    #   summarize(s = sum(est_length)) %>%
    #   pull(s)
    # 
    # convLength_factor <- p_detect_IvT %>%
    #   ungroup() %>%
    #   mutate(undetect_length = n_undetect * 10^bin_mean) %>%
    #   summarize(f = (sum(undetect_length) + Length_LOHdetected_Rep) / Length_LOHdetected_Rep) %>%
    #   pull(f)
    # 
    # convLength_factor_IvT <- p_detect_IvT %>%
    #   group_by(isTerm) %>%
    #   mutate(detect_length = n * 10^bin_mean,
    #          undetect_length = (n_crct - n) * 10^bin_mean) %>%
    #   summarize(f = sum(detect_length + undetect_length)/sum(detect_length))
    
    # Calculate byClone conversion rates -----
    LOHrates_byClone_h <- all_LOHbounds_merge %>%
      group_by(ID, .drop = F) %>%
      summarise(conv_length = sum(est_length)) %>%
      mutate(f_Conv = conv_length/g_length_eff,
             per_bp_rate = f_Conv/.n_gens,
             log_per_bp_rate = log10(per_bp_rate)) %>%
      mutate(hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds)
    
    # Calculate byHybrid conversion rates -----
    LOHrates_byHybrid_h <- LOHrates_byClone_h %>%
      summarize(f_Conv = mean(f_Conv),
                per_bp_mean = mean(per_bp_rate),
                per_bp_se = se(per_bp_rate)) %>%
      mutate(hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds)
 
    # Calculate byClone IvT conversion rates -----
    LOHrates_IvT_byClone_h <- all_LOHbounds_merge %>%
      group_by(isTerm, ID, .drop = F) %>%
      summarise(conv_length = sum(est_length)) %>%
      mutate(f_Conv = conv_length/g_length_eff,
             per_bp_rate = f_Conv/.n_gens,
             log_per_bp_rate = log10(per_bp_rate),
             hybrid = .hybrid,
             proj_line = proj_id,
             proj_hybrid = .proj_hybrid,
             dataset = ds)
    
    # Calculate byHybrid IvT conversion rates -----
    LOHrates_IvT_byHybrid_h <- LOHrates_IvT_byClone_h %>%
      group_by(isTerm) %>%
      summarize(f_Conv = mean(f_Conv),
                per_bp_mean = mean(per_bp_rate),
                per_bp_se = se(per_bp_rate),
                hybrid = .hybrid,
                proj_line = proj_id,
                proj_hybrid = .proj_hybrid,
                dataset = ds)

    # Bind together Revised objects -----
    if(ds == "Revised") {
      proj_lines <- c(proj_lines, proj_id)
      hybrid_levels <- c(hybrid_levels, .hybrid)
      proj_hybrids <- c(proj_hybrids, .proj_hybrid)
      
      n_gens_allStudies <- rbind(n_gens_allStudies, 
                                 data.frame(hybrid = .hybrid, n_gens = .n_gens))
      n_clones_allStudies <- rbind(n_clones_allStudies, 
                                   data.frame(hybrid = .hybrid,
                                              n_clones = .n_clones))
      
      LOHbounds_Rev <- rbind(LOHbounds_Rev, all_LOHbounds_merge_Rev)
      
      BPrates_IvT_byClone_Rev <- rbind(BPrates_IvT_byClone_Rev, LOHcounts_normalized_IvT_byClone)
      BPrates_IvT_byHybrid_Rev <- rbind(BPrates_IvT_byHybrid_Rev, LOHcounts_normalized_IvT_byHybrid)
      BPrates_byClone_Rev <- rbind(BPrates_byClone_Rev, LOHcounts_normalized_byClone)
      BPrates_byHybrid_Rev <- rbind(BPrates_byHybrid_Rev, LOHcounts_normalized_byHybrid)
      
      LOHrates_IvT_byClone_Rev <- rbind(LOHrates_IvT_byClone_Rev, LOHrates_IvT_byClone_h)
      LOHrates_IvT_byHybrid_Rev <- rbind(LOHrates_IvT_byHybrid_Rev, LOHrates_IvT_byHybrid_h)
      
      LOHrates_byClone_Rev <- rbind(LOHrates_byClone_Rev, LOHrates_byClone_h)
      LOHrates_byHybrid_Rev <- rbind(LOHrates_byHybrid_Rev, LOHrates_byHybrid_h)
      
      LOHlengths_crct_IvT_Rev <- rbind(LOHlengths_crct_IvT_Rev, p_detect_IvT_Rev)
      LOHbounds_crct_Rev <- rbind(LOHbounds_crct_Rev, all_LOHbounds_crct)
      
      # Order hybrids by overall LOH event rates -----
      hybrid_order <- BPrates_byHybrid_Rev %>% 
        arrange(event_per_gnm_crct) %>% 
        pull(hybrid)
      
    } else {
      # Bind together Reported objects -----
      LOHbounds_Rep <- rbind(LOHbounds_Rep, all_LOHbounds_merge)
      
      BPrates_IvT_byClone_Rep <- rbind(BPrates_IvT_byClone_Rep, LOHcounts_normalized_IvT_byClone)
      BPrates_IvT_byHybrid_Rep <- rbind(BPrates_IvT_byHybrid_Rep, LOHcounts_normalized_IvT_byHybrid)
      BPrates_byClone_Rep <- rbind(BPrates_byClone_Rep, LOHcounts_normalized_byClone)
      BPrates_byHybrid_Rep <- rbind(BPrates_byHybrid_Rep, LOHcounts_normalized_byHybrid)
      
      LOHrates_IvT_byClone_Rep <- rbind(LOHrates_IvT_byClone_Rep, LOHrates_IvT_byClone_h)
      LOHrates_IvT_byHybrid_Rep <- rbind(LOHrates_IvT_byHybrid_Rep, LOHrates_IvT_byHybrid_h)
      LOHrates_byClone_Rep <- rbind(LOHrates_byClone_Rep, LOHrates_byClone_h)
      LOHrates_byHybrid_Rep <- rbind(LOHrates_byHybrid_Rep, LOHrates_byHybrid_h)
      
      LOHlengths_crct_IvT_Rep <- rbind(LOHlengths_crct_IvT_Rep, p_detect_IvT_Rep)
      LOHbounds_crct_Rep <- rbind(LOHbounds_crct_Rep, all_LOHbounds_crct)
    }
  }

  # Save output files -----
  if(ds == "Revised") {
    
    ## Metadata files ----
    if(i == 1){
      save(chrom_bounds_Ref, chrom_bounds_Ref_file)
      save(chrom_bounds_Ref, gsub("allStudies", proj_id
                                  
                                  chrom_bounds_Ref_file))
    }
    save(n_gens_allStudies, file = n_gens_allStudies_file)
    save(n_clones_allStudies, file = n_clones_allStudies_file)
    save(hybrid_order, file = hybrid_order_file)
    save(hybrid_levels, file = hybrid_levels_file)
    save(proj_hybrids, file = proj_hybrids_file)
    save(proj_lines, file = proj_lines_file)
    
    # Revised tables -----
    save(BPrates_byClone_Rev, file = BPrates_byClone_Rev_file)
    save(BPrates_byHybrid_Rev, file = BPrates_byHybrid_Rev_file)
    
    save(LOHrates_byClone_Rev, file = LOHrates_byClone_Rev_file)
    save(LOHrates_byHybrid_Rev, file = LOHrates_byHybrid_Rev_file)
    
    save(BPrates_IvT_byClone_Rev, file = BPrates_IvT_byClone_Rev_file)
    save(BPrates_IvT_byHybrid_Rev, file = BPrates_IvT_byHybrid_Rev_file)
    
    save(LOHrates_IvT_byClone_Rev, file = LOHrates_IvT_byClone_Rev_file)
    save(LOHrates_IvT_byHybrid_Rev, file = LOHrates_IvT_byHybrid_Rev_file)
    
    save(LOHlengths_crct_IvT_Rev, file = LOHlengths_crct_IvT_hist_Rev_file)
    
    save(LOHbounds_Rev, file = LOHbounds_Rev_file)
    save(LOHbounds_crct_Rev, file = LOHbounds_crct_Rev_file)
    
  } else {
    ## Reported tables -----
    save(BPrates_byClone_Rep, file = BPrates_byClone_Rep_file)
    save(BPrates_byHybrid_Rep, file = BPrates_byHybrid_Rep_file)
    
    save(LOHrates_byClone_Rep, file = LOHrates_byClone_Rep_file)
    save(LOHrates_byHybrid_Rep, file = LOHrates_byHybrid_Rep_file)
    
    save(BPrates_IvT_byClone_Rep, file = BPrates_IvT_byClone_Rep_file)
    save(BPrates_IvT_byHybrid_Rep, file = BPrates_IvT_byHybrid_Rep_file)
    
    save(LOHrates_IvT_byClone_Rep, file = LOHrates_IvT_byClone_Rep_file)
    save(LOHrates_IvT_byHybrid_Rep, file = LOHrates_IvT_byHybrid_Rep_file)
    
    save(LOHlengths_crct_IvT_Rep, file = LOHlengths_crct_IvT_hist_Rep_file)
    
    save(LOHbounds_crct_Rep, file = LOHbounds_crct_Rep_file)
    
  }
}

