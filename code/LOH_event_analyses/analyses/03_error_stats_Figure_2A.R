#------------------------------------------------------------------------------#
# The 03_calculate_error_stats.R takes in the four callsets: S288C, RM, dual, 
# and dualFilt, and calculates the Hetero-FDR and Homo-FDR for each. 

# Creates plot for Figure 2A
#------------------------------------------------------------------------------#

if(!exists("het_consensus")) {
  cat("Object 'het_consensus' not set, defaulting to 6")
  het_consensus <- 6
}
if(!exists("hom_consensus")) {
  cat("Object 'hom_consensus' not set, defaulting to 6")
  hom_consensus <- 6
}

#------------------------------------------------------------------------------#
# Initialize
source(ini_script)

error_rates_file <- paste0(data_dir_int, "error_rates.RData")
error_rates_table_file <- paste0(data_dir_int, "error_rates_SuppTable.RData")

SNPs_cols <- c("ID", "Line", "Rep", 
               "CHROM", "POS", "POSi",
               "REF", "ALT",
               "Ref_DP_final", "Alt_DP_final", "Sum_DP_final", 
               "f_Alt", "GT", "GQ")

#------------------------------------------------------------------------------#
# Load S288C dataset and standardize format -----
SNPs_file <- type_ref_callset
load(SNPs_file)

if(!any(colnames(SNPs_merge_finalGT) == "Line") |
   !any(colnames(SNPs_merge_finalGT) == "Rep")) {
  SNPs_merge_finalGT <- SNPs_merge_finalGT %>% CategoriesFromID(., ID_pattern, line_incl_tx = line_incl_tx) 
}

SNPs_merge_finalGT_S288C <- SNPs_merge_finalGT %>%
  filter(!ID %in% c(contaminated, bad_seq),
         !Line %in% c(triploid_Lines, no_Anc)) %>%
  MarkTelomeres(., chrom_bounds = chrom_bounds_Ref, telo_length = telo_length) %>%
  filter(!telo) %>% select(-telo) 

SNPs_merge_finalGT_S288C <- SNPs_merge_finalGT_S288C %>% 
  select(all_of(SNPs_cols)) %>%
  mutate(Anc = ID %in% anc_ID)

#------------------------------------------------------------------------------#
# Load RM dataset and standardize format -----
SNPs_file <- P2_ref_callset
load(SNPs_file)

if(!any(colnames(SNPs_merge_finalGT) == "Line") |
   !any(colnames(SNPs_merge_finalGT) == "Rep")) {
  SNPs_merge_finalGT <- SNPs_merge_finalGT %>% CategoriesFromID(., ID_pattern, line_incl_tx = line_incl_tx) 
}

SNPs_merge_finalGT_RM <- SNPs_merge_finalGT %>%
  filter(!ID %in% c(contaminated, bad_seq),
         !Line %in% c(triploid_Lines, no_Anc)) %>% 
  MarkTelomeres(., chrom_bounds = chrom_bounds_Ref, telo_length = telo_length) %>%
  filter(!telo) %>% select(-telo)

P2xS288C_SNPs <- ParseParentVCF(P2xS288C_SNPs_file) %>% 
  filter(nchar(REF) == 1, nchar(ALT) == 1) %>%
  mutate(Parent = "P2")

SNPs_merge_finalGT_RM <- SNPs_merge_finalGT %>%
  filter(GT %in% GT_levels) %>%
  mutate(Ref_DP_P2call = Ref_DP_final, Alt_DP_P2call = Alt_DP_final) %>%
  select(!contains("final")) %>%
  merge(., P2xS288C_SNPs %>% select(c(CHROM, POS, POSi, REF, ALT, GT)), by = c("CHROM", "POS", "POSi"), 
        suffixes = c("_P2call", "_P1call"), all.x = T, sort = F) %>%
  mutate(GT_P1call = "0/1") %>% 
  arrange(ID, POSi) %>%
  SwapCrossedAlleles(., annotated_POSi = P2xS288C_SNPs$POSi) %>% 
  select(-contains("P1call")) %>%
  mutate(REF = REF_P2call, ALT = ALT_P2call, 
         Ref_DP_final = Ref_DP_P2call, Alt_DP_final = Alt_DP_P2call,
         Sum_DP_final = Ref_DP_final + Alt_DP_final,
         f_Alt = Ref_DP_final/Sum_DP_final,
         GT = GT_P2call) %>%
  select(all_of(SNPs_cols))

#------------------------------------------------------------------------------#
# Load dual-reference dataset and standardize format -----
SNPs_file <- dual_ref_callset
load(SNPs_file)

if(!any(colnames(SNPs_merge_finalGT) == "Line") |
   !any(colnames(SNPs_merge_finalGT) == "Rep")) {
    SNPs_merge_finalGT <- SNPs_merge_finalGT %>% CategoriesFromID(., ID_pattern, line_incl_tx = line_incl_tx) 
}

SNPs_merge_finalGT <- SNPs_merge_finalGT %>%
  filter(!ID %in% c(contaminated, bad_seq),
         !Line %in% c(triploid_Lines, no_Anc)) %>% 
  MarkTelomeres(., chrom_bounds = chrom_bounds_Ref, telo_length = telo_length) %>%
  filter(!telo) %>% select(-telo)

#------------------------------------------------------------------------------#
# Calculate error rates -----

error_rates_S288C <- SNPs_merge_finalGT_S288C %>% 
  ErrorFromPhylo(., flsHet_support = hom_consensus) %>%
  mutate(method = "S288C")

error_rates_RM <- SNPs_merge_finalGT_RM %>% 
  ErrorFromPhylo(., flsHet_support = hom_consensus) %>%
  mutate(method = "RM")

error_rates_Dual <- SNPs_merge_finalGT %>% 
  ErrorFromPhylo(., flsHet_support = hom_consensus) %>%
  mutate(method = "Dual")

error_rates_DualFilter <- SNPs_merge_finalGT %>%
  filter(!BB_reject) %>%
  ErrorFromPhylo(., flsHet_support = hom_consensus) %>%
  mutate(method = "DualFilter")

error_rates <- rbind(error_rates_S288C, error_rates_RM, error_rates_Dual, error_rates_DualFilter) %>%
  mutate(method = factor(method, c("S288C", "RM", "Dual", "DualFilter")))

save(error_rates, file = error_rates_file)
# load(error_rates_file)

#------------------------------------------------------------------------------#
# Construct Table S1 -----
error_rates_table <- error_rates %>% 
  filter(n_Het_q > 0, n_Hom_q > 0) %>%
  group_by(method) %>%
  summarize(mn_F_Het_query = mean(n_Hom_q),
            mn_F_Het_count = mean(n_F_Het),
            Hetero_FDR = mean(F_Het_per_Het),
            mn_F_Hom_query = mean(n_Het_q),
            mn_F_Hom_count = mean(n_F_Hom),
            Homo_FDR = mean(F_Hom_per_Hom))

save(error_rates_table, file = error_rates_table_file)

#------------------------------------------------------------------------------#
# Construct plot for Figure 2A,B -----
method_pairs <- UniqueCombos(c("S288C", "RM", "Dual", "DualFilter"), c("S288C", "RM", "Dual", "DualFilter"))

F_Hom_pairwisePermTest <- method_pairs %>%
  rowwise() %>%
  mutate(p_value = perm_test(error_rates %>% 
                               filter(n_Het_q > 0, n_Hom_q > 0) %>%
                               filter(method %in% c(Var1, Var2)), 
                             response_var = "F_Hom_per_Hom", cat_var = "method", 
                             test_stat = mean, n_perms = 10000, rtrn = "p"),
         label = ifelse(p_value == 0, "< 0.0001", as.character(signif(p_value, 2))))

F_Het_pairwisePermTest <- method_pairs %>%
  rowwise() %>%
  mutate(p_value = perm_test(error_rates %>% 
                               filter(n_Het_q > 0, n_Hom_q > 0) %>%
                               filter(method %in% c(Var1, Var2)), 
                             response_var = "F_Het_per_Het", cat_var = "method", 
                             test_stat = mean, n_perms = 10000, rtrn = "p"),
         label = ifelse(p_value == 0, "< 0.0001", as.character(signif(p_value, 2))))

y_lims <- error_rates %>% 
  ungroup() %>% 
  filter(n_Het_q > 0, n_Hom_q > 0) %>%
  summarize(mx_Hom = max(F_Hom_per_Hom),
            mx_Het = max(F_Het_per_Het))

set.seed(224)
Hom_error_plot <- error_rates %>%
  filter(n_Het_q > 0, n_Hom_q > 0) %>%
  ggplot(aes(x = method, y = F_Hom_per_Hom)) +
  geom_bracket(data = F_Hom_pairwisePermTest[c(2, 4, 6),], 
               aes(xmin = Var2, xmax = Var1, label = label),
               tip.length = 0.015,
               y.position = y_lims$mx_Hom * 1.3, step.increase = -0.06) +
  geom_jitter(height = 0, width = 0.175, size = 2.5, alpha = 0.4) +
  geom_violin(alpha = 0, color = "grey30", linewidth = 0.2, scale = "width") +
  stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "errorbar", width = 0.6) +
  scale_x_discrete(labels = c("S288C ref.", "RM ref.", "Dual ref.", "Dual ref. \nw/ filter")) +
  scale_y_continuous(breaks = seq(0, 0.15, 0.05),
                     labels = function(x) scientific_10(x, 2)) +
  labs(title = "Homozygous FDR") +
  theme(text = element_text(size = 15),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.title = element_blank())

Hom_error_plot

ggsave("Hom_error_rates_plot.png", plot = Hom_error_plot,
       device = "png", path = figures_dir,
       width = 6, height = 9, 
       units = "in", dpi = 600)

set.seed(905)
Het_error_plot <- error_rates %>%
  filter(n_Het_q > 0, n_Hom_q > 0) %>%
  ggplot(aes(x = method, y = F_Het_per_Het)) +
  geom_bracket(data = F_Het_pairwisePermTest[c(2, 4, 6),],
               aes(xmin = Var2, xmax = Var1, label = label), 
               tip.length = 0.015,
               y.position = y_lims$mx_Het * 1.3, step.increase = -0.06) +
  geom_jitter(height = 0, width = 0.175, size = 2.5, alpha = 0.4) +
  geom_violin(alpha = 0, color = "grey30", linewidth = 0.2, scale = "width") +
  stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "errorbar", width = 0.6) +
  scale_x_discrete(labels = c("S288C ref.", "RM ref.", "Dual ref.", "Dual ref. \nw/ filter")) +
  scale_y_continuous(breaks = seq(0, 0.0005, 0.00025),
                     labels = function(x) scientific_10(x, 2)) +
  labs(title = "Heterozygous FDR") +
  theme(text = element_text(size = 15),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.title = element_blank())

Het_error_plot

ggsave("Het_error_rates_plot.png", plot = Het_error_plot,
       device = "png", path = figures_dir,
       width = 6, height = 9, 
       units = "in", dpi = 600)

combo_error_plot <- Het_error_plot | Hom_error_plot

combo_error_plot

scale_factor <- 1.5
ggsave("Error_rates_plot.pdf", plot = combo_error_plot,
       device = "pdf", path = figures_dir,
       width = 6 * scale_factor, height = 4 * scale_factor, 
       units = "in")
