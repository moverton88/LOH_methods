
# Initialize -----
base_dir <- "./"
allStudies_dir <- paste0(base_dir, "experiments/allStudies/")
ini_script <- paste0(allStudies_dir, "code/01_initialze_allStudies")
source(ini_script)

## Input filenames -------
# hybrid_order_file <- paste0(all_data_dir, "hybrid_order.RData")
# n_clones_file <- paste0(all_data_dir, "n_clones_allStudies.RData")
# n_gens_file <- paste0(all_data_dir, "n_gens_allStudies.RData")
# LOHbounds_Rev_file <- paste0(all_data_dir, "LOHbounds_Rev.RData")

# Load datasets ###############################################################
load(hybrid_order_file)             # hybrid_order
load(n_clones_file)                 # n_clones_allStudies
load(n_gens_file)                   # n_gens_allStudies
load(LOHbounds_Rev_file)            # LOHbounds_Rev

# Data pre-treatment ##########################################################

chrom_bounds_Ref$centrom <- centrom_df$POS
chrom_arm_lengths <- chrom_bounds_Ref %>%
  mutate(L = centrom,
         R = length - centrom) %>%
  select(CHROM, L, R) %>%
  pivot_longer(cols = -CHROM, names_to = "arm", values_to = "length") %>%
  mutate(CHROM_arm = factor(paste0(CHROM, "_", arm)),
         f_length = length / g_length)

CHROM_arm_levels <- paste0(rep(chrom_bounds_Ref$CHROM, each = 2), "_", c("L", "R"))

# From the table of LOH events for all studies, count the number of events
# occurring on each arm. Some events span centromeres, in which case the location 
# of the breakpoint is used. 
BPrate_CHROMarm_IvT_perClone <- LOHbounds_Rev %>% 
  GetLOHcoordinates() %>% 
  mutate(ID = as.character(ID),
         CHROM_arm = factor(paste0(CHROM, "_", ifelse(dist_cent_mid < 0, "L", "R"))),
         isTerm = factor(ifelse(isTerm, "T", "I"))) %>%
  ungroup() %>%
  count(hybrid, proj_line, ID, isTerm, CHROM_arm, .drop = F) %>%
  rowwise() %>%
  mutate(n_clones = n_clones_allStudies$n_clones[n_clones_allStudies$hybrid == hybrid],
         n_gens_ID = n_gens_allStudies$n_gens[n_gens_allStudies$hybrid == hybrid],
         arm_length = chrom_arm_lengths$length[chrom_arm_lengths$CHROM_arm == CHROM_arm],
         arm_length_f = arm_length/g_length) %>%
  group_by(ID, isTerm) %>%
  mutate(CHROM_arm_count = n,
         CHROM_arm_rate = n/n_gens_ID,
         CHROM_arm_fraction = n/sum(n)) %>%
  rowwise() %>%
  mutate(CHROM_arm_lenNorm_rate = CHROM_arm_rate / arm_length) %>%
  group_by(hybrid, proj_line, ID, isTerm) %>%
  mutate(nrm_score = (CHROM_arm_rate - mean(CHROM_arm_rate)) / mean(CHROM_arm_rate)) %>%
  ungroup() %>%
  mutate(hybrid = factor(hybrid, hybrid_order))

# Supplementary table -----

BPrate_CHROMarm_IvT_perClone_supp <- BPrate_CHROMarm_IvT_perClone %>%
  mutate(arm_length = arm_length_f * g_length,
         n_gens = n_gens_ID) %>%
  select(isTerm, hybrid, ID, n_gens, CHROM_arm, arm_length, CHROM_arm_count) %>%
  pivot_wider(names_from = "isTerm", values_from = "CHROM_arm_count", 
              names_prefix = "term_") %>%
  rename(iLOH_count = term_I,
         tLOH_count = term_T) %>%
  arrange(hybrid, ID, CHROM_arm)

write.csv(BPrate_CHROMarm_IvT_perClone_supp,
          file = paste0(all_data_dir, "BPrate_CHROMarm_IvT_perClone_supp.csv"))



# GLMM plots ####

# iLOH
# i_cept <- 0.020
# i_slopes <- c(0.174, 0.264, 0.713, 0.739, 
#               0.474, 0.732, 1.470, 3.461, 
#               4.573, 8.081, 9.200, 12.866)
# 
# mn_mx_arm_lengths <- chrom_arm_lengths %>% summarize(mn = min(length)/1E6, mx = max(length)/1E6) 
# 
# hybrid_segments <- data.frame(hybrid = hybrid_order,
#                               .x = mn_mx_arm_lengths$mn,
#                               .x_end = mn_mx_arm_lengths$mx) %>% 
#   merge(., n_gens_allStudies, by = "hybrid") %>%
#   mutate(hybrid = factor(hybrid, hybrid_order), 
#          .y = (i_cept + i_slopes) * mn_mx_arm_lengths$mn/n_gens,
#          .y_end = (i_cept + i_slopes) * mn_mx_arm_lengths$mx/n_gens) %>%
#   arrange(hybrid)
# 

hybrid_limits <- data.frame(hybrid = factor(hybrid_order),
                            ymax = c(rep(1.5E-3, 4),
                                     rep(4.5E-3, 4),
                                     rep(1.6E-2, 4)))

iBPrate_CHROMarm_x_hybrid_seg_plot <- BPrate_CHROMarm_IvT_perClone %>%
  filter(isTerm == "I") %>%
  mutate(n = CHROM_arm_count) %>%
  group_by(hybrid, proj_line, CHROM_arm, arm_length_f) %>%
  summarize(CHROM_arm_rate_mean = mean(CHROM_arm_rate),
            CHROM_arm_count = sum(n)) %>%
  group_by(hybrid, proj_line) %>%
  mutate(CHROM_arm_fraction = CHROM_arm_rate_mean/sum(CHROM_arm_rate_mean)) %>%
  ungroup() %>%
  mutate(hybrid = factor(hybrid, hybrid_order)) %>%
  # mutate(hybrid_line = factor(paste0(hybrid, "\n", proj_line), proj_hybrids[iHO])) %>%
  # filter(hybrid == "BYxRM") %>%
  # ggplot(aes(arm_length_f * g_length/1000, CHROM_arm_rate_mean)) +
  ggplot(aes(arm_length_f * g_length/1E6, CHROM_arm_rate_mean * 1E3)) +
  # ggplot(aes(arm_length_f, CHROM_arm_fraction)) +
  # geom_abline(linewidth = 0.2) +
  geom_label(data = hybrid_limits, aes(1E-3, ymax * 0.9 * 1E3, label = hybrid),
             label.size = 0, label.padding = unit(0.5, "lines"), hjust = 0) +
  geom_point(data = hybrid_limits, aes(x = 1, y = ymax * 1E3),
             color = "transparent") +
  geom_point(shape = 16, color = "grey20", alpha = 0.6, size = 2.5) + 
  geom_smooth(method = "lm", se = F,
              color = "skyblue3", fill = "dodgerblue", alpha = 0.2) +
  # geom_segment(data = hybrid_segments, (aes(x = .x, xend = .x_end, y = .y, yend = .y_end)),
  #              color = "skyblue3") +
  xlim(0, NA) +
  # scale_y_continuous(labels = function(x) {scientific_10(x, digit = 2)}) +
  labs(x = "Chromosome arm length (Mb)",
       y = bquote("Event rate, "%*%10^-3*","~gen^-1)) +
  # scale_color_manual(values = rev(lineagePal)) +
  facet_wrap(~hybrid, scales = "free_y") +
  coord_cartesian(ylim = c(-5E-7, NA)) +
  theme(text = element_text(size = 14),
        strip.text = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(color = "grey50"),
        legend.title = element_blank(),
        legend.background = element_rect(fill = "white", color = "white"),
        legend.position = "inside",
        legend.position.inside = c(0.1, 0.7),
        legend.key.spacing.y = unit(0.4, "lines"))

iBPrate_CHROMarm_x_hybrid_seg_plot

ggsave(filename = basename("iBPrate_CHROMarm_x_hybrid_seg_plot.png"),
       path = "~/SK_Lab/PhD_Projects/LOH_methods/paper/scratch_figures",
       plot = iBPrate_CHROMarm_x_hybrid_seg_plot,
       device = "png",
       width = 8 * 1.1, height = 4.5 * 1.1,
       units = "in",
       dpi = 600)


hybrid_limits <- data.frame(hybrid = factor(hybrid_order),
                            ymax = c(rep(2E-4, 4),
                                     rep(4.5E-4, 4),
                                     rep(4.2E-4, 4)))

XIIR_highlight <- BPrate_CHROMarm_IvT_perClone %>%
  filter(isTerm == "T") %>%
  mutate(n = CHROM_arm_count) %>%
  group_by(hybrid, proj_line, CHROM_arm, arm_length_f) %>%
  summarize(CHROM_arm_rate_mean = mean(CHROM_arm_rate) - 1/n_gens_ID[1]/n(),
            CHROM_arm_count = sum(n)) %>%
  group_by(hybrid, proj_line) %>%
  mutate(CHROM_arm_fraction = CHROM_arm_rate_mean/sum(CHROM_arm_rate_mean)) %>%
  filter(CHROM_arm == "12_R")

IIR_highlight <- BPrate_CHROMarm_IvT_perClone %>%
  filter(isTerm == "T") %>%
  mutate(n = CHROM_arm_count) %>%
  group_by(hybrid, proj_line, CHROM_arm, arm_length_f) %>%
  summarize(CHROM_arm_rate_mean = mean(CHROM_arm_rate) - 1/n_gens_ID[1]/n(),
            CHROM_arm_count = sum(n)) %>%
  group_by(hybrid, proj_line) %>%
  mutate(CHROM_arm_fraction = CHROM_arm_rate_mean/sum(CHROM_arm_rate_mean)) %>%
  filter(CHROM_arm == "02_R")

tBPrate_CHROMarm_x_hybrid_seg_plot <- BPrate_CHROMarm_IvT_perClone %>%
  filter(isTerm == "T") %>%
  mutate(n = CHROM_arm_count) %>%
  group_by(hybrid, proj_line, CHROM_arm, arm_length_f) %>%
  summarize(CHROM_arm_rate_mean = mean(CHROM_arm_rate) - 1/n_gens_ID[1]/n(),
            CHROM_arm_count = sum(n)) %>%
  group_by(hybrid, proj_line) %>%
  mutate(CHROM_arm_fraction = CHROM_arm_rate_mean/sum(CHROM_arm_rate_mean)) %>%
  ungroup() %>%
  mutate(hybrid = factor(hybrid, hybrid_order)) %>%
  ggplot(aes(arm_length_f * g_length/1E6, CHROM_arm_rate_mean * 1E4)) +
  geom_label(data = hybrid_limits, aes(1E-3, ymax * 0.9 * 1E4, label = hybrid),
             label.size = 0, label.padding = unit(0.5, "lines"), hjust = 0) +
  geom_point(data = hybrid_limits, aes(x = 1, y = ymax * 1E4),
             color = "transparent") +
  geom_point(shape = 16, color = "grey20", alpha = 0.6, size = 2.5) + 
  geom_smooth(method = "lm", se = F,
              color = "skyblue3", fill = "dodgerblue", alpha = 0.2) +
  geom_point(data = XIIR_highlight,
             aes(arm_length_f * g_length/1E6, CHROM_arm_rate_mean * 1E4),
             size = 4, color = "orange") +
  geom_point(data = XIIR_highlight,
             aes(arm_length_f * g_length/1E6, CHROM_arm_rate_mean * 1E4),
             size = 2.5, color = "grey40") +
  geom_point(data = IIR_highlight,
             aes(arm_length_f * g_length/1E6, CHROM_arm_rate_mean * 1E4),
             size = 4, color = "turquoise2") +
  geom_point(data = IIR_highlight,
             aes(arm_length_f * g_length/1E6, CHROM_arm_rate_mean * 1E4),
             size = 2.5, color = "grey40") +
  # geom_segment(data = hybrid_segments, (aes(x = .x, xend = .x_end, y = .y, yend = .y_end)),
  #              color = "skyblue3") +
  xlim(0, NA) +
  # scale_y_continuous(labels = function(x) {scientific_10(x, digit = 2)}) +
  labs(x = "Chromosome arm length (Mb)",
       y = bquote("Event rate, "%*%10^-4*","~gen^-1)) +
  # scale_color_manual(values = rev(lineagePal)) +
  facet_wrap(~hybrid, scales = "free_y") +
  coord_cartesian(ylim = c(-5E-7, NA)) +
  theme(text = element_text(size = 14),
        strip.text = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(color = "grey50"),
        legend.title = element_blank(),
        legend.background = element_rect(fill = "white", color = "white"),
        legend.position = "inside",
        legend.position.inside = c(0.1, 0.7),
        legend.key.spacing.y = unit(0.4, "lines"))

tBPrate_CHROMarm_x_hybrid_seg_plot

ggsave(filename = basename("tBPrate_CHROMarm_x_hybrid_seg_IIR_plot.png"),
       path = "~/SK_Lab/PhD_Projects/LOH_methods/paper/scratch_figures",
       plot = tBPrate_CHROMarm_x_hybrid_seg_plot,
       device = "png",
       width = 8 * 1.1, height = 4.5 * 1.1,
       units = "in",
       dpi = 600)

