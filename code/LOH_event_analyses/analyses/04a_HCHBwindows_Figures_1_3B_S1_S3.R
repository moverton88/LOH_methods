#------------------------------------------------------------------------------#
# The 04_HCHB_windows.R file takes the 'LOH_tracts' objects from the S288C, RM, 
# dual, and dualFilt datasets. For each, it calculates the homolog bias in 
# genomic windows.

# This script generates the plots for Figures 1, 3C, S1 and S3.

#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
# Script parameters -----
BH_fdr <- 0.05
window_size <- 5E4
slide_interval <- 5E4

#------------------------------------------------------------------------------#
# Initialize -----
source(ini_script)

LOH_tracts_S288C_file <- paste0(data_int_dir, glue("{proj_id}_{Line}_LOHtracts_type.RData"))
LOH_tracts_RM_file <- paste0(data_int_dir, glue("{proj_id}_{Line}_LOHtracts_{P2}.RData"))
LOH_tracts_dual_file <- paste0(data_int_dir, glue("{proj_id}_{Line}_LOHtracts_dual.RData"))
LOH_tracts_dualFilt_file <- paste0(data_int_dir, glue("{proj_id}_{Line}_LOHtracts_dualFilt.RData"))

LOH_bounds_S288C_file <- paste0(data_int_dir, glue("{proj_id}_{Line}_LOHbounds_type.RData"))
LOH_bounds_RM_file <- paste0(data_int_dir, glue("{proj_id}_{Line}_LOHbounds_{P2}.RData"))

LOH_SNPs_S288C_file <- paste0(data_int_dir, glue("{proj_id}_LOH_SNPs_{Line}_type.RData"))

#------------------------------------------------------------------------------#
# S288C homolog bias ----
## Load S288C LOH tracts -----
load(LOH_tracts_S288C_file)

## Calculate S288C window-specific homolog biases -----
win_df_tract_S288C <- CountWindowConversions(all_LOH_tracts, fdr = BH_fdr)
save(win_df_tract_S288C, file = paste0(data_dir, "int/", .proj_line, "_win_homBias_type.RData"))

## Plot S288C window homolog bias -----
max_pP <- win_df_tract_S288C %>% summarize(m = max(neg_log_p)) %>% pull(m)
.ylim <- ceiling(max_pP)

win_homBias_S288C_plot <- win_df_tract_S288C %>% 
  CalcChromCoords(POSi_col = "POSi") %>%
  ggplot() +
  geom_rect(data = chrom_bounds_Ref[seq(1, 15, 2),],
            aes(xmin = start/1000, xmax = end/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.2, fill = c("white"), color = "grey30", linewidth = 0.1) +
  geom_rect(data = chrom_bounds_Ref[seq(2, 16, 2),],
            aes(xmin = start/1000, xmax = end/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.5, fill = c("grey90"), color = "grey30", linewidth = 0.1) +
  annotate(geom = "segment", x = -Inf, xend = Inf, y = 5, yend = 5,
           color = "grey70", linewidth = 0.25) +
  geom_segment(data = win_df_tract_S288C %>% filter(rejectNull_BH), 
               aes(x = POSi/1000, xend = POSi/1000, y = 0, yend = neg_log_p),
               color = "grey50", linewidth = 0.25) +
  geom_point(aes(POSi/1000, neg_log_p, color = f_P1, shape = rejectNull_BH), size = 2, stroke = 1) +
  scale_shape_manual(name = "Significantly Biased", 
                     values = c(1, 16),
                     guide = "none") +
  scale_color_gradientn(name = "Fraction of conversions",
                        colors = allelePal_gradient,
                        values = c(0, 0.25, 0.5, 0.75, 1),
                        labels = c("100% \nRM", "", " 50% \nBY", "", "100% \nBY"),
                        guide = guide_colorbar(title.position = "top",
                                               direction = "horizontal",
                                               barwidth = unit(5, "cm"),
                                               barheight = unit(0.5, "cm"),
                                               title.vjust = 0.5,
                                               order = 1)) +
  scale_x_continuous(expand = c(0.01, 0), 
                     breaks = (chrom_bounds_Ref$start + chrom_bounds_Ref$end)/2000,
                     labels = chrom_bounds_Ref$rom_CHROM) +
  scale_y_continuous(expand = c(0, 0), 
                     limits = c(0, .ylim + 1),
                     breaks = seq(0, .ylim, 5)) +
  labs(x = "Chromosome", 
       y = bquote(-log[10]~italic("P"))) +
  theme(text = element_text(size = 16),
        panel.grid.major.y = element_line(linewidth = 0.1, color = "grey50"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(vjust = 2.5),
        # legend.position = "none",
        legend.position = "inside",
        # legend.position.inside = c(0.875, 0.825),
        legend.position.inside = c(0.875, 0.85),
        # legend.title.align = element_text(hjust = 0),
        legend.background = element_rect(color = NA, fill = alpha("white", 0.45)),
        legend.box.background = element_rect(color = NA, fill = alpha("white", 0.45)),
        legend.title = element_text(size = 12, hjust = 0.5),
        legend.text = element_text(size = 10),
        legend.box = "horizontal", 
        legend.box.just = "top",
        # legend.spacing.x = unit(0.2, "cm"),
        legend.margin = margin(0.5, 1, 0.5, 1, "lines"),
        plot.margin = unit(c(1, 0.5, 0.3, 0.3), "cm"))

win_homBias_S288C_plot

## Save S288C bias plot -----
scale_factor <- 1.2
ggsave(paste0(.proj_line, "_", ref_type, "_win_homBias_plot.pdf"), 
       plot = win_homBias_plot,
       device = "pdf", 
       path = figures_dir,
       width = 8.5 * scale_factor, height = 2.5 * scale_factor, 
       units = "in")

#------------------------------------------------------------------------------#
# RM homolog bias ----
## Load RM LOH tracts -----
load(LOH_tracts_RM_file)

## Calculate RM window-specific homolog biases -----
win_df_tract_RM <- CountWindowConversions(all_LOH_tracts, fdr = BH_fdr)
save(win_df_tract_RM, file = paste0(data_dir, "int/", .proj_line, "_win_homBias_RM.RData"))

## Plot RM window bias, inverted ----
max_pP <- win_df_tract_RM %>% summarize(m = max(neg_log_p)) %>% pull(m)
.ylim <- ceiling(max_pP)

win_homBias_plot_RM_inv <- win_df_tract_RM %>% 
  CalcChromCoords(POSi_col = "POSi") %>% 
  ggplot() +
  geom_rect(data = chrom_bounds_Ref[seq(1, 15, 2),],
            aes(xmin = start/1000, xmax = end/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.2, fill = c("white"), color = "grey60", linewidth = 0.1) +
  geom_rect(data = chrom_bounds_Ref[seq(2, 16, 2),],
            aes(xmin = start/1000, xmax = end/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.5, fill = c("grey90"), color = "grey30", linewidth = 0.1) +
  geom_segment(data = win_df_tract_RM %>% filter(rejectNull_BH), 
               aes(x = POSi/1000, xend = POSi/1000, y = 0, yend = -neg_log_p),
               color = "grey50", linewidth = 0.25) +
  geom_point(aes(POSi/1000, -neg_log_p, color = f_P1, shape = rejectNull_BH), size = 2, stroke = 1) +
  scale_shape_manual(name = "Significantly Biased", 
                     values = c(1, 16),
                     guide = guide_legend(title.position = "top",
                                          direction = "vertical",
                                          title.vjust = 0.9,
                                          title.hjust = 0.2,
                                          order = 2)) +
  scale_color_gradientn(name = "Fraction of conversions",
                        colors = allelePal_gradient,
                        values = c(0, 0.25, 0.5, 0.75, 1),
                        labels = c("100% \nto RM", "", " 50% \neach", "", "100% \nto BY"),
                        guide = guide_colorbar(title.position = "top",
                                               direction = "horizontal",
                                               barwidth = unit(5, "cm"),
                                               barheight = unit(0.7, "cm"),
                                               title.vjust = 0.9,
                                               order = 1)) +
  scale_x_continuous(expand = c(0.01, 0), 
                     breaks = (chrom_bounds_Ref$start + chrom_bounds_Ref$end)/2000,
                     labels = chrom_bounds_Ref$rom_CHROM) +
  scale_y_continuous(expand = c(0, 0),
                     limits = c(-(.ylim + 1), 0),
                     breaks = seq(-25, 0, 5),
                     labels = seq(25, 0, -5)) +
  labs(x = "Chromosome", 
       y = bquote(-log[10]~italic("P"))) +
  theme(text = element_text(size = 16),
        panel.grid.major.y = element_line(linewidth = 0.1, color = "grey50"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(vjust = 2.5),
        legend.position = "none",
        # legend.position = "inside",
        # legend.position.inside = c(0.79, 0.825),
        # legend.title.align = element_text(hjust = 0),
        legend.background = element_rect(color = NA, fill = "white"),
        legend.box.background = element_rect(color = NA, fill = "white"),
        legend.title = element_text(size = 11, hjust = 0),
        legend.text = element_text(size = 10),
        legend.box = "horizontal", 
        legend.box.just = "top",
        legend.spacing.x = unit(0.2, "cm"),
        plot.margin = unit(c(0.1, 0.5, 0.3, 0.3), "cm"))

win_homBias_plot_RM_inv

## Save RM bias plot ----
ggsave(paste0(.proj_line, "_", ref_type, "_win_homBias_plot_RM.pdf"), 
       plot = win_homBias_plot_RM_inv,
       device = "pdf", 
       path = figures_dir,
       width = 8.5 * scale_factor, height = 2.5 * scale_factor, 
       units = "in")

# Plot Figure 1C ----
win_homBias_BY_RM_combo_plot <- win_homBias_S288C_plot / 
  win_homBias_plot_RM_inv +
  plot_layout(axes = "collect_x", axis_titles = "collect")

win_homBias_BY_RM_combo_plot

## Save Figure 1C -----
ggsave(paste0("Figure_1C.pdf"), 
       plot = win_homBias_BY_RM_combo_plot,
       device = "pdf", 
       path = figures_dir,
       width = 8.5 * scale_factor, height = 5 * scale_factor, 
       units = "in")

#------------------------------------------------------------------------------#
# S288C x RM homolog bias ----
## Merge window bias tables -----
win_df_tract_S288CxRM <- merge(win_df_tract_S288C %>% 
                                 select(1:3, 10:12) %>%
                                 rename_with(., .fn = ~ paste0("S288C_", .x, recycle0 = TRUE), !c(CHROM, start, end)),
                               win_df_tract_RM %>% 
                                 select(1:3, 10:12) %>%
                                 rename_with(., .fn = ~ paste0("RM_", .x, recycle0 = TRUE), !c(CHROM, start, end)),
                               by = c("CHROM", "start", "end")) %>% 
  mutate(S288C_neg_log_p_sign = S288C_neg_log_p * ifelse(S288C_f_P1 < 0.5, -1, 1),
         RM_neg_log_p_sign = RM_neg_log_p * ifelse(RM_f_P1 < 0.5, -1, 1)) %>%
  mutate(BH_state = factor(case_when(!S288C_rejectNull_BH & !RM_rejectNull_BH ~ "non-HCHB",
                                     S288C_rejectNull_BH & !RM_rejectNull_BH ~ "HCHB (S288C)",
                                     !S288C_rejectNull_BH & RM_rejectNull_BH ~ "HCHB (RM)",
                                     S288C_rejectNull_BH & RM_rejectNull_BH ~ "HCHB (S288C and RM)",
                                     .default = "none"), levels = c("non-HCHB", "HCHB (S288C)", "HCHB (RM)", "HCHB (S288C and RM)"))) %>%
  arrange(CHROM, start)

# Plot Figure S1 -----
win_tract_bias_S288CxRM_plot <- win_df_tract_S288CxRM %>%
  ggplot(aes(S288C_neg_log_p_sign, RM_neg_log_p_sign, color = BH_state)) + 
  geom_point(alpha = 0.7, size = 2.5) +
  scale_color_manual(values = c("grey20", allelePal[-2], "purple2")) +
  labs(x = bquote(-log[10]*italic("P")~"(S288C)"),
       y = bquote(-log[10]*italic("P")~"(RM)")) +
  xlim(-10, 45) + ylim(-25, 10) +
  theme(text = element_text(size = 16),
        panel.grid.minor = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size = 14),
        legend.position = "inside",
        legend.background = element_rect(fill = "white", color = "white"),
        legend.position.inside = c(0.25, 0.15))

win_tract_bias_S288CxRM_plot

## Save  Figure S1 -----
ggsave(paste0("Figure_S1.pdf"), 
       plot = win_tract_bias_S288CxRM_plot,
       device = "pdf", 
       path = figures_dir,
       width = 7.5, height = 7.5, 
       units = "in")

## Calculate HCHB statistics ----
win_df_tract_S288CxRM %>% 
  filter(BH_state != "non-HCHB") %>% 
  mutate(S288C_favorBY = S288C_f_P1 > 0.5,
         RM_favorBY = RM_f_P1 > 0.5) %>%
  count(BH_state, S288C_favorBY, RM_favorBY) %>%
    mutate(S288C_favorBY = ifelse(BH_state == "HCHB (RM)", NA, S288C_favorBY),
           RM_favorBY = ifelse(BH_state == "HCHB (S288C)", NA, RM_favorBY))

#------------------------------------------------------------------------------#
# Generate hom bias combo plot ----
## Load S288C and RM LOH bounds -----
load(LOH_bounds_S288C_file)
all_LOHbounds_merge_S288C <- all_LOHbounds_merge
f_P1_S288C <- all_LOHbounds_merge_S288C %>%
  ungroup() %>%
  count(GT) %>%
  mutate(f = n/sum(n)) %>%
  filter(GT == "0/0") %>%
  pull(f)
  
load(LOH_bounds_RM_file)
all_LOHbounds_merge_RM <- all_LOHbounds_merge
f_P1_RM <- all_LOHbounds_merge_RM %>%
  ungroup() %>%
  count(GT) %>%
  mutate(f = n/sum(n)) %>%
  filter(GT == "0/0") %>%
  pull(f)

callset_lvls <- c("LOH", "Normal", "HCHB")

## Calculate LOH event biases -----
fract_bias_LOHcounts_S288C <- data.frame(reference = "S288C",
                                         Homolog = c("BY", "RM"),
                                         f = c(f_P1_S288C, 1 - f_P1_S288C),
                                         callset = "LOH",
                                         type = "S288C_LOH")

fract_bias_LOHcounts_RM <- data.frame(reference = "RM",
                                      Homolog = c("BY", "RM"),
                                      f = c(f_P1_RM, 1 - f_P1_RM),
                                      callset = "LOH",
                                      type = "RM_LOH")

## Calculate window biases and merge with above ----
fract_bias_win_S288CxRM <- rbind(win_df_tract_S288C %>% mutate(reference = "S288C"),
                                 win_df_tract_RM %>% mutate(reference = "RM")) %>%
  mutate(reference = factor(reference, levels = c("S288C", "RM"))) %>%
  group_by(reference, rejectNull_BH) %>%
  summarize(BY = sum(n_P1)/sum(nConv),
            RM = sum(n_P2)/sum(nConv)) %>%
  pivot_longer(cols = -c(rejectNull_BH, reference), names_to = "Homolog", values_to = "f") %>%
  mutate(callset = paste0(ifelse(rejectNull_BH, "HCHB", "Normal")), 
         type = paste0(reference, "_", "window"),
         Homolog = factor(Homolog, levels = c("BY", "RM"))) %>%
  select(-rejectNull_BH) %>%
  rbind(.,
        fract_bias_LOHcounts_S288C,
        fract_bias_LOHcounts_RM) %>%
  mutate(reference = factor(reference, levels = c("S288C", "RM")),
         type = factor(type, levels = c("S288C_LOH", "S288C_window", "RM_LOH", "RM_window")),
         callset = factor(callset, levels = callset_lvls)) %>%
  arrange(reference, callset, Homolog) %>%
  group_by(callset, type) %>% 
  mutate(y_min = c(0, f[1]),
         y_max = c(f[1], 1)) %>%
  group_by(reference) %>%
  mutate(x_min = c(0.05, 0.05, 1.05, 1.05, 1.55, 1.55),
         x_max = c(0.95, 0.95, 1.45, 1.45, 1.95, 1.95))

# Plot Figure 1A ----
top_labels <- data.frame(.label = rep(c("LOH", "Window"), 2), x_pos = c(0.5, 1.5), y_pos = 1.055)

fract_bias_plot_S288CxRM <- fract_bias_win_S288CxRM %>%
  ggplot() +
  geom_hline(yintercept = 0.5, color = "grey40", linewidth = 0.25) +
  # geom_col(position = "stack") +
  geom_rect(aes(xmin = x_min, xmax = x_max, ymin = y_min, ymax = y_max, fill = Homolog)) +
  geom_label(data = top_labels, aes(x = x_pos, y = y_pos, label = .label), label.size = 0, size = 5) +
  scale_fill_manual(values = allelePal[-2]) +
  scale_y_continuous(name = "Frequency of LOH events",
                     breaks = c(0, 0.5, 1)) +
  scale_x_continuous(breaks = c(0.5, 1.25, 1.75),
                     labels = c("", "normal", "HCHB")) +
  theme(text = element_text(size = 16),
        axis.text.x = element_text(vjust = 4),
        axis.title.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.text = element_text(size = 16),
        legend.position = "bottom",
        legend.box.margin = margin(0,0,0,0),
        legend.box.spacing = unit(0, "pt")) +
  facet_grid(.~reference, scales = "free_x")

fract_bias_plot_S288CxRM

## Save Figure 1A -----
scale_factor <- 1.5
ggsave(paste0("Figure_1A.pdf"), 
       plot = fract_bias_plot_S288CxRM,
       device = "pdf", 
       path = figures_dir,
       width = 4 * scale_factor, height = 4 * scale_factor, 
       units = "in")

#------------------------------------------------------------------------------#
# Het call allele bias at HCHBs ----
## Get HCHB window positions -----
sig_HCHBwins <- win_df_tract_S288C %>% 
  filter(rejectNull_BH) %>%
  select(CHROM, start, end)

load(LOH_SNPs_S288C_file)
LOH_SNPs_S288C <- LOH_SNPs
rm(LOH_SNPs)

HCHB_markers <- data.frame(NULL)
for(i in 1:nrow(sig_HCHBwins)) {
  HCHB_CHROM <- sig_HCHBwins$CHROM[i]
  HCHB_start <- sig_HCHBwins$start[i]
  HCHB_end <- sig_HCHBwins$end[i]
  win_HCHB_markers <- LOH_SNPs_S288C %>% 
    filter(CHROM == HCHB_CHROM, POS >= HCHB_start, POS <= HCHB_end) %>% 
    group_by(POSi) %>%
    summarize(P1_conv = sum(GT == "0/0"),
              P2_conv = sum(GT == "1/1"),
              nConv = sum(GT != "0/1"),
              p_binom = pbinom(ifelse(P1_conv > P2_conv, P2_conv, P1_conv), nConv, 0.5))
  HCHB_markers <- rbind(HCHB_markers, win_HCHB_markers)
}

HCHB_markers_sig <- HCHB_markers %>% filter(p_binom < 0.15)

LOH_SNPs_S288C <- LOH_SNPs_S288C %>% mutate(HCHB = POSi %in% HCHB_markers_sig$POSi)

## Plot Figure 1B -----
sitewiseAlleleBias_HCHB_plot <- LOH_SNPs_S288C %>% 
  filter(GT == "0/1") %>% 
  group_by(POSi, HCHB) %>%
  summarize(f_Alt = sum(Alt_DP_final)/sum(Sum_DP_final)) %>%
  group_by(HCHB) %>%
  reframe(DataHist(f_Alt, seq(0, 1, 1/15))) %>%
  mutate(HCHB_state = ifelse(HCHB, "HCHB", "Normal")) %>%
  ggplot(aes(mids, counts)) + 
  geom_col() +
  geom_vline(xintercept = 0.5, linewidth = 0.4, color = "grey20") +
  labs(x = "Fraction of reads supporting Alternative allele",
       y = "Number of markers") +
  facet_wrap(~HCHB_state, ncol = 1, scales = "free_y", strip.position = "right") +
  theme(text = element_text(size = 15),
        panel.grid.minor = element_blank())

sitewiseAlleleBias_HCHB_plot

## Save Figure 1B -----
scale_factor <- 1.25
ggsave("Figure_1B.pdf", 
       plot = sitewiseAlleleBias_HCHB_plot,
       device = "pdf", 
       path = figures_dir,
       width = 6, height = 6, 
       units = "in")

#------------------------------------------------------------------------------#
# dual-reference homolog bias ----
## Load dual LOH tracts -----
load(LOH_tracts_dual_file)

## Calculate dual window-specific homolog biases -----
win_df_tract_dual <- CountWindowConversions(all_LOH_tracts_dual, fdr = BH_fdr)
save(win_df_tract_dual, file = paste0(data_dir, "int/", .proj_line, "_win_homBias_dual.RData"))

## Plot S288C window homolog bias -----
max_pP <- win_df_tract_dual %>% summarize(m = max(neg_log_p)) %>% pull(m)
.ylim <- ceiling(max_pP)

win_homBias_dual_plot <- win_df_tract_dual %>% 
  CalcChromCoords(POSi_col = "POSi") %>%
  ggplot() +
  geom_rect(data = chrom_bounds_Ref[seq(1, 15, 2),],
            aes(xmin = start/1000, xmax = end/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.2, fill = c("white"), color = "grey30", linewidth = 0.1) +
  geom_rect(data = chrom_bounds_Ref[seq(2, 16, 2),],
            aes(xmin = start/1000, xmax = end/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.5, fill = c("grey90"), color = "grey30", linewidth = 0.1) +
  annotate(geom = "segment", x = -Inf, xend = Inf, y = 5, yend = 5,
           color = "grey70", linewidth = 0.25) +
  geom_segment(data = win_df_tract_dual %>% filter(rejectNull_BH), 
               aes(x = POSi/1000, xend = POSi/1000, y = 0, yend = neg_log_p),
               color = "grey50", linewidth = 0.25) +
  geom_point(aes(POSi/1000, neg_log_p, color = f_P1, shape = rejectNull_BH), size = 2, stroke = 1) +
  scale_shape_manual(name = "Significantly Biased", 
                     values = c(1, 16),
                     guide = "none") +
  scale_color_gradientn(name = "Fraction of conversions",
                        colors = allelePal_gradient,
                        values = c(0, 0.25, 0.5, 0.75, 1),
                        labels = c("100% \nRM", "", " 50% \nBY", "", "100% \nBY"),
                        guide = guide_colorbar(title.position = "top",
                                               direction = "horizontal",
                                               barwidth = unit(5, "cm"),
                                               barheight = unit(0.5, "cm"),
                                               title.vjust = 0.5,
                                               order = 1)) +
  scale_x_continuous(expand = c(0.01, 0), 
                     breaks = (chrom_bounds_Ref$start + chrom_bounds_Ref$end)/2000,
                     labels = chrom_bounds_Ref$rom_CHROM) +
  scale_y_continuous(expand = c(0, 0), 
                     limits = c(0, .ylim + 1),
                     breaks = seq(0, .ylim, 5)) +
  labs(x = "Chromosome", 
       y = bquote(-log[10]~italic("P"))) +
  theme(text = element_text(size = 16),
        panel.grid.major.y = element_line(linewidth = 0.1, color = "grey50"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(vjust = 2.5),
        # legend.position = "none",
        legend.position = "inside",
        # legend.position.inside = c(0.875, 0.825),
        legend.position.inside = c(0.875, 0.85),
        # legend.title.align = element_text(hjust = 0),
        legend.background = element_rect(color = NA, fill = alpha("white", 0.45)),
        legend.box.background = element_rect(color = NA, fill = alpha("white", 0.45)),
        legend.title = element_text(size = 12, hjust = 0.5),
        legend.text = element_text(size = 10),
        legend.box = "horizontal", 
        legend.box.just = "top",
        # legend.spacing.x = unit(0.2, "cm"),
        legend.margin = margin(0.5, 1, 0.5, 1, "lines"),
        plot.margin = unit(c(1, 0.5, 0.3, 0.3), "cm"))

win_homBias_dual_plot

## Save Figure S3 -----
scale_factor <- 1.2
ggsave(paste0("Figure_S3.pdf"), 
       plot = win_homBias_dual_plot,
       device = "pdf", 
       path = figures_dir,
       width = 8.5 * scale_factor, height = 2.5 * scale_factor, 
       units = "in")

#------------------------------------------------------------------------------#
# dualFilt homolog bias ----
## Load dual LOH tracts -----
load(LOH_tracts_dualFilt_file)

## Calculate dual window-specific homolog biases -----
win_df_tract_dualFilt <- CountWindowConversions(all_LOH_tracts_dualFilt, fdr = BH_fdr)
save(win_df_tract_dualFilt, file = paste0(data_dir, "int/", .proj_line, "_win_homBias_dualFilt.RData"))

## Plot S288C window homolog bias -----
max_pP <- win_df_tract_dualFilt %>% summarize(m = max(neg_log_p)) %>% pull(m)
.ylim <- ceiling(max_pP)

win_homBias_dualFilt_plot <- win_df_tract_dualFilt %>% 
  CalcChromCoords(POSi_col = "POSi") %>%
  ggplot() +
  geom_rect(data = chrom_bounds_Ref[seq(1, 15, 2),],
            aes(xmin = start/1000, xmax = end/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.2, fill = c("white"), color = "grey30", linewidth = 0.1) +
  geom_rect(data = chrom_bounds_Ref[seq(2, 16, 2),],
            aes(xmin = start/1000, xmax = end/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.5, fill = c("grey90"), color = "grey30", linewidth = 0.1) +
  annotate(geom = "segment", x = -Inf, xend = Inf, y = 5, yend = 5,
           color = "grey70", linewidth = 0.25) +
  geom_segment(data = win_df_tract_dualFilt %>% filter(rejectNull_BH), 
               aes(x = POSi/1000, xend = POSi/1000, y = 0, yend = neg_log_p),
               color = "grey50", linewidth = 0.25) +
  geom_point(aes(POSi/1000, neg_log_p, color = f_P1, shape = rejectNull_BH), size = 2, stroke = 1) +
  scale_shape_manual(name = "Significantly Biased", 
                     values = c(1, 16),
                     guide = "none") +
  scale_color_gradientn(name = "Fraction of conversions",
                        colors = allelePal_gradient,
                        values = c(0, 0.25, 0.5, 0.75, 1),
                        labels = c("100% \nRM", "", " 50% \nBY", "", "100% \nBY"),
                        guide = guide_colorbar(title.position = "top",
                                               direction = "horizontal",
                                               barwidth = unit(5, "cm"),
                                               barheight = unit(0.5, "cm"),
                                               title.vjust = 0.5,
                                               order = 1)) +
  scale_x_continuous(expand = c(0.01, 0), 
                     breaks = (chrom_bounds_Ref$start + chrom_bounds_Ref$end)/2000,
                     labels = chrom_bounds_Ref$rom_CHROM) +
  scale_y_continuous(expand = c(0, 0), 
                     limits = c(0, .ylim + 1),
                     breaks = seq(0, .ylim, 5)) +
  labs(x = "Chromosome", 
       y = bquote(-log[10]~italic("P"))) +
  theme(text = element_text(size = 16),
        panel.grid.major.y = element_line(linewidth = 0.1, color = "grey50"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(vjust = 2.5),
        # legend.position = "none",
        legend.position = "inside",
        # legend.position.inside = c(0.875, 0.825),
        legend.position.inside = c(0.875, 0.85),
        # legend.title.align = element_text(hjust = 0),
        legend.background = element_rect(color = NA, fill = alpha("white", 0.45)),
        legend.box.background = element_rect(color = NA, fill = alpha("white", 0.45)),
        legend.title = element_text(size = 12, hjust = 0.5),
        legend.text = element_text(size = 10),
        legend.box = "horizontal", 
        legend.box.just = "top",
        # legend.spacing.x = unit(0.2, "cm"),
        legend.margin = margin(0.5, 1, 0.5, 1, "lines"),
        plot.margin = unit(c(1, 0.5, 0.3, 0.3), "cm"))

win_homBias_dualFilt_plot

## Save Figure 3B -----
scale_factor <- 1.2
ggsave(paste0("Figure_3B.pdf"), 
       plot = win_homBias_dualFilt_plot,
       device = "pdf", 
       path = figures_dir,
       width = 8.5 * scale_factor, height = 2.5 * scale_factor, 
       units = "in")

