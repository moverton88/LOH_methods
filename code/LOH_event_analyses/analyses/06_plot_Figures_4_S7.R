library(ggpattern)
library(ggExtra)

# Load data -----

allStudies_dir <- gsub(proj_id, "allStudies", proj_dir)
ini_script <- paste0(allStudies_dir, "code/01_initialize_allStudies.R")

source(ini_script)

load(BPrates_byClone_Rep_file)
load(BPrates_byClone_Rev_file)
load(BPrates_byHybrid_Rep_file)
load(BPrates_byHybrid_Rev_file)

load(LOHrates_byClone_Rep_file)
load(LOHrates_byClone_Rev_file)
load(LOHrates_byHybrid_Rep_file)
load(LOHrates_byHybrid_Rev_file)

load(BPrates_IvT_byClone_Rep_file)
load(BPrates_IvT_byClone_Rev_file)
load(BPrates_IvT_byHybrid_Rep_file)
load(BPrates_IvT_byHybrid_Rev_file)

load(LOHrates_IvT_byClone_Rep_file)
load(LOHrates_IvT_byClone_Rev_file)
load(LOHrates_IvT_byHybrid_Rep_file)
load(LOHrates_IvT_byHybrid_Rev_file)

load(LOHlengths_crct_IvT_hist_Rep_file)
load(LOHlengths_crct_IvT_hist_Rev_file)

stat_bar_color <- "dodgerblue2"
min_bin_n <- 0
window_bp <- 5E4

# Prepare data -----
BPrates_byClone <- rbind(BPrates_byClone_Rep[, 1:9],
                          BPrates_byClone_Rev[, 1:9]) %>%
  filter(hybrid == "BYxRM")

BPrates_byHybrid <- rbind(BPrates_byHybrid_Rep[, 1:10],
                          BPrates_byHybrid_Rev[, 1:10]) %>%
  filter(hybrid == "BYxRM")

#------------------------------------------------------------------------------#
# Event rates Rep vs Rev -----
## Permutation test of mean rates byHybrid -----
overall_BPrates_permMean <- BPrates_byClone %>%
  perm_test(., cat_var = "dataset", response_var = "event_per_gnm_crct", 
                           test_stat = mean, n_perms = 10000) %>%
  mutate(sig = ifelse(p_value == 0, "p < 0.0001", paste0("p = ", p_value)))

# Plot difference in event rates byClone -----
paired_BPrates_crct_plot <- BPrates_byClone %>%
  mutate(dataset = factor(dataset),
         log_per_gnm = log10(event_per_gnm_crct),
         x_jit = as.numeric(dataset) + runif(n(), min = -0.15, max = 0.15),
         x_box = (as.numeric(dataset) - 1) * 2 + 0.5,
         x_vi = (as.numeric(dataset) - 1) * 4 - 0) %>%
  ggplot(aes(y = log_per_gnm)) +
  annotate(geom = "rect",
           xmin = 1.5, xmax = Inf,
           ymin = -Inf, ymax = Inf, color = NA, fill = "grey70", alpha = 0.15) +
  geom_point(aes(x = x_jit, group = ID, fill = dataset),
             alpha = 0.5, shape = 21, size = 2) +
  geom_line(aes(x = x_jit, group = ID), linewidth = 0.05, color = "grey20") +
  geom_errorbar(data = BPrates_byHybrid, 
                aes(x = c(1, 2), y = log10(event_per_gnm_crct), 
                    ymin = log10(event_per_gnm_crct),
                    ymax = log10(event_per_gnm_crct)),
                width = 0.5, linewidth = 2.5, color = "white") +
  geom_errorbar(data = BPrates_byHybrid, 
                aes(x = c(1, 2), y = log10(event_per_gnm_crct), 
                    ymin = log10(event_per_gnm_crct),
                    ymax = log10(event_per_gnm_crct)),
                width = 0.5, linewidth = 2, color = stat_bar_color) +
  geom_bracket(data = overall_BPrates_permMean,
               aes(xmin = 1, xmax = 2, y.position = -0.675, label = sig),
               tip.length = 0.01, label.size = 4, vjust = 0) +
  geom_text(data = data.frame(xpos = c(1, 2), ypos = -0.5, dataset = c("Standard", "Revised")),
            aes(xpos, ypos, label = dataset), size = 5.5, color = stat_bar_color) +
  scale_y_continuous(breaks = c(-3, -2, -1),
                     limits = c(-3, -0.5),
                     labels = function(x) {scientific_10(10^x)},
                     name = bquote(~genome^{"-1"} ~generation^{"-1"})) +
  scale_x_continuous(breaks = c(1, 2), limits = c(0.5, 2.5),
                     position = "top") +
  scale_fill_manual(values = c("grey50", "dodgerblue")) +
  labs(title = "LOH event rate",
       subtitle = bquote(~genome^{"-1"} ~generation^{"-1"})) +
  theme(legend.position = "none",
        text = element_text(size = 16),
        plot.title = element_text(size = 18, color = "black", vjust = -3.5),
        plot.subtitle = element_text(size = 14, color = "black", vjust = -3.5),
        # plot.margin = margin(-2, 0, 0, 0),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        # axis.text.x = element_text(size = 18, vjust = -10, color = "black"),
        # axis.text.x = element_text(size = 14),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())

paired_BPrates_crct_plot

BPrates_crct_RepVsRev_ggplot_file <- paste0(figure_objects_dir, "BPrates_crct_RepVsRev_paired_ggplot.RData")
save(paired_BPrates_crct_plot, file = BPrates_crct_RepVsRev_ggplot_file)

ggsave("BPrates_crct_RepVsRev_paired_plot.pdf", 
       plot = paired_BPrates_crct_plot,
       device = "pdf", path = figures_dir,
       width = 6, height = 8, 
       units = "in")

#------------------------------------------------------------------------------#
# Conversion rates Rep vs Rev -----
conv_cols_byClone <- c("ID", "conv_length", "f_Conv", "per_bp_rate", "hybrid", "proj_line", "dataset")

LOHrates_byClone <- rbind(LOHrates_byClone_Rep %>% select(all_of(conv_cols_byClone)),
                          LOHrates_byClone_Rev %>% select(all_of(conv_cols_byClone))) %>%
  filter(hybrid == "BYxRM")

conv_cols_byHybrid <- c("f_Conv", "per_bp_mean", "per_bp_se", "hybrid", "proj_line", "dataset")

LOHrates_byHybrid <- rbind(LOHrates_byHybrid_Rep %>% select(all_of(conv_cols_byHybrid)),
                           LOHrates_byHybrid_Rev %>% select(all_of(conv_cols_byHybrid))) %>%
  filter(hybrid == "BYxRM")

#### Permutation test of mean rates byHybrid -----
overall_LOHrates_permMean <- LOHrates_byClone %>%
  perm_test(., cat_var = "dataset", response_var = "per_bp_rate", 
            test_stat = mean, n_perms = 10000) %>%
  mutate(sig = ifelse(p_value == 0, "p < 0.0001", paste0("p = ", p_value)))

### Plot difference in conversion rates byClone -----
paired_LOHrates_crct_plot <- LOHrates_byClone %>%
  mutate(dataset = factor(dataset),
         log_per_bp_rate = log10(per_bp_rate),
         x_jit = as.numeric(dataset) + runif(n(), min = -0.15, max = 0.15),
         x_box = (as.numeric(dataset) - 1) * 2 + 0.5,
         x_vi = (as.numeric(dataset) - 1) * 4 - 0) %>%
  ggplot(aes(y = log_per_bp_rate)) +
  annotate(geom = "rect",
           xmin = 1.5, xmax = Inf,
           ymin = -Inf, ymax = Inf, color = NA, fill = "grey70", alpha = 0.15) +
  geom_point(aes(x = x_jit, group = ID, fill = dataset),
             alpha = 0.5, shape = 21, size = 2) +
  geom_line(aes(x = x_jit, group = ID), linewidth = 0.05, color = "grey20") +
  geom_errorbar(data = LOHrates_byHybrid, 
                aes(x = c(1, 2), y = log10(per_bp_mean), 
                    ymin = log10(per_bp_mean),
                    ymax = log10(per_bp_mean)),
                width = 0.5, linewidth = 2.5, color = "white") +
  geom_errorbar(data = LOHrates_byHybrid, 
                aes(x = c(1, 2), y = log10(per_bp_mean), 
                    ymin = log10(per_bp_mean),
                    ymax = log10(per_bp_mean)),
                width = 0.5, linewidth = 2, color = stat_bar_color) +
  geom_text(data = data.frame(xpos = c(1, 2), ypos = -3.3, dataset = c("Standard", "Revised")),
            aes(xpos, ypos, label = dataset), size = 5.5, color = stat_bar_color) +
  scale_y_continuous(breaks = seq(-7, -4, 1),
                     limits = c(-7, -3.3),
                     labels = function(x) {scientific_10(10^x)},
                     name = bquote(~base~pair^{"-1"} ~generation^{"-1"})) +
  scale_x_continuous(breaks = c(1, 2), limits = c(0.5, 2.5),
                     position = "top") +
  scale_fill_manual(values = c("grey50", "dodgerblue")) +
  labs(title = "LOH conversion rate",
       subtitle = bquote(~bp^{"-1"} ~generation^{"-1"})) +
  labs(title = "LOH conversion rate") +
  theme(legend.position = "none",
        text = element_text(size = 16),
        plot.title = element_text(size = 17, color = "black", vjust = -3),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        # axis.text.x = element_text(size = 18, color = "black"),
        panel.spacing = unit(5, "mm"),
        # panel.background = element_rect(color = "grey80", linewidth = 0.25),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())

paired_LOHrates_crct_plot

LOHrates_crct_RepVsRev_ggplot_file <- paste0(figure_objects_dir, "LOHrates_crct_RepVsRev_ggplot.RData")
save(paired_LOHrates_crct_plot, file = LOHrates_crct_RepVsRev_ggplot_file)

ggsave("LOHrates_crct_RepVsRev_plot.pdf", 
       plot = paired_LOHrates_plot,
       device = "pdf", path = figures_dir,
       width = 6, height = 8, 
       units = "in")

#------------------------------------------------------------------------------#
# Plot fraction of events IvT -----
BPrates_IvT_byHybrid <- rbind(BPrates_IvT_byHybrid_Rep, 
                              BPrates_IvT_byHybrid_Rev) %>%
  filter(hybrid == "BYxRM") 

# BPrates_IvT_byHybrid <- BPrates_IvT_byHybrid %>%
#   mutate(n_LOH_crct = n_LOH_crct / 
#            (1 - ifelse(!isTerm, ifelse(dataset == "Reported", mean_term_Conv_Rep, mean_term_Conv_Rev), 0)))

LOHrates_IvT_byHybrid <- rbind(LOHrates_IvT_byHybrid_Rep, 
                               LOHrates_IvT_byHybrid_Rev) %>%
  filter(hybrid == "BYxRM")

f_BP_IvT_byHybrid <- BPrates_IvT_byHybrid %>%
  group_by(dataset) %>%
  mutate(f = n_LOH/sum(n_LOH),
         f_crct = n_LOH_crct/sum(n_LOH_crct),
         ypos = (cumsum(f) - f / 2),
         ypos_crct = (cumsum(f_crct) - f_crct / 2))

### Plot fraction of converted bases IvT -----
f_LOH_IvT_byHybrid <- LOHrates_IvT_byHybrid %>%
  group_by(dataset) %>%
  mutate(f = f_Conv/sum(f_Conv),
         f_crct = f_Conv/sum(f_Conv)) %>%
  # arrange(f) %>%
  mutate(ypos = (cumsum(f) - f / 2))

f_combo_IvT_byHybrid <- rbind(f_BP_IvT_byHybrid %>% select(dataset, isTerm, f_crct) %>%
        mutate(rate_type = "% LOH events"),
      f_LOH_IvT_byHybrid %>% select(dataset, isTerm, f_crct) %>%
        mutate(rate_type = "% Sites converted")) %>%
  ungroup() %>%
  mutate(labx = c(1.1, 1.1, 1.1, 1.05, 1.1, 1.05, 1.25, 1.05),
         # labx = c(2.1, 1.9, 2.1, 1.9, 2.1, 1.9, 2.1, 1.9),
         laby = c(0.4, 0.965, 0.35, 0.9, 0.15, 0.65, 0.1, 0.65))

fract_IvT_Rep_plot <- f_combo_IvT_byHybrid %>%
  filter(dataset == "Reported") %>%
  ggplot(aes(x = 1, y = f_crct)) +
  geom_bar(aes(fill = !isTerm), stat = "identity", width = 1, color = "white") +
  geom_text(aes(x = labx, y = laby, 
                label = paste0(round(f_crct, 3) * 100, "%")), size = 5, color = "white") +
  scale_x_continuous(expand = c(0, 0)) +
  coord_polar("y", start = 0) +
  scale_color_manual(guide = "none",
                     values = c("grey60", "grey20")) +
  scale_fill_manual(labels = c("Terminal", "Interstitial"),
                    values = c("grey60", "grey20")) +
  guides(fill = guide_legend(override.aes = list(size = 1))) +
  facet_wrap(~rate_type, ncol = 1) +
  labs(title = "Standard") +
  theme(plot.title = element_text(size = 18, vjust = -5, hjust = 0.5),
    legend.position = "none",
        strip.text = element_text(size = 14, hjust = 0, vjust = -5),
        strip.clip = "off",
        panel.grid = element_blank(),
        panel.spacing.x = unit(0, "lines"),
        panel.spacing.y = unit(-2, "lines"),
        plot.margin = unit(c(-0, -3, -1, -5), "line"),
        axis.title = element_blank(),
        axis.text = element_blank())

fract_IvT_Rep_plot

fract_IvT_Rev_plot <- f_combo_IvT_byHybrid %>%
  filter(dataset == "Revised") %>%
  ggplot(aes(x = 1, y = f_crct)) +
  geom_bar(aes(fill = !isTerm), stat = "identity", width = 1, color = "white") +
  # geom_text(aes(x = labx, y = laby, 
  #               label = paste0(round(f_crct, 3) * 100, "%"), color = !isTerm), size = 4.5) +
  geom_text(aes(x = labx, y = laby, 
                label = paste0(round(f_crct, 3) * 100, "%")), size = 5, color = "white") +
  scale_x_continuous(expand = c(0, 0)) +
  coord_polar("y", start = 0) +
  scale_color_manual(guide = "none",
                     values = c("dodgerblue", "dodgerblue4")) +
  scale_fill_manual(labels = c("Terminal", "Interstitial"),
                    values = c("dodgerblue", "dodgerblue4")) +
  guides(fill = guide_legend(override.aes = list(size = 1))) +
  facet_wrap(~rate_type, ncol = 1) +
  labs(title = "Revised") +
  theme(plot.title = element_text(size = 18, vjust = -5, hjust = 0.5),
        legend.position = "inside",
        legend.position.inside = c(0.77, 0.0),
        legend.title = element_blank(),
        legend.text = element_text(size = 12),
        strip.text = element_text(size = 14, hjust = 0, vjust = -5, color = "transparent"),
        strip.clip = "off",
        panel.grid = element_blank(),
        panel.spacing.x = unit(0, "lines"),
        panel.spacing.y = unit(-2, "lines"),
        plot.margin = unit(c(-0, -5, -1, -3), "line"),
        axis.title = element_blank(),
        axis.text = element_blank())

fract_IvT_Rev_plot

fract_IvT_Rep_plot | fract_IvT_Rev_plot

#------------------------------------------------------------------------------#
# Plot LOH length histograms -----
# n_markers_Rep <- 40485
# n_markers_Rev <- 37716

load(LOHlengths_crct_IvT_hist_Rep_file)
load(LOHlengths_crct_IvT_hist_Rev_file)

p_detect_IvT_Rep <- LOHlengths_crct_IvT_Rep %>%
  filter(hybrid == "BYxRM") %>%
  mutate(n_undetect = round(n_crct) - n,
         dataset = "Reported")

p_detect_IvT_Rev <- LOHlengths_crct_IvT_Rev %>%
  filter(hybrid == "BYxRM") %>%
  mutate(n_undetect = round(n_crct) - n,
         dataset = "Revised")

LOHlengths_crct_IvT_hist <- rbind(p_detect_IvT_Rep,
                                  p_detect_IvT_Rev) %>%
  ungroup() %>%
  mutate(Line = L,
         proj_line = .proj_line,
         hybrid = .hybrid)

len_limits <- LOHlengths_crct_IvT_hist %>% 
  group_by(isTerm) %>% 
  summarize(len_min = min(mids),
            len_max = max(mids))

LOHlengths_stats_Rep <- LOHbounds_Rep %>%
  filter(hybrid == "BYxRM") %>%
  group_by(isTerm) %>%
  summarize(m = median(est_length),
            iqr = IQR(est_length),
            iqr_lo = quantile(est_length, 0.25),
            iqr_hi = quantile(est_length, 0.75)) %>%
  mutate(dataset = "Reported")

LOHlengths_stats_Rev <- LOHbounds_Rev %>%
  filter(hybrid == "BYxRM") %>%
  group_by(isTerm) %>%
  summarize(m = median(est_length),
            iqr = IQR(est_length),
            iqr_lo = quantile(est_length, 0.25),
            iqr_hi = quantile(est_length, 0.75)) %>%
  mutate(dataset = "Revised")

LOHlengths_stats_RepVsRev <- rbind(LOHlengths_stats_Rep, LOHlengths_stats_Rev) %>%
  mutate(dataset = factor(dataset),
         type = factor(ifelse(isTerm, "Terminal", "Interstitial"), c("Interstitial", "Terminal")),
         # ypos = c(2500, 210, 2625, 220),
         ypos = c(480, 220, 500, 235),
         # ypos = c(0.33, 0.42, 0.35, 0.445)
  )

### Plot corrected LOH lengths RepVsRev histogram ----
LOHbounds_crct_Rep <- LOHlengths_crct_IvT_hist %>%
  filter(dataset == "Reported", !isTerm) %>%
  reframe(AddUndetectedLOHbounds(., LOHbounds_Rep %>%
                                   filter(hybrid == "BYxRM"))) %>%
  mutate(dataset = "Reported")

LOHbounds_crct_Rev <- LOHlengths_crct_IvT_hist %>%
  filter(dataset == "Revised", !isTerm) %>%
  reframe(AddUndetectedLOHbounds(., LOHbounds_Rev %>%
                                   filter(hybrid == "BYxRM"))) %>%
  mutate(dataset = "Revised")
  
LOHlengths_crct_stats_Rep <- LOHbounds_crct_Rep %>%
  group_by(isTerm) %>%
  summarize(m = median(est_length),
            iqr = IQR(est_length),
            iqr_lo = quantile(est_length, 0.25),
            iqr_hi = quantile(est_length, 0.75)) %>%
  mutate(dataset = "Reported")

LOHlengths_crct_stats_Rev <- LOHbounds_crct_Rev %>%
  group_by(isTerm) %>%
  summarize(m = median(est_length),
            iqr = IQR(est_length),
            iqr_lo = quantile(est_length, 0.25),
            iqr_hi = quantile(est_length, 0.75)) %>%
  mutate(dataset = "Revised")

LOHlengths_crct_stats_RepVsRev <- rbind(LOHlengths_crct_stats_Rep, LOHlengths_crct_stats_Rev) %>%
  mutate(dataset = factor(dataset),
         type = factor(ifelse(isTerm, "Terminal", "Interstitial"), c("Interstitial", "Terminal")),
         # ypos = c(2500, 210, 2625, 220),
         ypos = c(480, 220, 500, 235),
         # ypos = c(0.33, 0.42, 0.35, 0.445)
         )

iLOHlengths_crct_RepVsRev_perm_median <- rbind(LOHbounds_crct_Rep, LOHbounds_crct_Rev) %>%
  filter(!isTerm) %>%
  perm_test(., cat_var = "dataset", response_var = "est_length", test_stat = median)

bar_breaks <- data.frame(.x = seq(4/3, 7/3, 1/3) - 1/5.5,
                         .xend = seq(4/3, 7/3, 1/3) + 1/30,
                         .y = 430, .yend = 450, 
                         type = "Interstitial", dataset = "Reported")

bar_breaks_rect <- data.frame(.x = seq(4/3, 7/3, 1/3) - 1/5.5,
                         .xend = seq(4/3, 7/3, 1/3) + 1/30,
                         .y = 440, .yend = 460, 
                         type = "Interstitial", dataset = "Reported")

Length_hist_RepVsRev_crct_plot <- LOHlengths_crct_IvT_hist %>%
  mutate(counts = ifelse(n_crct == 0, NA, n_crct),
         dataset = factor(dataset, c("Reported", "Revised")),
         x_pos = mids + (as.numeric(dataset) - 1.5) * bin_width/2.2,
         type = factor(ifelse(isTerm, "Terminal", "Interstitial"), c("Interstitial", "Terminal"))) %>%
  mutate(counts = ifelse(counts > 450, 450, counts)) %>%
  ggplot(aes(x = x_pos, y = counts, fill = dataset)) + 
  geom_hline(yintercept = 0, color = "grey20", linewidth = 0.2) +
  geom_col(width = bin_width * 0.45,
           color = "grey30", linewidth = 0.2) + 
  geom_col(aes(alpha = isTerm), width = bin_width * 0.45,
           fill = "white") + 
  geom_segment(data = bar_breaks_rect, 
               aes(x = .x, xend = .xend, y = .y, yend = .yend), 
               color = "white", linewidth = 3.5, show.legend = F) +
  geom_segment(data = bar_breaks, 
             aes(x = .x, xend = .xend, y = .y, yend = .yend), 
             color = "black", linewidth = 0.5, show.legend = F) +
  geom_point(data = LOHlengths_crct_stats_RepVsRev,
             aes(x = log10(m), y = c(-40, -15, -40, -15)), 
             shape = 2, size = 1, color = "transparent", show.legend = F) +
  geom_point(data = LOHlengths_crct_stats_RepVsRev,
             aes(x = log10(m), y = c(-20, -8, -20, -8), fill = dataset), 
             shape = 24, size = 5, show.legend = F) +
  scale_fill_manual(values = c("grey40", "dodgerblue3"),
                    name = NULL, drop = F,
                    labels = c("Standard", "Revised")) +
  scale_alpha_manual(values = c(0, 0.3), guide = "none") +
  scale_x_continuous(name = "LOH length (bp)",
                     limits = c(len_limits$len_min[1] - bin_width, 
                                len_limits$len_max[1] + bin_width),
                     breaks = seq(0, 7, 1), 
                     labels = function(x) scientific_10(10^x)) +
  scale_y_continuous(breaks = seq(0, 400, 100), expand = c(0.01, 0)) +
  labs(y = "Number of LOH events") +
  facet_wrap(type~., ncol = 1, scales = "free_y") +
  theme(legend.position = "inside",
        legend.position.inside = c(0.2, 0.38),
        legend.justification = "right",
        legend.margin = margin(0, 0, 0, 0, "line"),
        legend.spacing = unit(0, "line"),
        legend.background = element_rect(color = "white", fill = "white"),
        legend.key = element_rect(color = "grey30"),
        text = element_text(size = 16),
        axis.title.x = element_text(vjust = 0),
        axis.text.x = element_text(angle = 0, vjust = 1),
        axis.ticks.x = element_line(color = "grey90"),
        axis.title.y = element_text(vjust = 0),
        # axis.ticks.length.x = unit(5, "pt"),
        strip.text = element_text(hjust = 0, size = 16),
        # panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank())

Length_hist_RepVsRev_crct_plot

Length_hist_RepVsRev_inset_plot <- LOHlengths_crct_IvT_hist %>% 
  mutate(counts = ifelse(n_crct == 0, NA, n_crct),
         dataset = factor(dataset, c("Reported", "Revised")),
         x_pos = mids + (as.numeric(dataset) - 1.5) * bin_width/2.2,
         type = factor(ifelse(isTerm, "Terminal", "Interstitial"), c("Interstitial", "Terminal"))) %>%
  filter(!isTerm) %>%
  ggplot(aes(x = x_pos, y = counts, fill = dataset)) + 
  geom_hline(yintercept = 0, color = "grey20", linewidth = 0.2) +
  geom_col(position = "stack",
           width = bin_width * 0.45,
           color = "grey30", linewidth = 0.2) + 
  geom_point(data = LOHlengths_crct_stats_RepVsRev %>% filter(!isTerm),
             aes(x = log10(m), y = c(-70, -70)), 
             shape = 2, size = 1, color = "transparent", show.legend = F) +
  geom_point(data = LOHlengths_crct_stats_RepVsRev %>% filter(!isTerm),
             aes(x = log10(m), y = c(-50, -50), fill = dataset), 
             shape = 24, size = 2, show.legend = F) +
  scale_fill_manual(values = c("grey40", "dodgerblue3"),
                    name = NULL, drop = F,
                    labels = c("Standard", "Revised")) +
  scale_x_continuous(name = "LOH length (bp)",
                     limits = c(len_limits$len_min[1] - bin_width, 
                                len_limits$len_max[1] + bin_width),
                     breaks = seq(0, 7, 1), 
                     labels = function(x) scientific_10(10^x),
                     expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(0, 2500, 500), expand = c(0, 0)) +
  labs(y = "Number of LOH events") +
  # facet_wrap(type~., ncol = 1, scales = "free_y") +
  theme(legend.position = "none",
        text = element_text(size = 16),
        axis.title = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1),
        strip.text = element_text(hjust = 0, size = 15),
        axis.ticks.x = element_line(color = "grey90"),
        # panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank())

Length_hist_RepVsRev_inset_plot

#------------------------------------------------------------------------------#
# Distribution of local LOH rates -----
window_bp <- 50000
load(GT_bounds_file_Rep)
all_GT_bounds_Rep <- all_GT_bounds %>% mutate(dataset = "Reported")

load(GT_bounds_file_Rev)
all_GT_bounds_Rev <- all_GT_bounds %>% mutate(dataset = "Revised")

all_LOHrates_SW50k_Rep <- all_GT_bounds_Rep %>%
  LOHrateSW(by_GT = F, win = window_bp, slide_dist = window_bp, telo_exclude = 2500)

mean_LOHrates50k_Rep <- all_LOHrates_SW50k_Rep %>% 
  mutate(Line = "all") %>%
  mutate(LOH_rate = LOH_rate * window_bp, POSi = start_POSi, POS = start_POS) %>%
  rateMeans_xFactor(per_gen = T, gens = (n_gens * g_length_eff), min_prop_valid = 0) %>%
  mutate(per_bp_rate = rate,
         per_bp_se = std_err,
         plot_POS = (start_POS + end_POS) / 2,
         dataset = "Reported")

all_LOHrates_SW50k_Rev <- all_GT_bounds_Rev %>%
  LOHrateSW(by_GT = F, win = window_bp, slide_dist = window_bp, telo_exclude = 2500)

mean_LOHrates50k_Rev <- all_LOHrates_SW50k_Rev %>% 
  mutate(Line = "all") %>%
  mutate(LOH_rate = LOH_rate * window_bp, POSi = start_POSi, POS = start_POS) %>%
  rateMeans_xFactor(per_gen = T, gens = (n_gens * g_length_eff), min_prop_valid = 0) %>%
  mutate(per_bp_rate = rate,
         per_bp_se = std_err,
         plot_POS = (start_POS + end_POS) / 2,
         dataset = "Revised")

## Genomic BP rates ----
BPrates_mean_SW50_Rep <- LOHbounds_Rep %>%
  filter(hybrid == "BYxRM") %>%
  # filter(!isTerm) %>%
  GetGenomeMeanBPrates(., .telo_exclude = telo_length) %>% 
  mutate(plot_POS = (start_POS + end_POS)/2,
         dataset = "Reported")

BPrates_mean_SW50_Rev <- LOHbounds_Rev %>%
  filter(hybrid == "BYxRM") %>%
  # filter(!isTerm) %>%
  GetGenomeMeanBPrates(., .telo_exclude = telo_length) %>% 
  mutate(plot_POS = (start_POS + end_POS)/2,
         dataset = "Revised")

## Plot genomic distribution of all LOH events RepVsRev -----
BPrates_genome_all_plot <- rbind(BPrates_mean_SW50_Rep, BPrates_mean_SW50_Rev) %>%
  ggplot() + 
  geom_rect(data = chrom_arms,
            aes(xmin = 0, xmax = (abs(arm_1_cent) + arm_2_cent)/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.2, fill = "white", color = "grey70") +
  geom_vline(data = chrom_arms,
             aes(xintercept = abs(arm_1_cent)/1000), 
             linewidth = 0.5, color = "orange2") +
  geom_rect(aes(xmin = start_POS/1000, xmax = end_POS/1000,
                ymin = per_bp_lo, ymax = per_bp_up, fill = dataset),
            linewidth = 0, alpha = 0.2) +
  geom_segment(aes(x = start_POS/1000, xend = end_POS/1000, 
                   y = per_bp_rate, yend = per_bp_rate, color = dataset),
               linewidth = 0.5) +
  geom_step(aes(x = start_POS/1000, y = per_bp_rate, color = dataset),
            linewidth = 0.25) +
  scale_x_continuous(expand = expansion(0, 0)) +
  scale_y_continuous(labels = function(x) {scientific_10(x, digit = 2)}) +
  scale_color_manual(values = c("grey20", "dodgerblue2"), labels = c("Standard", "Revised")) +
  scale_fill_manual(values = c("grey20", "dodgerblue2"), labels = c("Standard", "Revised")) +
  labs(x = "Chromosome position (kbp)", y = bquote("LOH event rate ("*~bp^{"-1"} ~gen^{"-1"}*') ')) +
  facet_wrap(~rom_CHROM, ncol = 4, strip.position = "top", scales = "free_x") +
  theme(text = element_text(size = 16),
        axis.ticks.x = element_line(color = "grey20", linewidth = 0.2),
        panel.grid.major.x = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(color = "grey40", linewidth = 0.1),
        legend.position = "inside",
        legend.position.inside = c(0.9, 0.95),
        legend.background = element_rect(fill = "white", color = "white"),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        plot.margin = margin(c(6, 20, 6, 6), unit = "pt")) 

BPrates_genome_all_plot

#------------------------------------------------------------------------------#
# Assemble Figure 4 plots -----
layout <- "AABBCCCCCCCC
           AABBCCCCCCCC
           AABBCCCCCCCC
           AABBCCCCCCCC
           DDDDEEEEEEEE
           DDDDEEEEEEEE
           DDDDEEEEEEEE
           DDDDEEEEEEEE"

fract_IvT_plot <- (fract_IvT_Rep_plot | fract_IvT_Rev_plot)

Figure_4_combo <- (paired_BPrates_crct_plot + paired_LOHrates_crct_plot +
                     (Length_hist_RepVsRev_crct_plot + 
                        inset_element(Length_hist_RepVsRev_inset_plot, 0.625, 0.65, 1, 1)) +
                     fract_IvT_plot + 
                     # plot_spacer() +
                     BPrates_genome_all_plot) +
  plot_layout(design = layout)

Figure_4_combo

scale_fctr <- 2.35
ggsave("Figure_4_combo_v6.pdf", 
       plot = Figure_4_combo,
       device = "pdf", path = figures_dir,
       width = 18 * scale_fctr, height = 15 * scale_fctr, 
       units = "cm")

#------------------------------------------------------------------------------#
# Plot Figure S7 -----
# Compare number of markers supporting LOH events
bin_width <- 1/3
bin_max <- 10/3
min_bin_n <- 0

## LOH length bins for survival bias correction -----
log_bins_markers <- seq(-bin_width/2, bin_max + bin_width/2, bin_width)

proj_id <- "Overton"
proj_dir <- paste0(base_dir, "experiments/" proj_id, "/")
ini_script <- paste0(proj_dir, "code/01_initialize.R")

source(ini_script)

## Load data -----
load(LOHbounds_Rep_file)
all_LOHbounds_merge_Rep <- all_LOHbounds_merge %>%
  mutate(dataset = "Reported")

load(LOHbounds_Rev_file)
all_LOHbounds_merge_Rev <- all_LOHbounds_merge %>%
  mutate(dataset = "Revised")

all_LOHbounds_merge <- rbind(all_LOHbounds_merge_Rep, 
                             all_LOHbounds_merge_Rev)

LOHlengths_RepVsRev <- all_LOHbounds_merge %>%
  group_by(dataset, isTerm) %>%
  reframe(DataHist(log10(length), log_bins_markers)) %>%
  mutate(dataset = factor(dataset, c("Reported", "Revised")),
         x_pos = mids + (as.numeric(dataset) - 1.5) * bin_width/2.2,
         type = factor(ifelse(isTerm, "Terminal", "Interstitial"), 
                       c("Interstitial", "Terminal")))

.x_lim <- log10(max(all_LOHbounds_merge$length)) * 1.025

# Plot Figure S7 -----
LOHlengths_RepVsRev_plot <- LOHlengths_RepVsRev %>%
ggplot(aes(x = x_pos, y = counts, fill = dataset)) + 
  geom_hline(yintercept = 0, color = "grey20", linewidth = 0.2) +
  geom_col(width = bin_width * 0.45,
           color = "grey30", linewidth = 0.2) + 
  geom_col(aes(alpha = isTerm), width = bin_width * 0.45,
           fill = "white") + 
  scale_fill_manual(values = c("grey40", "dodgerblue3"),
                    name = NULL, drop = F,
                    labels = c("Standard", "Revised")) +
  scale_alpha_manual(values = c(0, 0.3), guide = "none") +
  scale_x_continuous(breaks = seq(0, .x_lim, 1), 
                     labels = function(x) scientific_10(10^x)) +
  # scale_y_continuous(breaks = seq(0, 400, 100), expand = c(0.01, 0)) +
  labs(x = "Number of markers",
       y = "Number of LOH events") +
  facet_wrap(type~., ncol = 1, scales = "free_y") +
  theme(legend.position = "inside",
        legend.position.inside = c(0.85, 0.85),
        legend.justification = "right",
        legend.margin = margin(0, 0, 0, 0, "line"),
        legend.spacing = unit(0, "line"),
        legend.background = element_rect(color = "white", fill = "white"),
        legend.key = element_rect(color = "grey30"),
        text = element_text(size = 16),
        axis.title.x = element_text(vjust = 0),
        axis.text.x = element_text(angle = 0, vjust = 1),
        axis.ticks.x = element_line(color = "grey90"),
        axis.title.y = element_text(vjust = 0),
        # axis.ticks.length.x = unit(5, "pt"),
        strip.text = element_text(hjust = 0, size = 16),
        # panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank())

ggsave("Figure_S7.pdf", 
       plot = Figure_4_combo,
       device = "pdf", path = figures_dir,
       width = 18 * scale_fctr, height = 15 * scale_fctr, 
       units = "cm")

