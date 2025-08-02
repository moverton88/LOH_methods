# Script start ################################################################

# Input parameters ############################################################
# ref_type <- "dualFilt"
plot_frmt <- "pdf"

# Rates obtained from either study text or calculated from provided data
reported_rates <- c(0.0263, # Overton
                    0.0471, # Pankajam
                    0.00344, # Sui
                    0.004415, 0.04728, 0.01983, 0.2333, 0.1758, 0.01854, 0.03151, 0.04873, 0.05757) # Dutta

# Directories and studies #####################################################
base_dir <- "~/SK_Lab/PhD_Projects/LOH_methods/"
all_data_dir <- paste0(base_dir, "allStudies/data/int/")

study <- c("Overton_etal_2022", "Pankajam_etal_2020", "Sui_etal_2020",  "Dutta_etal_2021")
study_id <- gsub("*_etal_202[0-4]", "", study)

## Input filenames -------
hybrid_order_file <- paste0(all_data_dir, glue("hybrid_order.RData"))
# LOHlengths_crct_IvT_hist_Rev_file <- paste0(all_data_dir, glue("LOHlengths_crct_IvT_hist_Rev.RData"))

## Output filenames -------
figures_dir_allStudies <- paste0(base_dir, "paper/figures/")

# Load libraries and base info ################################################
proj_name <- study[1]
proj_id <- study_id[1]
proj_dir <- paste0(base_dir, proj_name, "/")
ini_script <- paste0(proj_dir, "code/01_initialize.R")

source(ini_script)

# Load datasets ###############################################################
hybrid_order_file <- paste0(all_data_dir, "hybrid_order.RData")

BPrates_byHybrid_Rep_file <- paste0(all_data_dir, "BPrates_byHybrid_Rep.RData")
BPrates_byClone_Rev_file <- paste0(all_data_dir, "BPrates_byClone_Rev.RData")
BPrates_byHybrid_Rev_file <- paste0(all_data_dir, "BPrates_byHybrid_Rev.RData")

LOHrates_byHybrid_Rep_file <- paste0(all_data_dir, "LOHrates_byHybrid_Rep.RData")
LOHrates_byClone_Rev_file <- paste0(all_data_dir, "LOHrates_byClone_Rev.RData")
LOHrates_byHybrid_Rev_file <- paste0(all_data_dir, "LOHrates_byHybrid_Rev.RData")

load(hybrid_order_file)             # hybrid_order
# load(BPrates_byClone_Rep_file)    # BPrates_byClone_Rep
load(BPrates_byHybrid_Rep_file)     # BPrates_byHybrid_Rep
load(BPrates_byClone_Rev_file)      # BPrates_byClone_Rev
load(BPrates_byHybrid_Rev_file)     # BPrates_byHybrid_Rev
load(LOHrates_byHybrid_Rep_file)     # LOHrates_byHybrid_Rep
load(LOHrates_byClone_Rev_file)      # LOHrates_byClone_Rev
load(LOHrates_byHybrid_Rev_file)     # LOHrates_byHybrid_Rev


SplitFindMatch <- function(string, pattern) {
  # string <- proj_hybrids[1]
  .match <- grep(pattern, str_split_1(string, "_"), value = T)
  return(.match)
}

### Ordered hybrid labels -----
proj_hybrids_list <- as.list(proj_hybrids)
if(any(grepl("\n", proj_hybrids))) {
  names(proj_hybrids_list) <- sapply(proj_hybrids, function(x) SplitFindMatch(x, "\n")) %>% as.character()
} else {
  names(proj_hybrids_list) <- sapply(proj_hybrids, function(x) SplitFindMatch(x, "x")) %>% as.character()
  proj_hybrids_list <- proj_hybrids_list[hybrid_order]
  proj_hybrids_list <- mapply(function(x, y, w) gsub(y, w, x), 
                              x = proj_hybrids_list, y = paste0("_", hybrid_order), w = paste0("\n", hybrid_order))
}

# Standardize event rate data -----
BPrates_byHybrid_Rep <- BPrates_byHybrid_Rep %>%
  rowwise() %>%
  mutate(proj_hybrid = proj_hybrids_list[[hybrid]]) %>%
  ungroup() %>%
  mutate(proj_hybrid = factor(proj_hybrid, 
                              unlist(proj_hybrids_list)),
         hybrid = factor(hybrid, hybrid_order)) %>%
  mutate(log_rate = log10(event_per_gnm_crct),
         log_95CI_lo = log10(event_per_gnm_crct - event_per_gnm_crct_se),
         log_95CI_hi = log10(event_per_gnm_crct + event_per_gnm_crct_se))

BPrates_byHybrid_Rev <- BPrates_byHybrid_Rev %>%
  rowwise() %>%
  mutate(proj_hybrid = proj_hybrids_list[[hybrid]]) %>%
  ungroup() %>%
  mutate(proj_hybrid = factor(proj_hybrid, 
                              unlist(proj_hybrids_list)),
         hybrid = factor(hybrid, hybrid_order)) %>%
  mutate(log_rate = log10(event_per_gnm_crct),
         log_95CI_lo = log10(event_per_gnm_crct - event_per_gnm_crct_se),
         log_95CI_hi = log10(event_per_gnm_crct + event_per_gnm_crct_se))

BPrates_byClone_Rev <- BPrates_byClone_Rev %>%
  rowwise() %>%
  mutate(proj_hybrid = proj_hybrids_list[[hybrid]]) %>%
  ungroup() %>%
  mutate(proj_hybrid = factor(proj_hybrid, 
                              unlist(proj_hybrids_list)),
         hybrid = factor(hybrid, hybrid_order)) %>%
  mutate(log_rate = log10(event_per_gnm_crct),
         log_rate_crct = log10(event_per_gnm_crct))

## Fix labels of clones in Dutta H01 and H02 -----
source(paste0(base_dir, "Dutta_etal_2021/code/fixIDlabels.R"))
BPrates_byClone_Rep_H01 <- BPrates_byClone_Rep %>% 
  filter(proj_line == "Dutta_H01") %>%
  fixIDlabels(., "H01")
BPrates_byClone_Rep_H02 <- BPrates_byClone_Rep %>% 
  filter(proj_line == "Dutta_H02") %>%
  fixIDlabels(., "H02")

BPrates_byClone_Rep <- BPrates_byClone_Rep %>%
  filter(!proj_line %in% c("Dutta_H01", "Dutta_H02")) %>%
  rbind(., BPrates_byClone_Rep_H01, BPrates_byClone_Rep_H02)

BPrates_byClone <- rbind(BPrates_byClone_Rep, BPrates_byClone_Rev) %>%
  group_by(dataset, hybrid) %>%
  mutate(proj_hybrid = proj_hybrids_list[[hybrid[1]]]) %>%
  ungroup() %>%
  mutate(proj_hybrid = factor(proj_hybrid, 
                              unlist(proj_hybrids_list)))

# Standardize conversion rate data -----
LOHrates_byHybrid_Rev <- LOHrates_byHybrid_Rev %>%
  rowwise() %>%
  mutate(proj_hybrid = proj_hybrids_list[[hybrid]]) %>%
  ungroup() %>%
  mutate(proj_hybrid = factor(proj_hybrid, 
                              unlist(proj_hybrids_list)),
         hybrid = factor(hybrid, hybrid_order)) %>%
  mutate(log_rate = log10(per_bp_mean),
         log_95CI_lo = log10(per_bp_mean - per_bp_se),
         log_95CI_hi = log10(per_bp_mean + per_bp_se))

LOHrates_byClone_Rev <- LOHrates_byClone_Rev %>%
  rowwise() %>%
  mutate(proj_hybrid = proj_hybrids_list[[hybrid]]) %>%
  ungroup() %>%
  mutate(proj_hybrid = factor(proj_hybrid, 
                              unlist(proj_hybrids_list)),
         hybrid = factor(hybrid, hybrid_order)) %>%
  mutate(log_rate = log10(per_bp_rate))

# Plot Figure S8 -----
paired_BPcounts_plot <- BPrates_byClone %>%
  mutate(dataset = factor(dataset),
         d_h = paste0(dataset, "_", hybrid),
         x_jit = as.numeric(dataset) + runif(n(), min = -0.2, max = 0.2),
         x_box = (as.numeric(dataset) - 1) * 2 + 0.5,
         x_vi = (as.numeric(dataset) - 1) * 4 - 0) %>%
  ggplot(aes()) +
  annotate(geom = "rect",
           xmin = 1.5, xmax = Inf,
           ymin = -Inf, ymax = Inf, color = NA, fill = "grey60", alpha = 0.15) +
  geom_line(aes(x = x_jit, y = n_LOH, group = ID), linewidth = 0.15, color = "grey10") +
  geom_point(aes(x = x_jit, y = n_LOH, group = ID,  fill = dataset), 
             alpha = 0.5, shape = 21, size = 2) +
  labs(title = "Detected event count") +
  ylim(0, NA) +
  scale_x_continuous(breaks = c(0.9, 2.1), limits = c(0.5, 2.5),
                     labels = c("Reported", "Revised")) +
  scale_fill_manual(values = c("grey80", "white")) +
  facet_wrap(~proj_hybrid, nrow = 2, scales = "free_y") +
  theme(legend.position = "none",
        text = element_text(size = 11),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 8),
        axis.title.y = element_blank(),
        panel.spacing = unit(1, "pt"),
        panel.background = element_rect(color = "grey80", linewidth = 0.25),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())

paired_BPcounts_plot

ggsave(paste0("Figure_S8.", plot_frmt), 
       plot = paired_BPcounts_plot,
       device = plot_frmt, path = figures_dir_allStudies,
       width = 8.5 * scale_factor, height = 3.75 * scale_factor, 
       units = "in")

## Plot Figure S9A -----
BPrate_plot <- BPrates_byClone_Rev %>% 
  mutate(log_rate_crct = ifelse(n_LOH_crct == 0, log10(0.25E-4), log_rate_crct)) %>%
  ggplot(aes()) +
  geom_errorbar(data = BPrates_byHybrid_Rep,
                aes(x = 0, y = log_rate_crct,
                    ymin = log_crct_95CI_lo, ymax = log_crct_95CI_hi),
                color = "maroon4", width = 0.05,
                linewidth = 0.5) +
  geom_point(data = BPrates_byHybrid_Rep, 
             aes(x = 0, y = log_rate_crct),
             color = "maroon4", shape = 18, size = 5) +
  geom_rect(data = BPrates_byHybrid_Rev,
            aes(xmin = -0.25, xmax = 0.25,
                ymin = log_95CI_lo, ymax = log_95CI_hi),
            fill = "transparent", color = "grey10",
            linewidth = 0.25, alpha = 0.2) +
  geom_jitter(aes(x = 0, y = log_rate_crct),
              height = 2E-2, width = 0.25,
              color = "grey10", fill = "grey20",
              shape = 21, size = 2.5, stroke = 1.25, alpha = 0.2) +
  geom_crossbar(data = BPrates_byHybrid_Rev, 
                aes(x = 0, y = log_rate, 
                    ymin = log_rate, ymax = log_rate),
                color = "white",
                width = 0.75, linewidth = 0.75) +
  geom_crossbar(data = BPrates_byHybrid_Rev, 
                aes(x = 0, y = log_rate, 
                    ymin = log_rate, ymax = log_rate),
                color = "grey10",
                width = 0.75, linewidth = 0.5) +
  scale_y_continuous(labels = function(x) {scientific_10(10^x)},
                     breaks = seq(-4, 0, 1),
                     limits = c(-3.5, 0)) +
  labs(tag = bquote('LOH event rate (gen'^{"-1"} ~gen^{"-1"}*')')) +
  scale_x_continuous(breaks = 0, labels = "", position = "top") +
  scale_fill_manual(values = c("white", "grey85")) +
  facet_grid(.~proj_hybrid, scales = "free_y") +
  theme(text = element_text(size = 16),
        plot.margin = unit(c(0, 0, 0, 0), "lines"),
        panel.spacing = unit(0, "lines"),
        strip.text = element_text(size = 12, vjust = 10),
        strip.clip = "off",
        plot.tag = element_text(size = 18, vjust = 0, hjust = 0),
        plot.tag.position = c(0, 0.85),
        plot.title = element_text(size = 18,
                                  margin = margin(t = 0, b = 0),
                                  hjust = 0),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 14),
        axis.title.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())

BPrate_plot

plot_frmt <- "pdf"
ggsave(paste0("BPrate_combo_plot.", plot_frmt), 
       plot = BPrate_plot,
       device = plot_frmt, path = figures_dir,
       width = 8.5 * scale_factor, height = 3.75 * scale_factor, 
       units = "in")

## Plot Figure S9B -----
LOHrate_plot <- LOHrates_byClone_Rev %>% 
  # mutate(log_per_bp_rate = ifelse(per_bp_rate == 0, log10(0.25E-7), log_per_bp_rate)) %>%
  ggplot(aes()) +
  geom_rect(data = LOHrates_byHybrid_Rev,
            aes(xmin = -0.25, xmax = 0.25,
                ymin = log_95CI_lo, ymax = log_95CI_hi),
            fill = "transparent", color = "grey10",
            linewidth = 0.25, alpha = 0.2) +
  geom_jitter(aes(x = 0, y = log_rate),
              height = 2E-2, width = 0.25,
              color = "grey10", fill = "grey20",
              shape = 21, size = 2.5, stroke = 1.25, alpha = 0.2) +
  geom_crossbar(data = LOHrates_byHybrid_Rev, 
                aes(x = 0, y = log_rate, 
                    ymin = log_rate, ymax = log_rate),
                color = "white",
                width = 0.75, linewidth = 0.75) +
  geom_crossbar(data = LOHrates_byHybrid_Rev, 
                aes(x = 0, y = log_rate, 
                    ymin = log_rate, ymax = log_rate),
                color = "grey10",
                width = 0.75, linewidth = 0.5) +
  geom_errorbar(data = LOHrates_byHybrid_Rep,
                aes(x = 0, y = log_rate,
                    ymin = log_95CI_lo, ymax = log_95CI_hi),
                color = "maroon4", width = 0.05,
                linewidth = 0.5) +
  geom_point(data = LOHrates_byHybrid_Rep, 
             aes(x = 0, y = log_rate),
             color = "maroon4", shape = 18, size = 5) +
  scale_y_continuous(labels = function(x) {ifelse(x == log10(0.25E-7), 0, scientific_10(10^x))},
                     breaks = seq(-7, -3, 1),
                     limits = c(-7.2, -3)) +
  labs(tag = bquote('LOH conversion rate (bp'^{"-1"} ~gen^{"-1"}*')')) +
  scale_x_continuous(breaks = 0, labels = "", position = "top") +
  scale_fill_manual(values = c("white", "grey85")) +
  facet_grid(.~proj_hybrid, scales = "free_y") +
  theme(text = element_text(size = 16),
        plot.margin = unit(c(0, 0, 0, 0), "lines"),
        panel.spacing = unit(0, "lines"),
        strip.text = element_blank(),
        strip.clip = "off",
        plot.tag = element_text(size = 18, vjust = 0, hjust = 0),
        plot.tag.position = c(0, 1),
        plot.title = element_text(size = 18,
                                  margin = margin(t = 0, b = 0),
                                  hjust = 0),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 14),
        axis.title.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())

LOHrate_plot

LOHrate_combo_plot <- BPrate_plot / LOHrate_plot

# Plot Figure S9AB -----
scale_factor <- 1.5
plot_frmt <- "pdf"
ggsave(paste0("Figure_S9AB.", plot_frmt), 
       plot = LOHrate_combo_plot,
       device = plot_frmt, path = figures_dir_allStudies,
       width = 8.5 * scale_factor, height = 6 * scale_factor, 
       units = "in")

# S10 iLOH vs tLOH event rates -----
BPrates_IvT_byHybrid_wide <- BPrates_IvT_byHybrid_Rev %>%
  mutate(hybrid_Line = paste0(hybrid, "\n", proj_line)) %>%
  select(hybrid, hybrid_Line, isTerm, 
         event_rate = event_per_gnm_crct, event_se = event_per_gnm_crct_se) %>%
  pivot_wider(names_from = "isTerm", 
              values_from = c("event_rate", "event_se"), 
              names_prefix = "isTerm_") %>%
  rename(per_gnm_iBP = event_rate_isTerm_FALSE,
         per_gnm_iBP_se = event_se_isTerm_FALSE,
         per_gnm_tBP = event_rate_isTerm_TRUE,
         per_gnm_tBP_se = event_se_isTerm_TRUE) %>%
  mutate(log_iBP = log10(per_gnm_iBP),
         log_iBP_CIlo = log10(per_gnm_iBP - per_gnm_iBP_se),
         log_iBP_CIhi = log10(per_gnm_iBP + per_gnm_iBP_se),
         log_tBP = log10(per_gnm_tBP),
         log_tBP_CIlo = log10(per_gnm_tBP - per_gnm_tBP_se),
         log_tBP_CIhi = log10(per_gnm_tBP + per_gnm_tBP_se))

obs_r <- cor.test(BPrates_IvT_byHybrid_wide$per_gnm_iBP, 
                  BPrates_IvT_byHybrid_wide$per_gnm_tBP)$estimate

n_perms <- 10000

shuffle_r <- lapply(1:n_perms, 
                    function(x) { 
                      data.frame(k = x, 
                      r = cor.test(
                        BPrates_IvT_byHybrid_wide$per_gnm_iBP, 
                        BPrates_IvT_byHybrid_wide$per_gnm_iBP[
                          sample(1:12, 12, F)])$estimate)
                      }) %>%
  do.call(rbind, .) %>% arrange(desc(r))

cor_p <- sum(shuffle_r$r > obs_r) / n_perms

BPrates_IvT_byHybrid_cor_label <- paste0("r = ", round(obs_r, 3), "\n",
                                         "p-value = ", round(cor_p, 3))

## Plot Figure S10 -----
iBP_vs_tBP_byHybrid_corr_plot <- BPrates_IvT_byHybrid_wide %>% 
  ggplot(aes(per_gnm_iBP, per_gnm_tBP)) +
  annotate(geom = "label", x = 0.1, y = 0.001,
           label = BPrates_IvT_byHybrid_cor_label,
           label.size = 0, label.padding = unit(0.3, "line"),
           fill = "white", hjust = 0, size = 5) +
  geom_smooth(aes(group = "none"), method = "lm", se = F, color = "dodgerblue3") +
  geom_errorbar(aes(xmin = per_gnm_iBP - per_gnm_iBP_se, 
                    xmax = per_gnm_iBP + per_gnm_iBP_se),
                width = 0) +
  geom_errorbar(aes(ymin = per_gnm_tBP - per_gnm_tBP_se, 
                    ymax = per_gnm_tBP + per_gnm_tBP_se),
                width = 0) +
  geom_point(size = 3, alpha = 0.7) +
  labs(x = bquote({"iLOH event rate "}~{"(genome"^-1}~{generation^-1}~{")"}),
       y =  bquote({"tLOH event rate "}~{"(genome"^-1}~{generation^-1}~{")"})) +
  xlim(0, 0.2) + ylim(0, NA) +
  theme(text = element_text(size = 15),
        panel.grid.minor = element_blank())

iBP_vs_tBP_byHybrid_corr_plot

ggsave(filename = "Figure_S10.pdf",
       path = figures_dir_allStudies, 
       plot = iBP_vs_tBP_byHybrid_corr_plot,
       device = "pdf",
       width = 7.5, height = 4, 
       units = "in")

#------------------------------------------------------------------------------#
# S12. LOH rates vs hHet -----
### LOH event rate vs hHet -----
BPrate_vs_hetSites_plot <- BPrates_IvT_byHybrid_Rev %>%
  merge(., hybrid_n_het, 
        by = "hybrid", all = T) %>%
  mutate(isTerm = ifelse(isTerm, "Terminal", "Interstitial"),
         hybrid_proj = factor(paste0(hybrid, "\n", proj_line), hybrid_Line_order)) %>%
  ggplot(aes(n_het, event_per_gnm_crct)) + 
  geom_smooth(method = "lm", fill = "grey80", color = "grey10") + 
  geom_errorbar(aes(ymin = event_per_gnm_crct - event_per_gnm_crct_se,
                    ymax = event_per_gnm_crct + event_per_gnm_crct_se,
                    color = hybrid_proj)) +
  geom_point(aes(color = hybrid_proj), size = 2) +
  scale_color_manual(name = "Hybrid",
                     values = lineagePal) +
  guides(color = guide_legend(ncol = 2)) +
  scale_y_continuous(labels = function(x) scientific_10(x, 2)) +
  labs(title = bquote("LOH event rate"~{"(genome"^-1}~{generation^-1}~")"),
       x = "Number of heterozygous sites") +
  xlim(0, NA) +
  coord_cartesian(ylim = c(0, NA)) +
  facet_wrap(~isTerm, ncol = 2, scales = "free_y") +
  theme(text = element_text(size = 12),
        plot.title = element_text(hjust = -0.05),
        axis.title.y = element_blank(),
        plot.margin = unit(c(0, 15, 10, 0), "pt"),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        # legend.position = "inside",
        # legend.position.inside = c(0.85, 0.85),
        # legend.background = element_rect(fill = "white", color = "white"),
        # legend.title = element_blank(),
        # legend.text = element_text(size = 7),
        # legend.key.spacing.y = unit(2, "pt"),
        strip.text.x = element_text(size = 13))

BPrate_vs_hetSites_plot

BPrates_IvT_byHybrid_Rev %>%
  filter(!isTerm) %>%
  merge(., hybrid_n_het %>% mutate(hybrid = gsub(" ", "", hybrid)), 
        by = "hybrid", all = T) %>%
  lm(BP_rate_crct ~ n_het, data = .) %>%
  summary()

BPrates_IvT_byHybrid_Rev %>%
  filter(isTerm) %>%
  merge(., hybrid_n_het %>% mutate(hybrid = gsub(" ", "", hybrid)), 
        by = "hybrid", all = T) %>%
  lm(BP_rate_crct ~ n_het, data = .) %>%
  summary()

### LOH conversion rates vs Het -----
LOHconv_vs_hetSites_plot <- LOHrates_IvT_byHybrid_Rev %>%
  merge(., hybrid_n_het, 
        by = "hybrid", all = T) %>%
  mutate(isTerm = ifelse(isTerm, "Terminal", "Interstitial"),
         hybrid_proj = factor(paste0(hybrid, "\n", proj_line), hybrid_Line_order)) %>%
  ggplot(aes(n_het, per_bp_mean)) + 
  geom_smooth(method = "lm", fill = "grey80", color = "grey10") + 
  geom_errorbar(aes(ymin = per_bp_mean - per_bp_se,
                    ymax = per_bp_mean + per_bp_se,
                    color = hybrid_proj)) +
  geom_point(aes(color = hybrid_proj), size = 2) +
  scale_color_manual(name = "Hybrid",
                     values = lineagePal) +
  guides(color = guide_legend(ncol = 2)) +
  scale_y_continuous(labels = function(x) scientific_10(x, 1)) +
  xlim(0, NA) +
  coord_cartesian(ylim = c(0, NA)) +
  labs(title = bquote("LOH conv. rate"~{"(base pair"^-1}~{generation^-1}~")"),
       x = "Number of heterozygous sites") +
  facet_wrap(~isTerm, ncol = 2, scales = "free_y") +
  theme(text = element_text(size = 12),
        plot.title = element_text(hjust = -0.05),
        plot.margin = unit(c(0, 15, 0, 0), "pt"),
        panel.grid.minor = element_blank(),
        # strip.text.x = element_text(hjust = 0, size = 13),
        strip.text.x = element_blank(),
        axis.title.y = element_blank(),
        # legend.position = "none",
        legend.title = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.875, 0.86),
        legend.background = element_rect(fill = "white", color = "white"),
        legend.text = element_text(size = 6),
        legend.key.spacing.y = unit(0.5, "pt"))

LOHconv_vs_hetSites_plot

## Plot Figure S12 -----
LOHrates_vs_hetSites_combo_plot <- BPrate_vs_hetSites_plot / 
  LOHconv_vs_hetSites_plot +
  plot_layout(axes = "collect")

LOHrates_vs_hetSites_combo_plot

#### Save Figure S12 -----
ggsave("Figure_S12.pdf", 
       plot = LOHrates_vs_hetSites_combo_plot,
       device = "pdf", path = figures_dir_allStudies,
       width = 8, height = 7, 
       units = "in")


