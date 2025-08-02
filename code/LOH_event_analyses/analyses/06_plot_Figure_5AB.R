
# Input parameters -----

ref_type <- "dualFilt"
make_rate_plots <- F
save_plots <- F

# Reported event rates -----
# Rates obtained from either study text or calculated from provided data
reported_rates <- c(0.0263, # Overton
                    0.0471, # Pankajam
                    0.00344, # Sui
                    0.004415, 0.04728, 0.01983, 0.2333, 0.1758, 0.01854, 0.03151, 0.04873, 0.05757) # Dutta

# Directories and studies -----
base_dir <- "./"
studies <- c("Overton", "Pankajam", "Sui",  paste0("Dutta_H0", 1:9))
all_data_dir <- gsub(proj_id, "allStudies", data_int_dir)

study_id <- gsub("*_etal_202[0-4]", "", study)

## Input filenames -------
hybrid_order_file <- paste0(all_data_dir, glue("hybrid_order.RData"))
# LOHlengths_crct_IvT_hist_Rev_file <- paste0(all_data_dir, glue("LOHlengths_crct_IvT_hist_Rev.RData"))

## Output filenames -------
# LOHlengths_crct_plot_filename <- paste0(base_dir, "paper/figures/", "LOHlengths_crct_allStudies.png")
# LOHlengths_crct_ggplot_filename <- paste0(base_dir, "paper/figures/ggplot_objects/", "LOHlengths_crct_allStudies.RData")
figures_dir_allStudies <- paste0(base_dir, "paper/figures/")

# Initialize -----
proj_name <- study[1]
proj_id <- study_id[1]
proj_dir <- paste0(base_dir, proj_name, "/")
ini_script <- paste0(proj_dir, "code/01_initialize.R")

source(ini_script)

# Load datasets -----
hybrid_order_file <- paste0(all_data_dir, "hybrid_order.RData")

BPrates_byHybrid_Rep_file <- paste0(all_data_dir, "BPrates_byHybrid_Rep.RData")
BPrates_byClone_Rev_file <- paste0(all_data_dir, "BPrates_byClone_Rev.RData")
BPrates_byHybrid_Rev_file <- paste0(all_data_dir, "BPrates_byHybrid_Rev.RData")

load(hybrid_order_file)             # hybrid_order
load(BPrates_byHybrid_Rep_file)     # BPrates_byHybrid_Rep
load(BPrates_byClone_Rev_file)      # BPrates_byClone_Rev
load(BPrates_byHybrid_Rev_file)     # BPrates_byHybrid_Rev

# Log-transform rates, factor proj_hybrids -----
SplitFindMatch <- function(string, pattern) {
  # string <- proj_hybrids[1]
  .match <- grep(pattern, str_split_1(string, "_"), value = T)
  return(.match)
}

proj_hybrids_list <- as.list(proj_hybrids)
if(any(grepl("\n", proj_hybrids))) {
  names(proj_hybrids_list) <- sapply(proj_hybrids, function(x) SplitFindMatch(x, "\n")) %>% as.character()
} else {
  names(proj_hybrids_list) <- sapply(proj_hybrids, function(x) SplitFindMatch(x, "x")) %>% as.character()
  proj_hybrids_list <- proj_hybrids_list[hybrid_order]
  proj_hybrids_list <- mapply(function(x, y, w) gsub(y, w, x), 
         x = proj_hybrids_list, y = paste0("_", hybrid_order), w = paste0("\n", hybrid_order))
}

BPrates_IvT_byHybrid_Rep <- BPrates_IvT_byHybrid_Rep %>%
  rowwise() %>%
  mutate(proj_hybrid = proj_hybrids_list[[hybrid]]) %>%
  ungroup() %>%
  mutate(proj_hybrid = factor(proj_hybrid, 
                              unlist(proj_hybrids_list)),
         hybrid = factor(hybrid, hybrid_order)) %>%
  mutate(log_rate = log10(event_per_gnm_rate),
         log_95CI_lo = log10(event_per_gnm_rate - event_per_gnm_se),
         log_95CI_hi = log10(event_per_gnm_rate + event_per_gnm_se),
         log_rate_crct = log10(event_per_gnm_crct),
         log_crct_95CI_lo = log10(event_per_gnm_crct - event_per_gnm_crct_se),
         log_crct_95CI_hi = log10(event_per_gnm_crct + event_per_gnm_crct_se))

BPrates_IvT_byHybrid_Rev <- BPrates_IvT_byHybrid_Rev %>%
  rowwise() %>%
  mutate(proj_hybrid = proj_hybrids_list[[hybrid]]) %>%
  ungroup() %>%
  mutate(proj_hybrid = factor(proj_hybrid, 
                              unlist(proj_hybrids_list)),
         hybrid = factor(hybrid, hybrid_order)) %>%
  mutate(log_rate = log10(event_per_gnm_rate),
         log_95CI_lo = log10(event_per_gnm_rate - event_per_gnm_se),
         log_95CI_hi = log10(event_per_gnm_rate + event_per_gnm_se),
         log_rate_crct = log10(event_per_gnm_crct),
         log_crct_95CI_lo = log10(event_per_gnm_crct - event_per_gnm_crct_se),
         log_crct_95CI_hi = log10(event_per_gnm_crct + event_per_gnm_crct_se))

BPrates_IvT_byClone_Rev <- BPrates_IvT_byClone_Rev %>%
  rowwise() %>%
  mutate(proj_hybrid = proj_hybrids_list[[hybrid]]) %>%
  ungroup() %>%
  mutate(proj_hybrid = factor(proj_hybrid, 
                              unlist(proj_hybrids_list)),
         hybrid = factor(hybrid, hybrid_order)) %>%
  mutate(log_rate = log10(event_per_gnm_rate),
         log_rate_crct = log10(event_per_gnm_crct))

set.seed(224)
iBPrate_plot <- BPrates_IvT_byClone_Rev %>% 
  filter(!isTerm) %>%
  mutate(log_rate_crct = ifelse(n_LOH_crct == 0, log10(0.25E-4), log_rate_crct)) %>%
  ggplot(aes()) +
  geom_jitter(aes(x = 0, y = log_rate_crct),
              height = 2E-2, width = 0.25,
              color = "grey10", fill = "grey20",
              shape = 21, size = 2.5, stroke = 1.25, alpha = 0.2) +
  geom_crossbar(data = BPrates_IvT_byHybrid_Rev %>% filter(!isTerm), 
                aes(x = 0, y = log_rate_crct, 
                    ymin = log_rate_crct, ymax = log_rate_crct),
                color = "white",
                width = 0.75, linewidth = 0.75) +
  geom_crossbar(data = BPrates_IvT_byHybrid_Rev %>% filter(!isTerm), 
                aes(x = 0, y = log_rate_crct, 
                    ymin = log_rate_crct, ymax = log_rate_crct),
                color = "grey10",
                width = 0.75, linewidth = 0.5) +
  scale_y_continuous(labels = function(x) {ifelse(x == log10(0.25E-4), 0, scientific_10(10^x))},
                     breaks = c(log10(0.25E-4), seq(-4, 0, 1)),
                     limits = c(log10(0.2E-4), -0.25)) +
  labs(tag = bquote('iLOH event rate (gen'^{"-1"} ~gen^{"-1"}*')')) +
  scale_x_continuous(breaks = 0, labels = "", position = "top") +
  scale_fill_manual(values = c("white", "grey85")) +
  facet_grid(.~proj_hybrid, scales = "free_y") +
  theme(text = element_text(size = 16),
        plot.margin = unit(c(0, 0, 1.5, 1), "lines"),
        panel.spacing = unit(0, "lines"),
        strip.text = element_text(size = 12, vjust = 5),
        strip.clip = "off",
        plot.tag = element_text(size = 16, vjust = 0, hjust = 0),
        plot.tag.position = c(0, 0.7),
        # plot.title = element_text(margin = margin(t = 0, b = -10),
        #                           hjust = 0.5),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 14),
        axis.title.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())

iBPrate_plot

tBPrate_plot <- BPrates_IvT_byClone_Rev %>% 
  filter(isTerm) %>%
  mutate(log_rate_crct = ifelse(n_LOH_crct == 0, log10(0.2E-3), log_rate_crct)) %>%
  ggplot(aes()) +
  geom_jitter(aes(x = 0, y = log_rate_crct),
              height = 2E-2, width = 0.25,
              color = "grey40", fill = "grey50",
              shape = 21, size = 2.5, stroke = 1.5, alpha = 0.25) +
  geom_crossbar(data = BPrates_IvT_byHybrid_Rev %>% filter(isTerm), 
                aes(x = 0, y = log_rate_crct, 
                    ymin = log_rate_crct, ymax = log_rate_crct),
                color = "white",
                width = 0.75, linewidth = 0.75) +
  geom_crossbar(data = BPrates_IvT_byHybrid_Rev %>% filter(isTerm), 
                aes(x = 0, y = log_rate_crct, 
                    ymin = log_rate_crct, ymax = log_rate_crct),
                color = "grey40",
                width = 0.75, linewidth = 0.5) +
  scale_y_continuous(labels = function(x) {ifelse(x == log10(0.2E-3), 0, scientific_10(10^x, 1))},
                     breaks = c(log10(0.2E-3), seq(-3.5, -1, 0.5)),
                     limits = c(log10(0.19E-3), -1.9)) +
  labs(tag = bquote('tLOH event rate (gen'^{"-1"} ~gen^{"-1"}*')')) +
  scale_x_continuous(breaks = 0, labels = "", position = "top") +
  scale_fill_manual(values = c("white", "grey85")) +
  facet_grid(.~hybrid, scales = "free_y") +
  theme(text = element_text(size = 16),
        plot.margin = unit(c(0.5, 0, 1.5, 0), "lines"),
        panel.spacing = unit(0, "lines"),
        strip.text = element_blank(),
        plot.tag = element_text(size = 16, vjust = 0, hjust = 0),
        plot.tag.position = c(0, 0.95),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.title.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())

tBPrate_plot

iBPrate_plot / tBPrate_plot

BPrate_combo_plot <- iBPrate_plot / tBPrate_plot
BPrate_combo_plot

scale_factor <- 1.5
plot_frmt <- "pdf"
# plot_frmt <- "png"
ggsave(paste0("Figure_5AB.", plot_frmt), 
       plot = BPrate_combo_plot,
       device = plot_frmt, path = figures_dir,
       width = 8.5 * scale_factor, height = 7.5 * scale_factor, 
       units = "in")


