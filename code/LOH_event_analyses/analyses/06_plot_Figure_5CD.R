# Script start ################################################################

# Input parameters ############################################################
hist_binwidth <- 1/3

# Directories and studies #####################################################
base_dir <- "~/SK_Lab/PhD_Projects/LOH_methods/"
all_data_dir <- paste0(base_dir, "allStudies/data/int/")

## Input filenames -------
hybrid_order_file <- paste0(all_data_dir, glue("hybrid_order.RData"))
LOHlengths_crct_IvT_hist_Rev_file <- paste0(all_data_dir, glue("LOHlengths_crct_IvT_hist_Rev.RData"))
LOHbounds_crct_Rev_file <- paste0(all_data_dir, glue("LOHbounds_crct_Rev.RData"))

## Output filenames -------
LOHlengths_crct_plot_filename <- paste0(base_dir, "paper/figures/", "LOHlengths_crct_allStudies.png")
LOHlengths_crct_ggplot_filename <- paste0(base_dir, "paper/figures/ggplot_objects/", "LOHlengths_crct_allStudies.RData")

# Load datasets ###############################################################
load(hybrid_order_file)
load(LOHlengths_crct_IvT_hist_Rev_file)
load(LOHbounds_crct_Rev_file)

proj_hybrids_list <- as.list(proj_hybrids)
names(proj_hybrids_list) <- str_split_i(proj_hybrids, "\n", 1)

LOHlengths_crct_IvT_Rev <- LOHlengths_crct_IvT_Rev %>%
  rowwise() %>%
  mutate(proj_hybrid = proj_hybrids_list[[hybrid]]) %>%
  ungroup() %>%
  mutate(proj_hybrid = factor(proj_hybrid, proj_hybrids),
         hybrid = factor(hybrid, hybrid_order))

## Calculate length mean and median ###########################################
LOHlengths_stats_allStudies <- LOHbounds_crct_Rev %>%
  group_by(hybrid, proj_line, isTerm) %>%
  summarize(mean_length_crct = log10(mean(est_length)),
            median_length_crct = log10(median(est_length))) %>%
  rowwise() %>%
  mutate(proj_hybrid = proj_hybrids_list[[hybrid]]) %>%
  ungroup() %>%
  mutate(proj_hybrid = factor(proj_hybrid, unlist(proj_hybrids_list)),
         hybrid = factor(hybrid, hybrid_order))

# Plot length histograms for main figure ######################################
len_limits <- LOHlengths_crct_IvT_Rev %>% 
  group_by(isTerm) %>% 
  summarize(len_min = min(mids),
            len_max = max(mids))

## Interstitial events -----
iLength_hist_allStudies_plot <- LOHlengths_crct_IvT_Rev %>% 
  filter(!isTerm) %>% select(-c(n_crct)) %>%
  pivot_longer(cols = c("n", "n_undetect"), names_to = "count_type", values_to = "counts") %>%
  mutate(count_type = factor(ifelse(count_type == "n", "detected", "undetected"), 
                             levels = c("undetected", "detected"))) %>%
  mutate(counts = ifelse(counts == 0, NA, counts)) %>%
  ggplot(aes(x = mids, y = counts, fill = count_type)) + 
  geom_hline(yintercept = 0, color = "grey20", linewidth = 0.2) +
  geom_col(position = "stack",
           width = hist_binwidth * 0.9,
           color = "grey20", linewidth = 0.2) + 
  # geom_vline(data = LOHlengths_stats_allStudies %>% filter(!isTerm),
  #            aes(xintercept = mean_length_crct), color = "dodgerblue2", linewidth = 0.75) +
  geom_vline(data = LOHlengths_stats_allStudies %>% filter(!isTerm),
             aes(xintercept = median_length_crct), color = "dodgerblue2", linewidth = 1) +
  scale_fill_manual(values = c("white", "grey30"),
                    name = NULL,
                    labels = c("Undetected", "Detected")) +
  scale_x_continuous(limits = c(len_limits$len_min[1] - bin_width, 
                                len_limits$len_max[1] + bin_width),
                     breaks = seq(0, 6, 1), 
                     labels = function(x) scientific_10(10^x),
                     expand = c(0, 0)) +
  scale_y_continuous(name = "Number of LOH events",
                     labels = function(x) {ifelse(x%%1 == 0.5, "", x)},
                     expand = c(0, 0)) +
  guides(fill = guide_legend(override.aes = list(size = 1), reverse = T)) +
  labs(tag = "iLOH lengths (bp)") +
  coord_flip() +
  facet_wrap(~hybrid, nrow = 1, scales = "free_x") +
  theme(text = element_text(size = 14),
        plot.margin = unit(c(0, 0, 1, 2), "lines"),
        plot.tag = element_text(size = 16, vjust = 0, hjust = 0),
        plot.tag.position = c(-0.0255, 0.915),
        legend.position = "top",
        legend.justification = "right",
        legend.margin = margin(0, 0, 0, 0, "line"),
        legend.spacing = unit(0, "line"),
        legend.background = element_rect(color = "white", fill = "white"),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 270, vjust = 0.5, hjust = 0),
        strip.text = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())

iLength_hist_allStudies_plot

## Terminal events -----
tLength_hist_allStudies_plot <- LOHlengths_crct_IvT_Rev %>% 
  filter(isTerm) %>%
  pivot_longer(cols = c("n", "n_undetect"), names_to = "count_type", values_to = "counts") %>%
  mutate(count_type = factor(ifelse(count_type == "n", "detected", "undetected"), 
                             levels = c("undetected", "detected"))) %>%
  mutate(counts = ifelse(counts == 0, NA, counts)) %>%
  ggplot() + 
  geom_hline(yintercept = 0, color = "grey20", linewidth = 0.2) +
  geom_col(aes(x = mids, y = counts, fill = count_type),
           position = "stack",
           width = hist_binwidth * 0.9,
           color = "grey20", linewidth = 0.15)  + 
  geom_col(aes(x = mids, y = counts), alpha = 0.45, 
           position = "stack", width = hist_binwidth * 0.9,
           fill = "white", linewidth = 0) +
  # geom_vline(data = LOHlengths_stats_allStudies %>% filter(isTerm),
  #            aes(xintercept = mean_length_crct), color = "dodgerblue2", linewidth = 0.75) +
  geom_vline(data = LOHlengths_stats_allStudies %>% filter(isTerm),
             aes(xintercept = median_length_crct), color = "royalblue2", linewidth = 1) +
  scale_fill_manual(values = c("white", "grey30"),
                   guide = "none") +
  scale_x_continuous(limits = c(len_limits$len_min[2] - bin_width, 
                                len_limits$len_max[2] + bin_width),
                     breaks = seq(0, 6, 1), 
                     labels = scientific_10(10^ seq(0, 6, 1)),
                     expand = c(0, 0)) +
  scale_y_continuous(name = "Number of LOH events",
                     labels = function(x) {ifelse(x%%1 == 0.5, "", x)},
                     expand = c(0, 0)) +
  labs(tag = "tLOH lengths (bp)") +
  coord_flip() +
  facet_wrap(~hybrid, nrow = 1, scales = "free_x") +
  theme(text = element_text(size = 14),
        plot.margin = unit(c(1, 0, 0, 2), "lines"),
        # panel.spacing = unit(0, "lines"),
        plot.tag = element_text(size = 16, vjust = 0, hjust = 0),
        plot.tag.position = c(-0.0255, 1.05),
        # axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 270, vjust = 0.5, hjust = 0),
        strip.text = element_blank(),
        legend.position = "none",
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())

tLength_hist_allStudies_plot

## Assemble combo figure -----
length_dist_figure <- (iLength_hist_allStudies_plot / tLength_hist_allStudies_plot) +
  plot_layout(heights = c(7, 4))

length_dist_figure

# Save combo plot

  scale_factor <- 1.5
  ggsave(filename = "Figure_5CD.pdf",
         path = figures_dir,
         plot = length_dist_figure,
         device = "pdf",
         width = 8 * scale_factor, height = 3 * scale_factor,
         units = "in")

# Test length differences with ANOVA ###########################################
## Display mean and median lengths
LOHlengths_crct_IvT_Rev %>% 
  group_by(isTerm, hybrid) %>%
  summarize(mn_length = round(mean(est_length)),
            md_length = round(median(est_length)),
            type = ifelse(isTerm[1], "Terminal", "Interstitial")) %>%
  arrange(md_length) %>%
  data.frame()

## Original data ##############################################################
### Terminal lengths ----
LOHbounds_Rev %>% 
  filter(isTerm) %>%
  aov(est_length ~ hybrid, data = .) %>%
  summary()

### Interstitial lengths ----
LOHbounds_Rev %>% 
  filter(!isTerm) %>% 
  aov(est_length ~ hybrid, data = .) %>%
  summary()

## Corrected data #############################################################
### Terminal lengths ----
LOHlengths_crct_IvT_Rev %>% 
  filter(isTerm) %>%
  aov(est_length ~ hybrid, data = .) %>%
  summary()

### Interstitial lengths ----
LOHlengths_crct_IvT_Rev %>% 
  filter(!isTerm) %>% 
  aov(est_length ~ hybrid, data = .) %>%
  summary()


