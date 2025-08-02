#------------------------------------------------------------------------------#
# LOH event homolog bias -----

#------------------------------------------------------------------------------#
# Input parameters -----
FDR <- 0.05

#------------------------------------------------------------------------------#
# Directories and studies -----
base_dir <- "./"
all_data_dir <- gsub(proj_id, "allStudies", data_int_dir)

## Input filenames -------
hybrid_order_file <- paste0(all_data_dir, glue("hybrid_order.RData"))
LOHbounds_Rep_file <- paste0(all_data_dir, glue("LOHbounds_Rep.RData"))
LOHbounds_Rev_file <- paste0(all_data_dir, glue("LOHbounds_Rev.RData"))

#------------------------------------------------------------------------------#
# Load datasets -----
load(hybrid_order_file)             # hybrid_order
load(LOHbounds_Rev_file)            # LOHbounds_Rev

#------------------------------------------------------------------------------#
# Label for hybrid and project -----
hybrid_Line_order <- LOHbounds_Rev %>% 
  ungroup() %>%
  mutate(hybrid = factor(hybrid, hybrid_order), 
         proj_hybrid = factor(paste0(hybrid, "\n", proj_line))) %>%
  distinct(hybrid, .keep_all = T) %>% arrange(hybrid) %>%
  pull(proj_hybrid) %>% as.character()

#------------------------------------------------------------------------------#
# Overall homolog bias -----
hom_bias_Rev <- LOHbounds_Rev %>%
  group_by(proj_line, hybrid) %>%
  summarize(n_P1 = sum(GT == "0/0"),
            n_P2 = sum(GT == "1/1"),
            n_LOH = n(),
            Conv_P1 = sum(ifelse(GT == "0/0", est_length, 0)),
            Conv_P2 = sum(ifelse(GT == "1/1", est_length, 0)),
            Conv_tot = sum(est_length)) %>%
  ungroup() %>%
  mutate(f_P1 = n_P1/n_LOH,
         p_binom_BP = pbinom(ifelse(n_P1 < n_P2, n_P1, n_P2), n_LOH, 0.5),
         p_BP_adj = p.adjust(p_binom_BP, method = "BH"),
         dataset = "Revised",
         hybrid = factor(hybrid, hybrid_order)) %>%
  arrange(hybrid)

hybrid_order_bias <- hom_bias_Rev %>% mutate(P1 = ifelse(n_P1 > n_P2, "P1", "P2")) %>% select(hybrid, P1)

#------------------------------------------------------------------------------#
# IvT homolog bias plots -----
## Interstitial events -----
iLOH_hom_bias_Rev <- LOHbounds_Rev %>%
  filter(!isTerm) %>%
  group_by(proj_line, hybrid) %>%
  summarize(n_P1_tmp = sum(GT == "0/0"),
            n_P2_tmp = sum(GT == "1/1"),
            n_LOH = n(),
            Conv_P1 = sum(ifelse(GT == "0/0", est_length, 0)),
            Conv_P2 = sum(ifelse(GT == "1/1", est_length, 0)),
            Conv_tot = sum(est_length)) %>%
  ungroup() %>%
  merge(., hybrid_order_bias) %>%
  mutate(hybrid = factor(hybrid, hybrid_order)) %>%
  arrange(hybrid) %>%
  mutate(n_P1 = ifelse(P1 == "P1", n_P1_tmp, n_P2_tmp),
         n_P2 = ifelse(P1 == "P1", n_P2_tmp, n_P1_tmp)) %>%
  select(-c(P1, contains("tmp"))) %>%
  mutate(f_P1 = n_P1/n_LOH,
         p_binom_BP = pbinom(ifelse(n_P1 < n_P2, n_P1, n_P2), n_LOH, 0.5),
         p_BP_adj = p.adjust(p_binom_BP, method = "BH"),
         f_Conv_P1 = Conv_P1/Conv_tot,
         p_perm_LOH = 1,
         p_LOH_adj = p.adjust(p_perm_LOH, method = "BH"),
         dataset = "Revised",
         hybrid = factor(hybrid, hybrid_order)) %>%
  arrange(hybrid)

iLOH_hom_bias_Rev_long <- iLOH_hom_bias_Rev %>%
  select(proj_line, hybrid, f_P1, f_Conv_P1) %>% 
  mutate(f_P2 = ifelse(is.na(f_P1), 0, 1 - f_P1),
         f_Conv_P2 = ifelse(is.na(f_Conv_P1), 0, 1 - f_Conv_P1)) %>%
  pivot_longer(cols = c(f_P1, f_P2, f_Conv_P1, f_Conv_P2), names_to = "measure", values_to = "f") %>%
  mutate(hybrid = factor(hybrid, levels = hybrid_order),
         proj_hybrid = factor(paste0(hybrid, "\n", proj_line), hybrid_Line_order),
         Parent = ifelse(grepl("P1", measure), "P1", "P2"),
         measure = factor(ifelse(grepl("Conv", measure), "LOH", "BP")),
         .x = as.numeric(measure))

iLOH_hom_bias_Rev_labels <- iLOH_hom_bias_Rev %>%
  mutate(BP_label = paste0(signif(f_P1, 3), ifelse(p_BP_adj < FDR, "*", "")),
         LOH_label = paste0(signif(f_Conv_P1, 3), ifelse(p_LOH_adj < FDR, "*", ""))) %>%
  select(proj_line, hybrid, BP_label, LOH_label) %>% 
  pivot_longer(cols = c(BP_label, LOH_label), names_to = "measure", values_to = ".label") %>%
  mutate(hybrid = factor(hybrid, levels = hybrid_order),
         proj_hybrid = factor(paste0(hybrid, "\n", proj_line), hybrid_Line_order),
         measure = factor(ifelse(grepl("LOH", measure), "LOH", "BP")),
         .x = as.numeric(measure))

label_offset <- 0.025

# Plot Figure S11A -----
iLOH_BP_hom_bias_plot <- iLOH_hom_bias_Rev_long %>%
  filter(measure == "BP") %>%
  # group_by(hybrid) %>%
  arrange(proj_hybrid) %>%
  ungroup() %>%
  mutate(Parent = factor(rep(c("P1", "P2"), 12), levels = c("P2", "P1"))) %>%
  ggplot(aes(x = 1, y = f)) +
  geom_col(aes(fill = Parent, alpha = measure), position = "stack") +
  geom_hline(yintercept = 0.5, color = "black", linewidth = 0.1) +
  geom_text(data = iLOH_hom_bias_Rev_labels %>%
              filter(measure == "BP"),
            aes(x = 1, y = 1 - label_offset, label = .label),
            parse = F, size = 3.5, color = "white") +
  labs(title = "Fraction of iLOH events to Parent 1") +
  scale_y_continuous(expand = c(0, 0),
                     breaks = c(0, 0.5, 1),
                     labels = c(0, 0.5, 1),
                     limits = c(0, 1)) +
  scale_fill_manual(values = c(allelePal[c(3, 1)]), drop = F) +
  scale_color_manual(values = c("black", "grey30"), guide = "none") +
  scale_alpha_manual(values = c(1, 0.85), guide = "none") +
  facet_wrap(~proj_hybrid, nrow = 1) +
  theme(plot.title = element_text(size = 14, hjust = -0.025),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        axis.title.y = element_blank(),
        strip.text.y = element_blank(),
        strip.text.x = element_text(size = 5.5),
        strip.clip = "off",
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        text = element_text(size = 14))

iLOH_BP_hom_bias_plot

#------------------------------------------------------------------------------#
## Terminal events -----
tLOH_hom_bias_Rev <- LOHbounds_Rev %>%
  filter(isTerm) %>%
  group_by(proj_line, hybrid) %>%
  summarize(n_P1_tmp = sum(GT == "0/0"),
            n_P2_tmp = sum(GT == "1/1"),
            n_LOH = n(),
            Conv_P1 = sum(ifelse(GT == "0/0", est_length, 0)),
            Conv_P2 = sum(ifelse(GT == "1/1", est_length, 0)),
            Conv_tot = sum(est_length)) %>%
  ungroup() %>%
  merge(., hybrid_order_bias) %>%
  mutate(hybrid = factor(hybrid, hybrid_order)) %>%
  arrange(hybrid) %>%
  mutate(n_P1 = ifelse(P1 == "P1", n_P1_tmp, n_P2_tmp),
         n_P2 = ifelse(P1 == "P1", n_P2_tmp, n_P1_tmp)) %>%
  select(-c(P1, contains("tmp"))) %>%
  mutate(f_P1 = n_P1/n_LOH,
         p_binom_BP = pbinom(ifelse(n_P1 < n_P2, n_P1, n_P2), n_LOH, 0.5),
         p_BP_adj = p.adjust(p_binom_BP, method = "BH"),
         f_Conv_P1 = Conv_P1/Conv_tot,
         p_perm_LOH = 1,
         p_LOH_adj = p.adjust(p_perm_LOH, method = "BH"),
         dataset = "Revised",
         hybrid = factor(hybrid, hybrid_order)) %>%
  arrange(hybrid)

tLOH_hom_bias_Rev_long <- tLOH_hom_bias_Rev %>%
  select(proj_line, hybrid, f_P1, f_Conv_P1) %>% 
  mutate(f_P2 = ifelse(is.na(f_P1), 0, 1 - f_P1),
         f_Conv_P2 = ifelse(is.na(f_Conv_P1), 0, 1 - f_Conv_P1)) %>%
  pivot_longer(cols = c(f_P1, f_P2, f_Conv_P1, f_Conv_P2), names_to = "measure", values_to = "f") %>%
  mutate(hybrid = factor(hybrid, levels = hybrid_order),
         proj_hybrid = factor(paste0(hybrid, "\n", proj_line), hybrid_Line_order),
         Parent = ifelse(grepl("P1", measure), "P1", "P2"),
         measure = factor(ifelse(grepl("Conv", measure), "LOH", "BP")),
         .x = as.numeric(measure))

tLOH_hom_bias_Rev_labels <- tLOH_hom_bias_Rev %>%
  mutate(BP_label = paste0(signif(f_P1, 3), ifelse(p_BP_adj < FDR, "*", "")),
         LOH_label = paste0(signif(f_Conv_P1, 3), ifelse(p_LOH_adj < FDR, "*", ""))) %>%
  select(proj_line, hybrid, BP_label, LOH_label) %>% 
  pivot_longer(cols = c(BP_label, LOH_label), names_to = "measure", values_to = ".label") %>%
  mutate(hybrid = factor(hybrid, levels = hybrid_order),
         proj_hybrid = factor(paste0(hybrid, "\n", proj_line), hybrid_Line_order),
         measure = factor(ifelse(grepl("LOH", measure), "LOH", "BP")),
         .x = as.numeric(measure))

# Plot Figure S11A -----
tLOH_BP_hom_bias_plot <- tLOH_hom_bias_Rev_long %>%
  filter(measure == "BP") %>%
  arrange(hybrid) %>%
  ungroup() %>%
  mutate(Parent = factor(rep(c("P1", "P2"), 12), levels = c("P2", "P1"))) %>%
  ggplot(aes(x = 1, y = f)) +
  geom_col(aes(fill = Parent, alpha = measure), position = "stack") +
  geom_hline(yintercept = 0.5, color = "black", linewidth = 0.1) +
  geom_text(data = tLOH_hom_bias_Rev_labels %>%
              filter(measure == "BP"),
            aes(x = 1, y = 1 - label_offset, label = .label),
            parse = F, size = 3.5, color = "white") +
  labs(title = "Fraction of tLOH events to Parent 1") +
  scale_y_continuous(expand = c(0, 0),
                     breaks = c(0, 0.5, 1),
                     labels = c(0, 0.5, 1),
                     limits = c(0, 1)) +
  scale_fill_manual(values = c(allelePal[c(3, 1)]), drop = F) +
  scale_color_manual(values = c("black", "grey30"), guide = "none") +
  scale_alpha_manual(values = c(1, 0.85), guide = "none") +
  facet_wrap(~proj_hybrid, nrow = 1) +
  theme(plot.title = element_text(size = 14, hjust = -0.025),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        axis.title.y = element_blank(),
        strip.text.y = element_blank(),
        # strip.text.x = element_text(size = 7),
        strip.text.x = element_blank(),
        strip.clip = "off",
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        text = element_text(size = 14))

tLOH_BP_hom_bias_plot

BP_hom_bias_combo_plot <- iLOH_BP_hom_bias_plot / tLOH_BP_hom_bias_plot

BP_hom_bias_combo_plot

ggsave(filename = "Hom_bias_Figure_S11.pdf",
       path = figures_dir_allStudies, 
       plot = BP_hom_bias_combo_plot,
       device = "pdf",
       width = 8.5, height = 6, 
       units = "in")

