#------------------------------------------------------------------------------#
# Even after the variant filtration steps included in GATK best practices,
# There are still heterozygous calls that appear to be dubious given the
# deviation in fraction of reads supporting the alternative allele from the 
# expected 0.5. In fact, if read generation follows a binomial process
# then we expect the variance in Alt read counts to be 0.25 * total reads.
# However, even if read generation is perfectly binomial, processing steps, 
# such as mapping and read filtering, could increase this variance. We would 
# like a model of these processes so that we can distinguish true from false
# heterozygous calls. 
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
# Initialize -----
# ini_script
source(ini_script)

#------------------------------------------------------------------------------#
# Script parameters -----
BH_fdr <- 0.05

# minimum number of ancestral het calls at a site to categorize it 
# as a known het marker
min_anc_het <- 0.9

# minimum number of end-point het calls at a site to categorize it 
# as a known het marker
min_evo_het <- 0.67

# Minimum sample size for calculating Alt read variance
min_n <- 100

# Max total depth to include in the variance vs depth model
# Total depth <= 200 includes ~98% of calls
model_min_DP <- 6
model_max_DP <- 500

# Total depth bins for calculating variance
# bins <- c(seq(1, 100, 1), seq(101, 251, 10), 600)
bins <- seq(model_min_DP, model_max_DP, 1)

#------------------------------------------------------------------------------#
# Initialize -----
source(ini_script)

# LOH_SNPs_S288C_file <- paste0(data_int_dir, glue("{proj_id}_LOH_SNPs_{Line}_type.RData"))

#------------------------------------------------------------------------------#
# Load required packages -----

require(emdbook)

#------------------------------------------------------------------------------#
# Define required functions -----

qbetabinom <- function(.x, .prob = NULL, .size, .theta = NULL, .alpha = NULL, .beta = NULL, .p) {
  # .x <- 20
  # .prob <- 0.5
  # .size <- .x
  # .theta <- .x * 4
  # .alpha <- 58; .beta <- .alpha
  # .p <- 0.05
  if(is.null(.theta)) {
    if(is.null(.beta)) {
      .beta <- .alpha
    }
    dbb_df <- data.frame(x = 0:.x,
                         p = cumsum(dbetabinom(x = 0:.x, size = .size, shape1 = .alpha, shape2 = .beta)))
  } else {
    dbb_df <- data.frame(x = 0:.x,
                         p = cumsum(dbetabinom(x = 0:.x, prob = .prob, size = .size, theta = .theta)))
  }
  # dbb_df <- data.frame(x = 0:.x, 
  #                      p = cumsum(dbetabinom(x = 0:.x, size = .x,  shape1 = sqrt(.x), shape2 = sqrt(.x))))
  # 
  if(.p < 0.5) {
    dbb_df_lt <- dbb_df %>% filter(x < .x / 2)
    quant <- max(dbb_df_lt$x[dbb_df_lt$p < .p])
    quant <- ifelse(quant < 0 | is.infinite(quant), 0, quant)
  } else {
    dbb_df_rt <- dbb_df %>% filter(x > .x / 2)
    quant <- min(dbb_df_rt$x[dbb_df_rt$p > .p]) + 1
    quant <- ifelse(quant > .x | is.infinite(quant), .x, quant)
  }
  return(quant)
}

bin_DP_col <- function(DP_col, bins) {
  # DP_col <- SNPs_merge_finalGT %>% filter(Anc) %>% filter(GT == "0/1", POSi %in% known_het_POSi) %>% pull(Sum_DP_final)
  
  bin_list <- asplit(matrix(c(bins[-length(bins)], bins[-1]), ncol = 2), MARGIN = 1)
  bin_list[[length(bin_list) + 1]] <- c(bins[length(bins)], Inf)
  DP_bin <- rep(0, length(DP_col))
  
  for(b in seq_along(bin_list)) {
    DP_bin[which(DP_col >= bin_list[[b]][1] & DP_col < bin_list[[b]][2])] <- bin_list[[b]][1]
  }
  return(DP_bin)
}

BB_alphaFromVar <- function(.v, .n) {
  # https://en.wikipedia.org/wiki/Beta-binomial_distribution
  # Variance equation, solve for alpha when alpha = beta
  .a <- (((.n - 1)/(4 * .v / .n - 1)) - 1) / 2
  return(.a)
}

BB_alphaFromDP <- function(dp, .beta) {
  # Combines formula of BB_alphaFromVar with linear model
  # of variance vs depth under binomial + x^2 error term
  .alpha = (0.25/.beta - 0.25/(.beta * dp) - 1)/2
  return(.alpha)
}

BB_varFromAlpha <- function(.a, .n) {
  # https://en.wikipedia.org/wiki/Beta-binomial_distribution
  # Variance equation, solve for alpha when alpha = beta
  .v <- 0.25 * .n + (0.25 * .n * (.n - 1)) / (2 * .a + 1)
  return(.v)
}

#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
# If needed, load in parental SNPs and calculate depth stats -----
# Otherwise, skip to next section
P1xS288C_SNPs <- ParseParentVCF(P1xS288C_SNPs_file) %>% 
    mutate(Parent = "P1")
  P2xS288C_SNPs <- ParseParentVCF(P2xS288C_SNPs_file) %>% 
    mutate(Parent = "P2")
  intersect_POSi <- intersect(P1xS288C_SNPs$POSi, P2xS288C_SNPs$POSi)
  P1xP2_SNPs <- rbind(P1xS288C_SNPs %>% filter(!POSi %in% intersect_POSi), 
                      P2xS288C_SNPs %>% filter(!POSi %in% intersect_POSi)) %>%
    filter(nchar(REF) == 1 & nchar(ALT) == 1) %>%
    arrange(POSi)

##-----------------------------------------------------------------------------#
## Load in SNP data frame -----

SNPs_all_filename  <- paste0(data_int_dir, "all_BYxRM_SNPs.RData")
load(SNPs_all_filename)

if(!any(colnames(SNPs_merge_finalGT) == "f_Alt")) {
  SNPs_merge_finalGT <- SNPs_merge_finalGT %>% AddDPinfo()
}

if(!any(colnames(SNPs_merge_finalGT) == "Line") |
   !any(colnames(SNPs_merge_finalGT) == "Rep")) {
  SNPs_merge_finalGT <- SNPs_merge_finalGT %>% CategoriesFromID(., ID_pattern, line_incl_tx = line_incl_tx) 
}

SNPs_merge_finalGT <- SNPs_merge_finalGT %>% 
  ungroup() %>%
  filter(QUAL_P1call > 1000 | QUAL_P2call > 1000) %>%
  filter(!Line %in% c(triploid_Lines, no_Anc), !ID %in% c(contaminated, bad_seq))

# anc_ID <- SNPs_merge_finalGT %>% distinct(ID) %>% filter(grepl("00", ID)) %>% pull(ID)

SNPs_merge_finalGT <- SNPs_merge_finalGT %>% mutate(Anc = ID %in% anc_ID)

##-----------------------------------------------------------------------------#
## Get known ancestral heterozygous sites -----

# Calculate site-wise genotype counts
sitewise_GTs <- SNPs_merge_finalGT %>%
  group_by(ID) %>%
  mutate(md = median(Sum_DP_final)) %>%
  mutate(rm = Sum_DP_final > 5 * md) %>% 
  filter(!rm) %>%
  ungroup() %>%
  CalcGenoStats(group = "all", anc_id = anc_ID)

# get known het sites given ancestral and end-point thresholds
known_het_POSi <- sitewise_GTs %>% 
# known_het_POSi_alt <- sitewise_GTs %>% 
                    filter(
                      POSi %in% P1xP2_SNPs$POSi,
                           nHet_anc >= min_anc_het, 
                           fHet_anc == 1,
                           nHet_evo >= min_evo_het) %>% 
                    pull(POSi)

length(known_het_POSi)


##-----------------------------------------------------------------------------#
## Calculate Alt read variance for each depth bin -----

### Hi-conf. het calls -----
DP_n_var <- SNPs_merge_finalGT %>%
# DP_n_var_alt <- SNPs_merge_finalGT %>%
  filter(Rep == "00") %>%
  filter(GT == "0/1", POSi %in% known_het_POSi) %>%
  group_by(ID) %>%
  mutate(rm = Sum_DP_final > 5 * median(Sum_DP_final)) %>% 
  filter(!rm) %>%
  # filter(GT == "0/1", POSi %in% known_het_POSi_alt) %>%
  # mutate(Line = substr(ID, 1, 3)) %>%
  select(POSi, GT, GQ, Alt_DP_final, Sum_DP_final, f_Alt, ID, Line) %>%
  # filter(Sum_DP_final <= 250) %>%
  # group_by(ID, Sum_DP_final) %>%
  group_by(Sum_DP_final) %>%
  summarize(n = n(),
            Sum_DP_mean = mean(Sum_DP_final),
            mean_Alt_DP = mean(Alt_DP_final),
            var_Alt_DP = var(Alt_DP_final),
            var_f_Alt = var(f_Alt)) %>%
  mutate(var_Alt_resid = var_Alt_DP - 0.25 * Sum_DP_final)

### Valid Total depths -----
valid_DP_values <- DP_n_var %>% 
# valid_DP_values_alt <- DP_n_var_alt %>% 
                    filter(n >= min_n, 
                           Sum_DP_mean >= model_min_DP, 
                           Sum_DP_mean <= model_max_DP) %>% 
                    pull(Sum_DP_mean)

### Non-hi-conf het calls -----
DP_n_var_unknown <- SNPs_merge_finalGT %>% 
  filter(GT == "0/1", !POSi %in% known_het_POSi) %>%
  select(POSi, GT, GQ, Alt_DP_final, Sum_DP_final, f_Alt, ID, Line) %>%
  group_by(Sum_DP_final) %>%
  summarize(n = n(),
            Sum_DP_mean = mean(Sum_DP_final),
            mean_Alt_DP = mean(Alt_DP_final),
            var_Alt_DP = var(Alt_DP_final),
            var_f_Alt = var(f_Alt)) %>%
  mutate(var_Alt_resid = var_Alt_DP - 0.25 * Sum_DP_final)

### Valid non-hi-conf. het call Total depths -----
valid_DP_values_unknown <- DP_n_var_unknown %>% 
  # valid_DP_values_unknown <- DP_n_var_alt %>% 
  filter(n >= min_n,
         # n >= min_n/3,
         Sum_DP_mean >= model_min_DP,
         Sum_DP_mean <= model_max_DP,
         Sum_DP_mean <= max(DP_n_var %>% 
                              filter(Sum_DP_final %in% valid_DP_values) %>%
                              pull(Sum_DP_final))) %>% 
  pull(Sum_DP_mean)

#------------------------------------------------------------------------------#
# Load in depth statistics and BB model -----
BB_model_file <- paste0(data_int_dir, "all_BYxRM_hetTrain.RData")
load(BB_model_file)
DP_n_var <- model_list$DP_table
.beta <- model_list$model[1]

#------------------------------------------------------------------------------#
# Alt reads 0.5 * Total depth -----
## Plot Figures S4AB -----

altAlleleDepthVsTotal_hiConf_plot <- DP_n_var %>%
  filter(Sum_DP_mean %in% valid_DP_values) %>%
  # filter(Sum_DP_mean <= 100) %>%
  ggplot(aes(Sum_DP_mean, mean_Alt_DP)) +
  geom_point(size = 1.25, alpha = 0.8) +
  geom_abline(aes(intercept = 0, slope = 0.5), linewidth = 0.15) +
  labs(title = "High Confidence calls", 
       x = "Total read depth bin", y = "Mean alternative allele depth") +
  scale_x_continuous(limits = c(0, 250), breaks = seq(0, 250, 50)) +
  scale_y_continuous(limits = c(0, 125), breaks = seq(0, 125, 25)) + 
  theme(text = element_text(size = 15),
        panel.grid.minor = element_blank())

altAlleleDepthVsTotal_hiConf_plot

ggsave("altAlleleDepthVsTotal_hiConf_plot.pdf", 
       plot = altAlleleDepthVsTotal_hiConf_plot,
       device = "pdf", path = figures_dir,
       width = 6, height = 6, 
       units = "in")

altAlleleDepthVsTotal_lowConf_plot <- DP_n_var_unknown %>%
  filter(Sum_DP_mean %in% valid_DP_values_unknown) %>%
  # filter(Sum_DP_mean <= 100) %>%
  ggplot(aes(Sum_DP_mean, mean_Alt_DP)) +
  geom_point(size = 1.25, alpha = 0.8) +
  geom_abline(aes(intercept = 0, slope = 0.5), linewidth = 0.15) +
  labs(title = "Low Confidence calls", 
       x = "Total read depth bin", y = "Mean alternative allele depth") +
  scale_x_continuous(limits = c(0, 250), breaks = seq(0, 250, 50)) +
  scale_y_continuous(limits = c(0, 125), breaks = seq(0, 125, 25)) + 
  theme(text = element_text(size = 15),
        panel.grid.minor = element_blank())

altAlleleDepthVsTotal_lowConf_plot

ggsave("altAlleleDepthVsTotal_lowConf_plot.pdf", 
       plot = altAlleleDepthVsTotal_lowConf_plot,
       device = "pdf", path = figures_dir,
       width = 6, height = 6, 
       units = "in")

#------------------------------------------------------------------------------#
# If needed, Beta binomial model with quadratic error term -----

var_lm_fix_Binom <- DP_n_var %>%
  filter(Sum_DP_final %in% valid_DP_values) %>%
  mutate(BB_nSq = Sum_DP_final^2 - Sum_DP_final) %>%
  lm(var_Alt_resid ~ 0 + BB_nSq, data = .)

summary(var_lm_fix_Binom)
.beta <- var_lm_fix_Binom$coefficients
# .beta = 0.0025

DP_n_var <- DP_n_var %>% 
  # filter(Sum_DP_final %in% valid_DP_values) %>%
  mutate(pred_Alt_var = 0.25 * Sum_DP_final + .beta * (Sum_DP_final ^ 2 - Sum_DP_final))

var_lm_fix_Binom_unk <- DP_n_var_unknown %>%
  # var_lm_fix_Binom_unk <- DP_n_var_alt %>%
  filter(Sum_DP_final %in% valid_DP_values_unknown) %>%
  # filter(Sum_DP_final %in% valid_DP_values_alt) %>%
  mutate(BB_nSq = Sum_DP_final^2 - Sum_DP_final) %>%
  lm(var_Alt_resid ~ 0 + BB_nSq, data = .)

summary(var_lm_fix_Binom_unk)
.beta_unk = var_lm_fix_Binom_unk$coefficients

DP_n_var_unknown <- DP_n_var_unknown %>% 
  mutate(pred_Alt_var = 0.25 * Sum_DP_final + .beta_unk * (Sum_DP_final ^ 2 - Sum_DP_final))

coeffs <- round(var_lm_fix_Binom$coefficients[1], 6)
.beta <- coeffs[1]
# .beta = 0.00209
Rsq <- round(summary(var_lm_fix_Binom)$adj.r.squared, 3)
# Rsq = 0.90
formula_label <- bquote(y == 0.25*x + .(.beta)*(x^2 - x))
Rsq_label <- bquote(R^2 == .(Rsq))

DP_n_var_combined <- DP_n_var %>%
  filter(Sum_DP_final %in% valid_DP_values) %>%
  mutate(dataset = "known") %>%
  rbind(., DP_n_var_unknown %>%
          filter(Sum_DP_final %in% valid_DP_values) %>%
          mutate(dataset = "unknown")) %>%
  mutate(dataset = factor(dataset, levels = c("known", "unknown")))

#------------------------------------------------------------------------------#
# Plot Figure 3A -----

Alt_var_plot <- DP_n_var_combined %>%
  ggplot(aes(Sum_DP_final, var_Alt_DP)) +
  geom_abline(slope = 0.25, linewidth = 0.5, linetype = "dashed", color = "purple3") +
  annotate(geom = "label", x = 125, y = 300, parse = F, 
           label = deparse(formula_label), label.size = 0, hjust = 0, size = 4) +
  annotate(geom = "label", x = 125, y = 175, parse = T,
           label = deparse(Rsq_label), label.size = 0, hjust = 0, size = 4) +
  geom_point(aes(color = dataset), alpha = 0.7) +
  geom_line(data = DP_n_var %>%
              filter(Sum_DP_final %in% valid_DP_values),
            aes(y = pred_Alt_var), linewidth = 0.75, color = "grey10") +
  scale_color_manual(labels = c("High-confidence sites", "Low-confidence sites"),
                     values = c("grey40", "brown3")) +
  xlim(0, NA) + ylim(0, NA) +
  labs(x = "Total depth bin", y = "Alt. allele depth variance") +
  theme(text = element_text(size = 14),
        panel.grid.minor = element_blank(),
        legend.position = c(0.2, 0.9),
        legend.background = element_rect(fill = "white", color = "white"),
        legend.title = element_blank(),
        legend.text = element_text(size = 11))

Alt_var_plot

ggsave("Alt_var_model.pdf", plot = Alt_var_plot,
       device = "pdf", path = figures_dir,
       width = 8, height = 4.5, 
       units = "in")


Alt_var_plot_zoom <- DP_n_var_combined %>%
  ggplot(aes(Sum_DP_final, var_Alt_DP)) +
  geom_abline(slope = 0.25, linewidth = 0.5, linetype = "dashed", color = "purple3") +
  geom_point(aes(color = dataset), alpha = 0.7, size = 2) +
  geom_line(data = DP_n_var %>%
              filter(Sum_DP_final %in% valid_DP_values),
            aes(y = pred_Alt_var), linewidth = 0.75, color = "grey10") +
  scale_color_manual(labels = c("High-confidence sites", "Low-confidence sites"),
                     values = c("grey40", "brown3")) +
  xlim(0, 75) + ylim(0, 150) +
  theme(text = element_text(size = 24),
        panel.grid.minor = element_blank(),
        axis.title = element_blank(),
        legend.position = "none")
  
Alt_var_plot_zoom

ggsave("Alt_var_model_zoom.pdf", plot = Alt_var_plot_zoom,
       device = "pdf", path = figures_dir,
       width = 6, height = 6, 
       units = "in")

#------------------------------------------------------------------------------#
# Effect of het site thresholds -----
known_het_loose_POSi <- sitewise_GTs %>% 
  filter(
    POSi %in% P1xP2_SNPs$POSi,
    nHet_anc >= round((min_anc_het + 1) * 0.5), 
    fHet_anc >= 0.5,
    nHet_evo >= round(min_evo_het * 0.75)) %>% 
  pull(POSi)

DP_n_var_loose <- SNPs_merge_finalGT %>%
  filter(Rep == "00") %>%
  filter(GT == "0/1", POSi %in% known_het_loose_POSi) %>%
  group_by(ID) %>%
  mutate(md = median(Sum_DP_final)) %>%
  mutate(rm = Sum_DP_final > 5 * md) %>% 
  filter(!rm) %>%
  select(POSi, GT, GQ, Alt_DP_final, Sum_DP_final, f_Alt, ID, Line) %>%
  group_by(Sum_DP_final) %>%
  summarize(n = n(),
            Sum_DP_mean = mean(Sum_DP_final),
            mean_Alt_DP = mean(Alt_DP_final),
            var_Alt_DP = var(Alt_DP_final),
            var_f_Alt = var(f_Alt)) %>%
  mutate(var_Alt_resid = var_Alt_DP - 0.25 * Sum_DP_final)

valid_DP_values_loose <- DP_n_var_loose %>% 
  filter(n >= min_n, 
         Sum_DP_mean >= model_min_DP, 
         Sum_DP_mean <= model_max_DP) %>% 
  pull(Sum_DP_mean)

var_lm_fix_Binom_loose <- DP_n_var_loose %>%
  filter(Sum_DP_final %in% valid_DP_values_loose) %>%
  mutate(BB_nSq = Sum_DP_final^2 - Sum_DP_final) %>%
  lm(var_Alt_resid ~ 0 + BB_nSq, data = .)

summary(var_lm_fix_Binom_loose)
.beta_loose = signif(var_lm_fix_Binom_loose$coefficients, 3)

DP_n_var_loose <- DP_n_var_loose %>% 
  mutate(pred_Alt_var = 0.25 * Sum_DP_final + .beta_loose * (Sum_DP_final ^ 2 - Sum_DP_final))

known_het_stringent_POSi <- sitewise_GTs %>% 
  # known_het_POSi_alt <- sitewise_GTs %>% 
  filter(
    POSi %in% P1xP2_SNPs$POSi,
    nHet_anc >= min_anc_het + 1, 
    fHet_anc == 1,
    nHet_evo >= round(min_evo_het*1.125)) %>% 
  pull(POSi)

DP_n_var_stringent <- SNPs_merge_finalGT %>%
  filter(Rep == "00") %>%
  filter(GT == "0/1", POSi %in% known_het_stringent_POSi) %>%
  group_by(ID) %>%
  mutate(md = median(Sum_DP_final)) %>%
  mutate(rm = Sum_DP_final > 5 * md) %>% 
  filter(!rm) %>%
  select(POSi, GT, GQ, Alt_DP_final, Sum_DP_final, f_Alt, ID, Line) %>%
  group_by(Sum_DP_final) %>%
  summarize(n = n(),
            Sum_DP_mean = mean(Sum_DP_final),
            mean_Alt_DP = mean(Alt_DP_final),
            var_Alt_DP = var(Alt_DP_final),
            var_f_Alt = var(f_Alt)) %>%
  mutate(var_Alt_resid = var_Alt_DP - 0.25 * Sum_DP_final)

valid_DP_values_stringent <- DP_n_var_stringent %>% 
  filter(n >= min_n, 
         Sum_DP_mean >= model_min_DP, 
         Sum_DP_mean <= model_max_DP) %>% 
  pull(Sum_DP_mean)

var_lm_fix_Binom_stringent <- DP_n_var_stringent %>%
  filter(Sum_DP_final %in% valid_DP_values_stringent) %>%
  mutate(BB_nSq = Sum_DP_final^2 - Sum_DP_final) %>%
  lm(var_Alt_resid ~ 0 + BB_nSq, data = .)

summary(var_lm_fix_Binom_stringent)
.beta_stringent = signif(var_lm_fix_Binom_stringent$coefficients, 3)

DP_n_var_stringent <- DP_n_var_stringent %>% 
  mutate(pred_Alt_var = 0.25 * Sum_DP_final + .beta_stringent * (Sum_DP_final ^ 2 - Sum_DP_final))

formula_label_loose <- bquote(y == 0.25*x + .(.beta_loose)*(x^2 + x))
Rsq_label_loose <- bquote(R^2 == 0.894)

formula_label_stringent <- bquote(y == 0.25*x + .(.beta_stringent)*(x^2 + x))
Rsq_label_stringent <- bquote(R^2 == 0.897)

# Plot Figure S5 -----
Alt_var_plot_stringent <- DP_n_var %>%
  filter(Sum_DP_final %in% valid_DP_values) %>%
  mutate(dataset = "Standard") %>%
  rbind(., DP_n_var_stringent %>% 
          filter(Sum_DP_final %in% valid_DP_values_stringent) %>%
          mutate(dataset = "Stringent")) %>%
  rbind(., DP_n_var_loose %>% 
          filter(Sum_DP_final %in% valid_DP_values_loose) %>%
          mutate(dataset = "Loose")) %>%
  mutate(dataset = factor(dataset, c("Standard", "Loose", "Stringent"))) %>%
  ggplot(aes(Sum_DP_final, var_Alt_DP, color = dataset, linetype = dataset)) +
  annotate(geom = "label", x = 140, y = 50, parse = T,
           label = deparse(formula_label), label.size = 0, hjust = 0, size = 4) +
  annotate(geom = "label", x = 140, y = 40, parse = T,
           label = deparse(Rsq_label), label.size = 0, hjust = 0, size = 4) +
  annotate(geom = "label", x = 100, y = 155, parse = T,
           label = deparse(formula_label_loose), label.size = 0, hjust = 0,
           size = 4, color= "purple2") +
  annotate(geom = "label", x = 100, y = 145, parse = T,
           label = deparse(Rsq_label_loose), label.size = 0, hjust = 0,
           size = 4, color= "purple2") +
  annotate(geom = "label", x = 55, y = 95, parse = T,
           label = deparse(formula_label_stringent), label.size = 0, hjust = 0, 
           size = 4, color= "cyan3") +
  annotate(geom = "label", x = 55, y = 85, parse = T, 
           label = deparse(Rsq_label_stringent), label.size = 0, hjust = 0, 
           size = 4, color= "cyan3") +
  geom_point(alpha = 0.7) +
  geom_line(aes(y = pred_Alt_var), linewidth = 1.5) +
  scale_color_manual(values = c("grey40", "purple2", "cyan3"), name = "Thresholds") +
  scale_linetype_manual(values = c(1, 2, 2), name = "Thresholds") +
  labs(x = "Total depth bin", y = "Alt. allele depth variance") +
  theme(text = element_text(size = 15),
        panel.grid.minor = element_blank(),
        axis.title = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.15, 0.8),
        legend.background = element_rect(fill = "white", color = "white"))

Alt_var_plot_stringent

ggsave("Alt_var_plot_stringent.pdf", plot = Alt_var_plot_stringent,
       device = "pdf", path = figures_dir,
       width = 6, height = 6, 
       units = "in", dpi = 600)

#------------------------------------------------------------------------------#
# Compare alt read support with models -----
.alpha <- ((1 / .beta) - 4) / 8
a_in <- .alpha
DP_n_var <- DP_n_var %>% 
  ungroup() %>%
  mutate(
    BB_thresh_predVar_hi = 
      sapply(Sum_DP_mean, 
             function(x) qbetabinom(.x = x, .size = x, 
                                    .alpha = a_in, .beta = a_in, .p = 0.975)),
    BB_thresh_predVar_lo = 
      sapply(Sum_DP_mean, 
             function(x) qbetabinom(.x = x, .size = x, 
                                    .alpha = a_in, .beta = a_in, .p = 0.025)))



binom_pmf <- function(k, .n, .p) {
  np_comb <- factorial(.n)/(factorial(k) * factorial(.n - k))
  Pr <- np_comb * (.p ^ k) * (1 - .p) ^ (.n - k)
  return(Pr)
}

# sum_dps <- c(10, 25, 50, 75, 100, 125)
sum_dps <- c(50, 100, 150)
binom_df <- data.frame(NULL)
for(sum_dp in sum_dps) {
# sum_dp <- 10
  binom_sub_df <- data.frame(Sum_DP_final = sum_dp, Alt_DP_final = 0:sum_dp, 
                             Pr = binom_pmf(0:sum_dp, sum_dp, 0.5))
  binom_df <- rbind(binom_df, binom_sub_df)
}


betabinom_df <- data.frame(NULL)
for(sum_dp in sum_dps) {
  # sum_dp <- 10
  betabinom_sub_df <- data.frame(Sum_DP_final = sum_dp, Alt_DP_final = 0:sum_dp, 
                                 Pr = dbetabinom(0:sum_dp, size = sum_dp, shape1 = .alpha, shape2 = .alpha))
  betabinom_df <- rbind(betabinom_df, betabinom_sub_df)
}

n_Alt_df <- SNPs_merge_finalGT %>%
  filter(GT == "0/1",
         Sum_DP_final %in% sum_dps) %>%
  mutate(known = (Rep == "00" & POSi %in% known_het_POSi)) %>%
  group_by(known, Sum_DP_final) %>%
  reframe(DataHist(Alt_DP_final, 0:Sum_DP_final[1])) %>%
  group_by(known, Sum_DP_final) %>%
  mutate(f = counts/sum(counts),
         .x = mids + (known - 0.5)/2)

conf_intervals <- DP_n_var %>% 
  filter(Sum_DP_final %in% sum_dps) %>%
  select(Sum_DP_final, BB_thresh_predVar_hi, BB_thresh_predVar_lo) %>%
  rename(hi = BB_thresh_predVar_hi, lo = BB_thresh_predVar_lo)

# Plot Figure S4C -----

n_Alt_plot_list <- list()
for(sum_dp in sum_dps) {
  # sum_dp <- sum_dps[4]
  i <- which(sum_dps == sum_dp)
  n_Alt_plot <- n_Alt_df %>%
      filter(Sum_DP_final == sum_dp) %>%
    mutate(site_state = ifelse(known, "High Confidence", "Low Confidence")) %>%
    ggplot(aes(bins, f)) + 
    geom_col(aes(fill = site_state, color = site_state), 
             alpha = 0.5, linewidth = 0.3) +
    geom_vline(data = conf_intervals %>% filter(Sum_DP_final == sum_dp), 
               aes(xintercept = hi + 0.5), 
               color = "dodgerblue", linetype = "dashed", linewidth = 0.75) +
    geom_vline(data = conf_intervals %>% filter(Sum_DP_final == sum_dp), 
               aes(xintercept = lo - 0.5),  
               color = "dodgerblue", linetype = "dashed", linewidth = 0.75) +
    geom_line(data = binom_df %>%
                filter(Sum_DP_final == sum_dp), aes(Alt_DP_final, Pr),
              linewidth = 0.75, color = "purple2") +
    geom_line(data = betabinom_df %>%
                filter(Sum_DP_final == sum_dp), aes(Alt_DP_final, Pr),
              linewidth = 0.75, color = "dodgerblue") +
    scale_x_continuous(limits = c(0, sum_dp + 0.5),
                       breaks = seq(0, sum_dp, 25),
                       name = "Alternative allele depth") +
    scale_color_manual(values = c("grey30", "brown4")) +
    scale_fill_manual(values = c("grey50", "brown3")) +
    ylab("Fraction of heterozygous calls") +
    labs(title = paste0("Read depth = ", sum_dp)) +
    facet_wrap(~site_state, ncol = 1) +
    theme(text = element_text(size = 15),
          title = element_text(size = 13),
          panel.grid.minor = element_blank(),
          strip.text = element_blank(),
          legend.position = ifelse(i == 3, "inside", "none"),
          legend.position.inside = c(0.8, 0.95),
          legend.title = element_blank(),
          legend.text = element_text(size = 9),
          legend.background = element_rect(fill = "white", color = "white")) 
  
  n_Alt_plot_list[[i]] <- n_Alt_plot
}

combined_n_Alt_plots <- n_Alt_plot_list[[1]] + 
  n_Alt_plot_list[[2]] +
  n_Alt_plot_list[[3]] +
  # n_Alt_plot_list[[4]] +
  # n_Alt_plot_list[[5]] +
  # n_Alt_plot_list[[6]] +
  plot_layout(ncol = 3, 
              # guides = "collect", 
              axis_titles = "collect")
combined_n_Alt_plots

ggsave("Alt_dist_HighVsloConf.pdf", plot = combined_n_Alt_plots,
       device = "pdf", path = figures_dir,
       width = 11, height = 8.5, 
       units = "in")

