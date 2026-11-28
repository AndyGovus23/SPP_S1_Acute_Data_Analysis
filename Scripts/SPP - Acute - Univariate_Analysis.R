# Load packages -----------------------------------------------------------
library(tidyverse)
library(tidyplots)
library(patchwork)
library(nlme)
library(emmeans)


# Load data ---------------------------------------------------------------

# Read in named data (long)
long_named_data <- readr::read_csv("Data/SPP_S1 - long_named_filtered_data_asca.csv") %>% 
  mutate(variable = make.names(variable), 
         session = case_when(
           session == "Session 1" ~ "SWIM1", 
           session == "Session 2" ~ "SWIM2", 
           TRUE ~ session
         ))


# Clean & process data ----------------------------------------------------
metabolites <- unique(long_named_data$variable)
timepoint_levels <- c("Pre", "Post", "8 h post", "22 h post")
session_levels <- c("Control", "SWIM1", "SWIM2") 

# Pivot from long to wide
wide_named_data <- long_named_data %>% 
  mutate(session = factor(session, levels = session_levels), 
         sample_time = factor(sample_time, levels = timepoint_levels)) %>% 
  select(subject_id, session, sample_time, variable, value) %>% 
  pivot_wider(names_from = variable, values_from = value)


# Set up where results will be stored -------------------------------------
lmm_df <- data.frame(measure = character(), 
                     pval_time = numeric(), 
                     pval_session = numeric(), 
                     pval_int = numeric(), 
                     stringsAsFactors = FALSE)

emm_list <- list()


# Iterate over each metabolite --------------------------------------------
for (i in metabolites){
  print(i)
  
  ml <- as.formula(paste(i, "~ sample_time * session"))
  
  m1.nlme <- tryCatch({
    lme(ml, random = ~1|subject_id, 
        weights = varIdent(form = ~1|sample_time), 
        data = wide_named_data, 
        na.action = na.exclude)
  }, error = function(e){
    message("Error fitting model for variable ", i, ": ", e)
    return(NULL)
  })
  
  if(is.null(m1.nlme)) next
  
  # Omnibus ANOVA p-values 
  m1.nlme_anova <- anova(m1.nlme)
  pval_time    <- m1.nlme_anova$`p-value`[2]
  pval_session <- m1.nlme_anova$`p-value`[3]
  pval_int     <- m1.nlme_anova$`p-value`[4]
  
  lmm_df <- rbind(lmm_df, data.frame(measure = i,
                                     pval_time = pval_time,
                                     pval_session = pval_session,
                                     pval_int = pval_int,
                                     stringsAsFactors = FALSE))
  
  # Estimated marginal means at each timepoint x session
  emm <- emmeans(m1.nlme, specs = ~ sample_time * session)
  emm_list[[i]] <- as.data.frame(emm) %>% mutate(measure = i)
}


# Combine results across metabolites --------------------------------------

# Omnibus p-values with FDR correction
lmm_df$pval_time_fdr <- p.adjust(lmm_df$pval_time, method = "BH")
lmm_df$pval_session_fdr <- p.adjust(lmm_df$pval_session, method = "BH")
lmm_df$pval_int_fdr <- p.adjust(lmm_df$pval_int, method = "BH")

# Round to fixed number of decimal places
lmm_df <- lmm_df %>% 
  mutate(across(starts_with("pval"), ~round(.x, 4)))

# Combine all stored emmeans into one long data frame 
emm_df <- bind_rows(emm_list)

# Keep only metabolites with a significant interaction after FDR correction
sig_metabolites <- lmm_df %>% 
  filter(pval_int_fdr < 0.05)


# # SENSITIVITY CHECKS for the univariate analysis --------------------------
# 
# fit_one <- function(i, dat, random = ~ 1 | subject_id) {
#   ml <- as.formula(paste(i, "~ sample_time * session"))
#   tryCatch(
#     lme(ml, random = random,
#         weights = varIdent(form = ~ 1 | sample_time),
#         data = dat, na.action = na.exclude,
#         control = lmeControl(opt = "optim")),
#     error = function(e) NULL)
# }
# 
# # log2 version of the data (non-positive values become NA)
# wide_log <- wide_named_data %>%
#   mutate(across(all_of(metabolites), ~ ifelse(.x > 0, log2(.x), NA_real_)))
# 
# 
# # CHECK 1 - are the residuals skewed on the raw scale, and does log2 fix it?
# skew <- function(x) { x <- x[!is.na(x)]; mean((x - mean(x))^3) / sd(x)^3 }
# 
# resid_skew <- map_dfr(metabolites, function(i) {
#   m_raw <- fit_one(i, wide_named_data)
#   m_log <- fit_one(i, wide_log)
#   tibble(measure  = i,
#          skew_raw = if (is.null(m_raw)) NA_real_ else skew(resid(m_raw, type = "normalized")),
#          skew_log2 = if (is.null(m_log)) NA_real_ else skew(resid(m_log, type = "normalized")))
# })
# 
# resid_skew %>%
#   summarise(median_abs_skew_raw  = median(abs(skew_raw), na.rm = TRUE),
#             median_abs_skew_log2 = median(abs(skew_log2), na.rm = TRUE),
#             pct_abs_skew_gt1_raw  = 100 * mean(abs(skew_raw) > 1, na.rm = TRUE),
#             pct_abs_skew_gt1_log2 = 100 * mean(abs(skew_log2) > 1, na.rm = TRUE))
# 
# # Look at a few directly (e.g. the most skewed raw-scale metabolites)
# worst <- resid_skew %>% arrange(desc(abs(skew_raw))) %>% slice(1:3) %>% pull(measure)
# for (i in worst) {
#   m <- fit_one(i, wide_named_data)
#   qqnorm(resid(m, type = "normalized"), main = paste("Raw:", i)); qqline(resid(m, type = "normalized"))
# }
# 
# 
# # CHECK 2 - do the interaction results change on the log2 scale?
# int_p_log <- map_dfr(metabolites, function(i) {
#   m <- fit_one(i, wide_log)
#   if (is.null(m)) return(NULL)
#   tibble(measure = i, pval_int_log2 = anova(m)$`p-value`[4])
# }) %>%
#   mutate(pval_int_log2_fdr = p.adjust(pval_int_log2, method = "BH"))
# 
# sig_raw  <- lmm_df %>% filter(pval_int_fdr < 0.05) %>% pull(measure)
# sig_log2 <- int_p_log %>% filter(pval_int_log2_fdr < 0.05) %>% pull(measure)
# 
# c(n_raw = length(sig_raw),
#   n_log2 = length(sig_log2),
#   n_both = length(intersect(sig_raw, sig_log2)))
# 
# setdiff(sig_raw, sig_log2)    # significant only on the raw scale
# setdiff(sig_log2, sig_raw)    # significant only on the log2 scale
# 
# 
# # CHECK 3 - random-effects structure for the significant metabolites
# cmp_random <- map_dfr(sig_metabolites$measure, function(i) {
#   m1 <- fit_one(i, wide_named_data, ~ 1 | subject_id)
#   m2 <- fit_one(i, wide_named_data, ~ 1 | subject_id/session)
#   if (is.null(m1) || is.null(m2)) return(NULL)
#   tibble(measure = i,
#          AIC_id         = AIC(m1),
#          AIC_id_session = AIC(m2),
#          p_int_id         = anova(m1)$`p-value`[4],
#          p_int_id_session = anova(m2)$`p-value`[4])
# })
# 
# cmp_random %>%
#   summarise(n_compared = n(),
#             n_better_with_session = sum(AIC_id_session < AIC_id),
#             n_still_p_lt_0.05 = sum(p_int_id_session < 0.05))


# Display names -----------------------------------------------------------

pretty_names <- c(
  # Acylcarnitines
  carnitine = "carnitine",
  l_acetylcarnitine_car_2_0 = "acetylcarnitine (C2:0)", 
  propionylcarnitine_car_3_0 = "propionylcarnitine (C3:0)", 
  butyryl_isobutyrylcarnitine_car_4_0 = "butyryl/isobutyrylcarnitine (C4:0)", 
  X3_hydroxybutyrylcarnitine_car_4_0_oh = "3-hydroxybutyrylcarnitine (C4:0-OH)", 
  tiglylcarnitine_car_5_1 = "tiglylcarnitine (C5:1)", 
  isovaleryl_valeryl_2_methylbutyryl_carnitine_car_5_0 = "isovaleryl/valeryl/2-methylbutyrylcarnitine (C5:0)", 
  glutarylcarnitine_car_5_0_dc = "glutarylcarnitine (C5:0-DC)", 
  hexanoylcarnitine_car_6_0 = "hexanoylcarnitine (C6:0)", 
  X2_octenoylcarnitine_car_8_1 = "trans-2-octenoylcarnitine (C8:1)", 
  octanoylcarnitine_car_8_0 = "octanoylcarnitine (C8:0)", 
  decanoylcarnitine_car_10_0 = "decanoylcarnitine (C10:0)", 
  decenoylcarnitine_car_10_1 = "decenoylcarnitine (C10:1)", 
  hydroxydecanoylcarnitine_car_10_0_oh = "hydroxydecanoylcarnitine (C10:0-OH)", 
  lauroylcarnitine_car_12_0 = "lauroylcarnitine (C12:0)", 
  dodecenoylcarnitine_car_12_1 = "dodecenoylcarnitine (C12:1)", 
  tetradecanoylcarnitine_car_14_0 = "tetradecanoylcarnitine (C14:0)", 
  tetradecenoylcarnitine_car_14_1 = "tetradecenoylcarnitine (C14:1)", 
  tetradecadienoylcarnitine_car_14_2 = "tetradecadienoylcarnitine (C14:2)", 
  palmitoylcarnitine_car_16_0 = "palmitoylcarnitine (C16:0)", 
  hexadecenoylcarnitine_car_16_1 = "hexadecenoylcarnitine (C16:1)", 
  stearoylcarnitine_car_18_0 = "stearoylcarnitine (C18:0)", 
  octadecenoylcarnitine_car_18_1 = "octadecenoylcarnitine (C18:1)", 
  octadecadienoylcarnitine_car_18_2 = "octadecadienoylcarnitine (C18:2)",
  # Amino acids
  arginine = "arginine", 
  citrulline = "citrulline", 
  homoarginine = "homoarginine", 
  l_histidine = "histidine", 
  l_alanine = "alanine", 
  l_glutamine = "glutamine", 
  l_methionine = "methionine", 
  l_phenylalanine = "phenylalanine",
  tryptophan = "tryptophan", 
  l_kynurenine = "kynurenine", 
  l_homoserine = "homoserine", 
  l_norleucine = "norleucine",
  d_serine = "serine", 
  d_cysteine = "cysteine", 
  l_cystine = "cystine", 
  o_tyrosine = "tyrosine", 
  n_acetyl_l_arginine = "n-acetyl-l-arginine (NA-Arg)",
  symmetric_dimethylarginine = "symmetric dimethylarginine (SDMA)", 
  glutamic_acid_1_3_nph_carbonyl_carboxy_phospho = "glutamic acid",
  n_methyl_a_aminoisobutyric_acid = "n-methyl-alpha-aminoisobutyric acid (MeAIB)",
  # TCA intermediates
  cis_aconitic_acid_1_3_nph_carbonyl_carboxy_phospho = "cis-aconitic acid", 
  succinic_acid_2x_3_nph = "succinic acid", 
  malic_acid_2_3_nph_carbonyl_carboxy_phospho = "malic acid", 
  pyruvic_acid_2x_3_nph = "pyruvic acid",
  lactic_acid_1x_3_nph = "lactic acid", 
  hydroxypropionic_acid = "hydroxypropionic acid", 
  citraconic_acid_1_3_nph_carbonyl_carboxy_phospho = "citraconic acid",
  succinylacetone = "succinylacetone",
  # Fatty acids
  X12_hydroxydodecanoic_acid = "12-hydroxydodecanoic acid (C12:0-OH)", 
  X5_hydroxydecanoate = "5-hydroxydecanoate (C10:0-OH)", 
  X2_hydroxyhexadecanoic_acid = "2-hydroxyhexadecanoic acid (C16:0-OH)",
  myristic_acid = "myristic acid (C14:0)", 
  heptadecanoic_acid = "heptadecanoic acid (C17:0)", 
  linoleic_acid = "linoleic acid (C18:2)", 
  elaidic_acid = "elaidic acid (trans-C18:1)",
  ricinoleic_acid = "ricinoleic acid (C18:1-OH)", 
  nonadecanoic_acid = "nonadecanoic acid (C19:0)", 
  phytanic_acid = "phytanic acid (C20:0)", 
  pinolenic_acid = "pinolenic acid (C18:3)",
  X4z_7z_10z_13z_16z_19z_4_7_10_13_1_6_19_docosahexaenoic_acid = "docosahexaenoic acid (DHA, C22:6)", 
  behenic_acid = "behenic acid (C22:0)", 
  tricosanoic_acid = "tricosanoic acid (C23:0)", 
  nervonic_acid = "nervonic acid (C24:1)", 
  tetracosanoic_acid = "tetracosanoic acid (C24:0)", 
  pentacosanoic_acid = "pentacosanoic acid (C25:0)", 
  hexacosanoic_acid = "hexacosanoic acid (C26:0)"
)


# Post Hoc Contrasts + Fold Changes ---------------------------------------

sig_list <- sig_metabolites$measure

ph_within <- list()   # (a) each post time point vs Pre, within each session
ph_vs_con <- list()   # (b) SWIM1 / SWIM2 vs Control at each time point
ph_did    <- list()   # (c) change from Pre in SWIM1 / SWIM2 vs change in Control
ph_fc     <- list()   # fold change (post / pre) within each session

for (i in sig_list) {
  cat("Post hoc for:", i, "\n")
  
  ml <- as.formula(paste(i, "~ sample_time * session"))
  
  m <- tryCatch({
    lme(ml, random = ~1 | subject_id,
        weights = varIdent(form = ~1 | sample_time),
        data = wide_named_data,
        na.action = na.exclude)
  }, error = function(e) {
    message("Error fitting model for ", i, ": ", e$message)
    return(NULL)
  })
  if (is.null(m)) next
  
  # (a) Post vs Pre within each session (mean difference, raw units)
  a <- contrast(emmeans(m, ~ sample_time | session), method = "trt.vs.ctrl", ref = 1)
  ph_within[[i]] <- as.data.frame(summary(a, infer = TRUE, adjust = "none")) %>%
    mutate(measure = i)
  
  # (b) Session vs Control at each time point
  b <- contrast(emmeans(m, ~ session | sample_time), method = "trt.vs.ctrl", ref = 1)
  ph_vs_con[[i]] <- as.data.frame(summary(b, infer = TRUE, adjust = "none")) %>%
    mutate(measure = i)
  
  # (c) Difference in change from Pre: (post - pre) in SWIM minus (post - pre) in Control
  cc <- contrast(emmeans(m, ~ sample_time * session),
                 interaction = c("trt.vs.ctrl", "trt.vs.ctrl"))
  ph_did[[i]] <- as.data.frame(summary(cc, infer = TRUE, adjust = "none")) %>%
    mutate(measure = i)
  
  # Fold change (post / pre) within each session, with 95% CI
  # (EMMs re-gridded to the log scale so contrasts become ratios; needs EMMs > 0)
  ph_fc[[i]] <- tryCatch({
    emm_log <- regrid(emmeans(m, ~ sample_time | session), transform = "log")
    f <- contrast(emm_log, method = "trt.vs.ctrl", ref = 1)
    as.data.frame(summary(f, infer = TRUE, type = "response", adjust = "none")) %>%
      mutate(measure = i)
  }, error = function(e) NULL)
}

# Benjamini-Hochberg within each contrast family, across all metabolites x contrasts
posthoc_within <- bind_rows(ph_within) %>% mutate(p_adj_BH = p.adjust(p.value, method = "BH"))
posthoc_vs_con <- bind_rows(ph_vs_con) %>% mutate(p_adj_BH = p.adjust(p.value, method = "BH"))
posthoc_did    <- bind_rows(ph_did)    %>% mutate(p_adj_BH = p.adjust(p.value, method = "BH"))
posthoc_fc     <- bind_rows(ph_fc)     %>% mutate(p_adj_BH = p.adjust(p.value, method = "BH"))

# How many metabolites fitted / returned fold changes (compare with length(sig_list))
length(sig_list); n_distinct(posthoc_within$measure); n_distinct(posthoc_fc$measure)

# metabolites changed from Pre, by session and time point
posthoc_within %>%
  filter(p_adj_BH < 0.05) %>%
  count(session, contrast, name = "n_metabolites")

# metabolites differing from Control, by time point
posthoc_vs_con %>%
  filter(p_adj_BH < 0.05) %>%
  count(sample_time, contrast, name = "n_metabolites")

# metabolites whose change from Pre differs from Control
posthoc_did %>%
  filter(p_adj_BH < 0.05) %>%
  count(across(ends_with("trt.vs.ctrl")), name = "n_metabolites")

# Supplementary table: fold change (post/pre) with CIs and adjusted P
fc_supp <- posthoc_fc %>%
  mutate(metabolite = coalesce(unname(pretty_names[measure]), measure)) %>%
  select(metabolite, session, contrast, fold_change = ratio,
         lower_CL = lower.CL, upper_CL = upper.CL, p_adj_BH) %>%
  arrange(metabolite, session, contrast)

fc_supp %>% print(n = 20)

# Largest fold changes for the abstract (SWIM sessions only)
fc_supp %>%
  filter(session != "Control") %>%
  arrange(desc(abs(log(fold_change)))) %>%
  print(n = 15)

write_csv(posthoc_within, "Data/posthoc_post_vs_pre_by_session.csv")
write_csv(posthoc_vs_con, "Data/posthoc_session_vs_control.csv")
write_csv(posthoc_did,    "Data/posthoc_change_vs_control.csv")
write_csv(fc_supp,        "Data/fold_change_supplementary_table.csv")


# Metabolite families -----------------------------------------------------

acylcarnities <- c("carnitine", "l_acetylcarnitine_car_2_0", "propionylcarnitine_car_3_0",
                   "butyryl_isobutyrylcarnitine_car_4_0", "X3_hydroxybutyrylcarnitine_car_4_0_oh",
                   "tiglylcarnitine_car_5_1", "isovaleryl_valeryl_2_methylbutyryl_carnitine_car_5_0",
                   "glutarylcarnitine_car_5_0_dc", "hexanoylcarnitine_car_6_0", "X2_octenoylcarnitine_car_8_1",
                   "octanoylcarnitine_car_8_0", "decanoylcarnitine_car_10_0", "decenoylcarnitine_car_10_1",
                   "hydroxydecanoylcarnitine_car_10_0_oh", "lauroylcarnitine_car_12_0", "dodecenoylcarnitine_car_12_1",
                   "tetradecanoylcarnitine_car_14_0", "tetradecenoylcarnitine_car_14_1", "tetradecadienoylcarnitine_car_14_2", 
                   "hexadecenoylcarnitine_car_16_1", "palmitoylcarnitine_car_16_0", "octadecenoylcarnitine_car_18_1",
                   "octadecadienoylcarnitine_car_18_2", "stearoylcarnitine_car_18_0")

fatty_acids <- c("X12_hydroxydodecanoic_acid", "X5_hydroxydecanoate", "X2_hydroxyhexadecanoic_acid",
                 "myristic_acid", "heptadecanoic_acid", "linoleic_acid", "elaidic_acid",
                 "ricinoleic_acid", "nonadecanoic_acid", "phytanic_acid", "pinolenic_acid",
                 "X4z_7z_10z_13z_16z_19z_4_7_10_13_1_6_19_docosahexaenoic_acid", "behenic_acid", 
                 "tricosanoic_acid", "nervonic_acid", "tetracosanoic_acid", "pentacosanoic_acid", "hexacosanoic_acid")

amino_acid <- c("arginine", "citrulline", "homoarginine", "histidine", "l_histidine",
                "l_alanine", "l_glutamine", "l_methionine", "phenylalanine", "l_phenylalanine",
                "tryptophan", "l_tryptophan", "l_kynurenine", "l_homoserine", "l_norleucine",
                "d_serine", "d_cysteine", "l_cystine", "o_tyrosine", "n_acetyl_l_arginine",
                "symmetric_dimethylarginine", "glutamic_acid_1_3_nph_carbonyl_carboxy_phospho",
                "n_methyl_a_aminoisobutyric_acid")

tca_intermediates <- c("cis_aconitic_acid_1_3_nph_carbonyl_carboxy_phospho", "cis_aconitic_acid_3_3_nph_carbonyl_carboxy_phospho",
                       "succinic_acid_1_3_nph_carbonyl_carboxy_phospho", "succinic_acid_2_3_nph_carbonyl_carboxy_phospho",
                       "succinic_acid_2x_3_nph", "malic_acid_2_3_nph_carbonyl_carboxy_phospho", "pyruvic_acid_2x_3_nph",
                       "lactic_acid_1x_3_nph", "hydroxypropionic_acid", "citraconic_acid_1_3_nph_carbonyl_carboxy_phospho",
                       "citraconic_acid_2_3_nph_carbonyl_carboxy_phospho", "succinylacetone")


# Heatmaps ----------------------------------------------------------------

# Family lookup
family_lookup <- bind_rows(
  data.frame(measure = acylcarnities, family = "Acylcarnitines"), 
  data.frame(measure = fatty_acids, family = "Fatty acids"), 
  data.frame(measure = amino_acid, family = "Amino acids"), 
  data.frame(measure = tca_intermediates, family = "TCA intermediates")
)

# Join family + FDR p-value onto all emmeans results (not just significant ones)
emm_df_all <- emm_df %>% 
  left_join(family_lookup, by = "measure") %>% 
  filter(!is.na(family)) %>% 
  left_join(lmm_df %>% select(measure, pval_int_fdr), by = "measure") %>% 
  group_by(measure) %>% 
  mutate(emmean_z = as.numeric(scale(emmean))) %>% 
  ungroup() %>% 
  mutate(measure_pretty = coalesce(unname(pretty_names[measure]), measure),
         measure_label  = measure_pretty)

# Check which metabolites still need a display name
setdiff(unique(emm_df_all$measure), names(pretty_names))

# Order metabolites within a family by clustering similarity of their pattern
order_within_family <- function(df) {
  wide_mat <- df %>%
    distinct(measure, sample_time, session, emmean_z) %>%
    unite(cell, sample_time, session) %>%
    pivot_wider(names_from = cell, values_from = emmean_z) %>%
    column_to_rownames("measure") %>%
    as.matrix()
  hc <- hclust(dist(wide_mat))
  rownames(wide_mat)[hc$order]
}

# Shared colour limits
z_lim <- max(abs(emm_df_all$emmean_z), na.rm = TRUE)

# Heatmap for a single family, using ALL its metabolites
heatmap_plot <- function(fam_name) {
  df <- emm_df_all %>% filter(family == fam_name)
  ord <- order_within_family(df)
  df <- df %>% mutate(measure_label = factor(measure_label, 
                                             levels = measure_label[match(ord, measure)]))
  
  # Append a star to labels of significant metabolites
  sig_lookup <- df %>% 
    distinct(measure_label, pval_int_fdr) %>% 
    mutate(star_label = if_else(pval_int_fdr < 0.05, 
                                paste0(measure_label, " \u2731"),   # ✱ heavy asterisk
                                as.character(measure_label)))
  
  df %>% 
    ggplot(aes(x = sample_time, y = measure_label, fill = emmean_z)) + 
    geom_tile(color = "white", linewidth = 0.3) +
    facet_grid(~session) +
    scale_fill_gradient2(low = "#2e5597", mid = "white", high = "#fb495c", 
                         midpoint = 0, 
                         limits = c(-z_lim, z_lim), 
                         name = "Z-scored\nEMM") + 
    scale_y_discrete(labels = function(x) sig_lookup$star_label[match(x, sig_lookup$measure_label)]) + 
    labs(title = fam_name, x = NULL, y = NULL) +
    theme(plot.background = element_blank(),
          panel.background = element_blank(),
          plot.title = element_text(size = 24, face = "italic"), 
          axis.ticks = element_blank(),
          axis.text.y = element_text(size = 14), 
          axis.text.x = element_text(size = 14, angle = 90, hjust = 1, vjust = 0.5), 
          legend.title = element_text(size = 14), 
          legend.text = element_text(size = 14), 
          strip.background = element_rect(fill = "#cdc9c9"), 
          strip.text = element_text(size = 16, face = "bold"))
}

# Generate one family's heatmap at a time
acylcarnitine_heatmap <- heatmap_plot("Acylcarnitines")
ggsave("Images/acylcarnitine_heatmap.png", acylcarnitine_heatmap, 
       width = 10, height = 6.5, units = "in", dpi = 600)

fatty_acid_heatmap <- heatmap_plot("Fatty acids")
ggsave("Images/ffa_heatmap.png", fatty_acid_heatmap, 
       width = 10, height = 5, units = "in", dpi = 600)

amino_acid_heatmap <- heatmap_plot("Amino acids")
ggsave("Images/aa_heatmap.png", amino_acid_heatmap, 
       width = 10, height = 6, units = "in", dpi = 600)

tca_intermediates_heatmap <- heatmap_plot("TCA intermediates")
ggsave("Images/tca_heatmap.png", tca_intermediates_heatmap, 
       width = 10, height = 4, units = "in", dpi = 600)

# Put plots into 2 figures

# Figure 1: Acylcarnitines + Amino acids (side by side)
fig1 <- (acylcarnitine_heatmap | amino_acid_heatmap) +
  plot_layout(guides = "collect") & 
  plot_annotation(tag_levels = "A") & 
  theme(plot.tag = element_text(size = 24, face = 'bold'))

# Figure 2: Fatty acids + TCA intermediates (side by side)
fig2 <- (fatty_acid_heatmap | tca_intermediates_heatmap) +
  plot_layout(guides = "collect") & 
  plot_annotation(tag_levels = "A") & 
  theme(plot.tag = element_text(size = 24, face = "bold"))

# 9 x 5.6 in leaves room for a 3-line caption on a landscape letter page
# with 1 in margins (usable area is 9 x 6.5 in)
ggsave("Images/fig_acyl_aa.png", fig1, width = 18, height = 8, dpi = 600)
ggsave("Images/fig_fa_tca.png",  fig2, width = 18, height = 8, dpi = 600)



# --------------------------------------------------------------------------- #
### LT1 & LT2 ONLY - difference between sessions ###
# --------------------------------------------------------------------------- #

# Load & clean data
step_test_df <- read_csv("Data/SPP_S1 - stepTestData.csv")

females <- c("Lily Koch", "Semra Olowoniyi", "Aleisha Clark", "Madison Brand", 
             "Makayla Larkin")

step_test_df <- step_test_df %>% 
  mutate(sex = if_else(Swimmer %in% females, "Female", "Male"), 
         Session = as.character(Session)) %>% 
  mutate(Session = case_when(
    Session == "1" ~ "SWIM1", 
    Session == "2" ~ "SWIM2", 
    TRUE ~ Session
  ))

step_test_df$Date <- as.Date(step_test_df$Date, format = "%d/%m/%Y")

lt_df <- step_test_df %>%
  filter(Session %in% c("SWIM1", "SWIM2")) %>%
  rename(LT1 = `LT1 Speed (m/s)`, LT2 = `LT2 Speed (m/s)`) %>%
  distinct(Swimmer, Session, sex, LT1, LT2) %>%
  mutate(Swimmer = factor(Swimmer),
         Session = factor(Session, levels = c("SWIM1", "SWIM2")),
         sex     = factor(sex))

lt_df %>% count(Swimmer, Session) %>% filter(n > 1)   # zero rows expected
summary(lt_df)

# ---------- PRIMARY: Session + sex ----------
m_lt1 <- lme(LT1 ~ Session + sex, random = ~ 1 | Swimmer, data = lt_df, na.action = na.omit)
m_lt2 <- lme(LT2 ~ Session + sex, random = ~ 1 | Swimmer, data = lt_df, na.action = na.omit)

anova(m_lt1, type = "marginal")
anova(m_lt2, type = "marginal")

em1 <- pairs(emmeans(m_lt1, ~ Session)); em1; confint(em1)
em2 <- pairs(emmeans(m_lt2, ~ Session)); em2; confint(em2)

# Holm across the two thresholds
p.adjust(c(LT1 = summary(em1)$p.value, LT2 = summary(em2)$p.value), "holm")

# ---------- SECONDARY: Session * sex ----------
m_lt1_int <- lme(LT1 ~ Session * sex, random = ~ 1 | Swimmer, data = lt_df, na.action = na.omit)
m_lt2_int <- lme(LT2 ~ Session * sex, random = ~ 1 | Swimmer, data = lt_df, na.action = na.omit)

anova(m_lt1_int, type = "marginal")   # read the Session:sex row only
anova(m_lt2_int, type = "marginal")

# Exploratory: session difference within each sex
pairs(emmeans(m_lt1_int, ~ Session | sex)); confint(pairs(emmeans(m_lt1_int, ~ Session | sex)))
pairs(emmeans(m_lt2_int, ~ Session | sex)); confint(pairs(emmeans(m_lt2_int, ~ Session | sex)))

# Descriptives
lt_df %>% group_by(Session) %>%
  summarise(across(c(LT1, LT2),
                   list(mean = ~mean(.x, na.rm = TRUE),
                        sd   = ~sd(.x, na.rm = TRUE),
                        n    = ~sum(!is.na(.x)))))


