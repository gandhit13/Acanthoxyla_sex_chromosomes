# Expression of UBG, MBG, FBG on X vs autosomes

# 1. Setup ---------------------------------------------------------------------

library(tidyverse)
library(lme4)
library(emmeans)
library(DHARMa)
library(patchwork)
library(writexl)
library(glmmTMB)
library(car)
setwd("/nesi/nobackup/ga02470/sex_chromosome/partheno_sbg_expression/B_vs_Cli/models_MBG_UBG_log2TPM")

## Paths ----
COUNT_DIR  <- "/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts"
CLI_COUNTS <- "/nesi/nobackup/ga02470/sex_chromosome/cli_sbg_expression/intermediate_df/counts_CLM_CLF-TP.tsv"
DEG_DIR    <- "/nesi/nobackup/ga02470/sex_chromosome/cli_sbg_expression/results_df" # DEG_MvF_<tissue>_cli_sexual.tsv
BASE_DIR   <- "/nesi/nobackup/ga02470/sex_chromosome/partheno_sbg_expression/B_vs_Cli"
OGSET      <- "ogset2_common_B_cli"
OG_TABLE   <- file.path(BASE_DIR, OGSET, "ortho_ogset2.tsv")

OUT_DIR <- file.path(BASE_DIR, "models_MBG_UBG_log2TPM", OGSET)
EX_DIR  <- file.path(OUT_DIR, "01_explore")
TM_DIR  <- file.path(OUT_DIR, "02_test_models")
dir.create(EX_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TM_DIR, showWarnings = FALSE, recursive = TRUE)

## Settings ----
emm_options(lmer.df = "asymptotic")  # fast emmeans df
TPM_MIN <- 1    # OG kept if mean TPM >= TPM_MIN
# NOTE: TPM_MIN is not applied anywhere (zeros are kept on purpose)
PSEUDO  <- 1  # pseudocount for log2
N_UBG   <- 2000 # UBG OGs subsampled per tissue for the test models

group_order      <- c("cli_female", "cli_male", "AXG", "AXP_WB", "AXI_WB", "AXI_PG") # ref first
pop_order        <- c("AXG", "AXP_WB", "AXI_WB", "AXI_PG")
comparison_order <- c("female_sexual", "male_sexual", "female_asexual")
sb_cols          <- c("unbiased" = "grey50", "male-biased" = "steelblue")
comp_cols        <- c("female_sexual" = "#B2182B", "male_sexual" = "#2166AC", "female_asexual" = "#7B3294")

# Pooled contrasts over the 6 groups (coefficients follow group_order)
pooled_contrasts <- list(
  "male_sexual - female_sexual"    = c(-1,  1, 0,    0,    0,    0),
  "female_asexual - female_sexual" = c(-1,  0, 0.25, 0.25, 0.25, 0.25),
  "female_asexual - male_sexual"   = c( 0, -1, 0.25, 0.25, 0.25, 0.25)
)

# T3 (detection) has no CLI males: 5 groups (cli_female, AXG, AXP_WB, AXI_WB, AXI_PG)
pooled_contrasts_T3 <- list(
  "female_asexual - female_sexual" = c(-1, 0.25, 0.25, 0.25, 0.25)
)

## Read featureCounts, shorten BAM paths to sample names, keep first Chr/Strand ----
clean_one_file_vcf <- function(f) {
  df <- read_delim(f, delim = "\t", comment = "#", col_types = cols())
  bam_cols  <- colnames(df)[7:ncol(df)]
  new_names <- str_extract(bam_cols, "[A-Z]{3}-[A-Z]{2}-[A-Z]-[0-9]+")
  new_names[is.na(new_names)] <- bam_cols[is.na(new_names)]
  colnames(df)[7:ncol(df)] <- new_names
  df %>%
    mutate(
      Chr    = map_chr(str_split(Chr,    ";"), 1),
      Strand = map_chr(str_split(Strand, ";"), 1)
    )
}

# 2. Inputs -------------------------------------------------------------------- 

## a. Ortholog table ----
og_tab <- read_tsv(OG_TABLE, col_types = cols(.default = "c")) %>%
  dplyr::select(Orthogroup, cli, axg_B, axp_B, axi_B1)

head(og_tab)
dim(og_tab) #12,690 SCO between cli, axg_B, axp_B, axi_B1

# keep one gene ID per OG, and remove .t1 suffixes to gene IDs
og_sc <- og_tab %>%
  filter(if_all(-Orthogroup, ~ !is.na(.x) & .x != "" & !str_detect(.x, ","))) %>%
  mutate(across(-Orthogroup, ~ str_remove(str_trim(.x), "\\.t\\d+$")))

head(og_sc)
nrow(og_tab) #12690
nrow(og_sc) #12690

# One row per OG x population (AXI_WB and AXI_PG both mapped to axi_B1)
og_genes <- bind_rows(
  og_sc %>% transmute(OG = Orthogroup, population = "CLI",    gene_id = cli),
  og_sc %>% transmute(OG = Orthogroup, population = "AXG",    gene_id = axg_B),
  og_sc %>% transmute(OG = Orthogroup, population = "AXP_WB", gene_id = axp_B),
  og_sc %>% transmute(OG = Orthogroup, population = "AXI_WB", gene_id = axi_B1),
  og_sc %>% transmute(OG = Orthogroup, population = "AXI_PG", gene_id = axi_B1)
)

og_genes %>% group_by(population) %>% dplyr::count()


## b. CLI MvF sex bias results from DESeq2  ----
deg <- bind_rows(
  read_tsv(file.path(DEG_DIR, "DEG_MvF_legs_cli_sexual.tsv"),   col_types = cols()) %>% mutate(tissue = "legs"),
  read_tsv(file.path(DEG_DIR, "DEG_MvF_gonads_cli_sexual.tsv"), col_types = cols()) %>% mutate(tissue = "gonads")
) %>%
  transmute(tissue, cli_gene = str_remove(gene_id, "\\.t\\d+$"), sex_bias)

deg %>% dplyr::count(tissue, sex_bias) #counting n of sex-biased and unbiased genes per tissue


## c. Counts ----
cli_counts <- clean_one_file_vcf(CLI_COUNTS) %>%
  dplyr::select(Geneid, Chr, Length, matches("^(CLM-HR-T|CLM-HR-L-|CLF-TP-L-|CLF-TP-O-)")) # sexual CLI only

axg_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axg_B_eagleVCF_gene_counts.txt"))
axp_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_B_eagleVCF_gene_counts.txt"))
axi_WB_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_WB_B1_eagleVCF_gene_counts.txt"))
axi_PG_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_PG_B1_eagleVCF_gene_counts.txt"))
# Restrict AXP to WB population only
axp_B_vcf_counts  <- axp_B_vcf_counts  %>% select(Geneid, Chr, Start, End, Strand, Length, matches("^AXP-WB-"))


counts_long <- bind_rows(
  cli_counts %>%
    pivot_longer(-c(Geneid, Chr, Length), names_to = "sample", values_to = "cnt") %>%
    mutate(population = "CLI"),
  axg_B_vcf_counts %>%
    dplyr::select(-Start, -End, -Strand) %>%
    pivot_longer(-c(Geneid, Chr, Length), names_to = "sample", values_to = "cnt") %>%
    mutate(population = "AXG"),
  axp_B_vcf_counts %>%
    dplyr::select(-Start, -End, -Strand) %>%
    pivot_longer(-c(Geneid, Chr, Length), names_to = "sample", values_to = "cnt") %>%
    mutate(population = "AXP_WB"),
  axi_WB_B1_vcf_counts %>%
    dplyr::select(-Start, -End, -Strand) %>%
    pivot_longer(-c(Geneid, Chr, Length), names_to = "sample", values_to = "cnt") %>%
    mutate(population = "AXI_WB"),
  axi_PG_B1_vcf_counts %>%
    dplyr::select(-Start, -End, -Strand) %>%
    pivot_longer(-c(Geneid, Chr, Length), names_to = "sample", values_to = "cnt") %>%
    mutate(population = "AXI_PG")
) %>%
  mutate(Geneid = str_remove(Geneid, "\\.t\\d+$"),
         Length = as.numeric(Length))

head(counts_long)
counts_long %>% group_by(population) %>% summarise(n())


# d. Keep ogset2 single-copy genes present in all 5 count tables ----
counts_og <- counts_long %>%
  inner_join(og_genes, by = c("population", "Geneid" = "gene_id"))

og_complete <- counts_og %>%
  distinct(OG, population) %>%
  dplyr::count(OG) %>%
  filter(n == 5) %>%
  pull(OG)

length(og_complete) #11453
head(og_complete)


# 3. Sample metadata -----------------------------------------------------------

samples <- counts_og %>%
  distinct(population, sample) %>%
  mutate(tissue_code = str_match(sample, "-([A-Z])-[0-9]+$")[, 2],
         tissue      = case_when(tissue_code == "L"           ~ "legs",
                                 tissue_code %in% c("O", "T") ~ "gonads",
                                 TRUE                         ~ NA_character_),
         group       = case_when(population == "CLI" & str_starts(sample, "CLM") ~ "cli_male",
                                 population == "CLI" & str_starts(sample, "CLF") ~ "cli_female",
                                 TRUE                                           ~ population),
         comparison  = case_when(group == "cli_male"   ~ "male_sexual",
                                 group == "cli_female" ~ "female_sexual",
                                 TRUE                  ~ "female_asexual"))

samples %>% dplyr::count(tissue, group) # replicates per group x tissue


# 4. Chromosome type -----------------------------------------------------------
# CLI scaffold_2 = X (scaffolds 1-18 only); B chr02* = X. Keep OGs where all agree.

og_chr <- counts_og %>%
  filter(OG %in% og_complete) %>%
  distinct(OG, population, Chr) %>%
  mutate(ChrType = case_when(population == "CLI" & Chr == "scaffold_2"                ~ "X",
                             population == "CLI" & Chr %in% paste0("scaffold_", 1:18) ~ "Autosomes",
                             population == "CLI"                                      ~ NA_character_,
                             str_detect(Chr, "^chr02")                                ~ "X",
                             TRUE                                                     ~ "Autosomes")) %>%
  group_by(OG) %>%
  summarise(ChrType_cli = ChrType[population == "CLI"][1],
            n_ChrTypes  = n_distinct(ChrType),
            .groups = "drop") %>%
  mutate(concordant = !is.na(ChrType_cli) & n_ChrTypes == 1,
         ChrType    = ChrType_cli)

og_chr %>% dplyr::count(ChrType_cli, concordant)
og_keep <- og_chr %>% filter(concordant) %>% pull(OG)
head(og_keep)
length(og_keep) #11,444


# 5. TPM -----------------------------------------------------------------------

# Counts table per sample, contains gene length information
head(counts_og)

# Calculating TPM per sample, over all OGs, each genome with its own gene lengths
tpm_og <- counts_og %>%
  filter(OG %in% og_keep) %>%
  inner_join(samples %>% filter(!is.na(tissue)), by = c("population", "sample")) %>%
  group_by(sample) %>%
  mutate(rate = cnt / Length,
         tpm  = rate / sum(rate) * 1e6) %>%
  ungroup() %>%
  # calculate log2TPM adding pseudocount of 1
  mutate(log2tpm  = log2(tpm + PSEUDO),
         detected = as.integer(cnt > 0))

head(tpm_og)
str(tpm_og)


# 6. Mean TPM per OG x group x tissue ------------------------------------------

tpm_mean <- tpm_og %>%
  group_by(tissue, group, OG) %>%
  summarise(mean_tpm   = mean(tpm),
            n_reps     = n(),
            n_detected = sum(detected),   # replicates with count > 0
            .groups = "drop")

head(tpm_mean)


# 7. log2TPM -------------------------------------------------------------------
# log2 of the replicate-mean TPM; PSEUDO = 1 so TPM = 0 -> log2TPM = 0

tpm_mean <- tpm_mean %>%
  mutate(log2tpm = log2(mean_tpm + PSEUDO))

head(tpm_mean)
summary(tpm_mean$log2tpm)


# 8. Add CLI sex-bias labels and X/autosome ------------------------------------

dat_mean <- tpm_mean %>%
  inner_join(og_sc %>% transmute(OG = Orthogroup, cli_gene = cli), by = "OG") %>%
  inner_join(og_chr %>% dplyr::select(OG, ChrType), by = "OG") %>%
  inner_join(deg, by = c("tissue", "cli_gene")) %>%   # MBG / FBG / UBG per tissue
  mutate(group = factor(group, levels = c("cli_male", "cli_female", "AXG", "AXP_WB", "AXI_WB", "AXI_PG")))

dat_mean %>% distinct(tissue, OG, sex_bias, ChrType) %>% dplyr::count(tissue, sex_bias, ChrType)

# FIXED: sample-level table (tpm, log2tpm, detected per replicate) used by the figure sections below
dat <- tpm_og %>%
  inner_join(og_sc %>% transmute(OG = Orthogroup, cli_gene = cli), by = "OG") %>%
  inner_join(og_chr %>% dplyr::select(OG, ChrType), by = "OG") %>%
  inner_join(deg, by = c("tissue", "cli_gene"))


## Explore data ----------------------------------------------------------------

# Gonads
ggplot(filter(dat_mean, tissue == "gonads"), aes(log2tpm)) +
  geom_histogram(bins = 40) +
  facet_grid(sex_bias + ChrType ~ group, scales = "free_y") +
  labs(title = "Gonads", x = "log2(mean TPM + 1)", y = "Count") +
  theme_bw()

# Legs
ggplot(filter(dat_mean, tissue == "legs"), aes(log2tpm)) +
  geom_histogram(bins = 40) +
  facet_grid(sex_bias + ChrType ~ group, scales = "free_y") +
  labs(title = "Legs", x = "log2(mean TPM + 1)", y = "Count") +
  theme_bw()

# Gonad MBG only
ggplot(filter(dat_mean, sex_bias == "male-biased", tissue == "gonads"), aes(log2tpm)) +
  geom_histogram(bins = 50) +
  facet_grid(tissue + ChrType ~ group, scales = "free_y") +
  labs(title = "MBG", x = "log2(mean TPM + 1)", y = "Count") +
  theme_bw()


# 9. Gonadal MBG on X ----------------------------------------------------------

# Subset to gonad X: MBG + UBG (reference)
mbg_ubg_x <- dat_mean %>%
  filter(sex_bias %in% c("male-biased", "unbiased"), ChrType == "X", tissue == "gonads") %>%
  mutate(sex_bias   = factor(sex_bias, levels = c("unbiased", "male-biased"), labels = c("UBG", "MBG")),
         group      = factor(group, levels = c("cli_male", "cli_female", "AXG", "AXP_WB", "AXI_WB", "AXI_PG")),
         comparison = case_when(group == "cli_male"   ~ "male_sexual",
                                group == "cli_female" ~ "female_sexual",
                                TRUE                  ~ "female_asexual"),
         comparison = factor(comparison, levels = c("male_sexual", "female_sexual", "female_asexual")),
         OG         = factor(OG))

mbg_ubg_x %>% distinct(OG, sex_bias) %>% dplyr::count(sex_bias)   # 17 MBG, ~155 UBG
str(mbg_ubg_x)

# Look at the data
mbg_ubg_x %>%
  group_by(group, sex_bias) %>%
  summarise(n_OG         = n(),
            n_zero       = sum(mean_tpm == 0),
            mean_log2tpm = round(mean(log2tpm), 2),
            .groups = "drop") %>%
  print(n = Inf)

# Save to share
write_csv(mbg_ubg_x, file.path(EX_DIR, "MBG_UBG_X_mean_tpm.csv"))

# Histogram
ggplot(mbg_ubg_x, aes(log2tpm)) +
  geom_histogram(bins = 30) +
  facet_grid(sex_bias ~ group, scales = "free_y") +
  labs(title = "Gonads, X", x = "log2(mean TPM + 1)", y = "Count") +
  theme_bw()


# 10. Model: zero-inflated log2TPM, gonadal MBG on X relative to UBG -----------

# Model with AXI_WB
mod_zig <- glmmTMB(log2tpm ~ sex_bias * group + (1 | OG), ziformula = ~ sex_bias * group,
                   family = gaussian, data = mbg_ubg_x)
summary(mod_zig) # Shows NaN for everything with AXI_WB included


# AXI_WB removed: all 17 MBG are zero -> no expressed MBG to estimate. Report as 17/17 silenced.
mbg_ubg_x_pop <- mbg_ubg_x %>%
  filter(group != "AXI_WB") %>%
  droplevels()

# Model without AXI_WB
mod_zig2 <- glmmTMB(log2tpm ~ sex_bias * group + (1 | OG), ziformula = ~ sex_bias * group,
                    family = gaussian, data = mbg_ubg_x_pop)
summary(mod_zig2) # Model convergence problem for some reason
res_zig2 <- simulateResiduals(mod_zig2, n = 1000)
plot(res_zig2)
plotResiduals(res_zig2, form = mbg_ubg_x_pop$group) #looks ok
plotResiduals(res_zig2, form = mbg_ubg_x_pop$sex_bias) #looks ok
car::Anova(mod_zig2) 


mod_zig2b <- glmmTMB(log2tpm ~ sex_bias * group + (1 | OG), ziformula = ~ sex_bias + group,
                     family = gaussian, data = mbg_ubg_x_pop)
summary(mod_zig2b)
#also doesn't look stable
res_zig2b <- simulateResiduals(mod_zig2b, n = 1000)
plot(res_zig2b)
plotResiduals(res_zig2b, form = mbg_ubg_x_pop$group) #looks ok
plotResiduals(res_zig2b, form = mbg_ubg_x_pop$sex_bias) #looks ok
car::Anova(mod_zig2b) 


# Model without AXI_WB; using a constant zero probability for sex-bias
mod_zig3_sb <- glmmTMB(log2tpm ~ sex_bias * group + (1 | OG), ziformula = ~ sex_bias,
                       family = gaussian, data = mbg_ubg_x_pop)
summary(mod_zig3_sb)
res_zig3 <- simulateResiduals(mod_zig3_sb, n = 1000)
plot(res_zig3)
plotResiduals(res_zig3, form = mbg_ubg_x_pop$group) #bad
plotResiduals(res_zig3, form = mbg_ubg_x_pop$sex_bias) #looks ok
car::Anova(mod_zig3_sb)   # FIXED: was mod_zig3 (object does not exist)


#or would it be btter to use group in the ziformula, instead of sex_bias?
#(which is the more important one to choose)
mod_zig3_g <- glmmTMB(log2tpm ~ sex_bias * group + (1 | OG), ziformula = ~ group,
                      family = gaussian, data = mbg_ubg_x_pop)
summary(mod_zig3_g)
AIC(mod_zig3_sb, mod_zig3_g)
res_zig3_g <- simulateResiduals(mod_zig3_g, n = 1000)
plot(res_zig3_g)
plotResiduals(res_zig3_g, form = mbg_ubg_x_pop$group) #not too bad
plotResiduals(res_zig3_g, form = mbg_ubg_x_pop$sex_bias) #not too bad
car::Anova(mod_zig3_g)

#try a model with different variances for group
mod_zig3_g2 <- glmmTMB(log2tpm ~ sex_bias * group + (1 | OG), ziformula = ~ group,
                       family = gaussian, data = mbg_ubg_x_pop, dispformula = ~group)
summary(mod_zig3_g2)
#doesn't converge


# model using different variances for sex_bias 
mod_zig3_g3 <- glmmTMB(log2tpm ~ sex_bias * group + (1 | OG), ziformula = ~ group,
                       family = gaussian, data = mbg_ubg_x_pop, dispformula = ~sex_bias)
summary(mod_zig3_g3)
AIC(mod_zig3_g, mod_zig3_g3)
res_zig3_g3 <- simulateResiduals(mod_zig3_g3, n = 1000)
plot(res_zig3_g3)
plotResiduals(res_zig3_g3, form = mbg_ubg_x_pop$group) #not too bad
plotResiduals(res_zig3_g3, form = mbg_ubg_x_pop$sex_bias) #not too bad
car::Anova(mod_zig3_g3)


em.sexbias <- emmeans(mod_zig3_g3, specs = revpairwise ~ sex_bias | group, infer = TRUE)  # MBG - UBG
em.sexbias$emmeans
em.sexbias$contrasts

# Compare the (UBG - MBG) differences between groups
con_diff_between <- pairs(em.sexbias$contrasts, by = NULL, adjust = "tukey", infer=TRUE)

em.group   <- emmeans(mod_zig3_g3, specs = pairwise ~ group | sex_bias, infer = TRUE)
em.group$emmeans
em.group$contrasts


# 14. Plots: mod_zig3_g3 ----------------------------------------------------
# Default emmeans uses only the conditional model, not zif model

## 14.1 Tidy emmeans + contrasts ----------------------------------------------

std_ci <- function(df) {
  names(df)[grep("LCL$|lower", names(df))] <- "LCL"
  names(df)[grep("UCL$|upper", names(df))] <- "UCL"
  df
}
add_sig <- function(df) {
  df %>% dplyr::mutate(sig = dplyr::case_when(p.value < 0.001 ~ "***",
                                              p.value < 0.01  ~ "**",
                                              p.value < 0.05  ~ "*",
                                              TRUE ~ "ns"))
}

emm_df   <- std_ci(as.data.frame(em.sexbias$emmeans))
con_df   <- add_sig(std_ci(as.data.frame(em.sexbias$contrasts)))   # MBG - UBG
diff_df  <- add_sig(std_ci(as.data.frame(con_diff_between)))       # gap: group vs group

## 14.2 Estimated means: MBG vs UBG per group -----------------------------------

sig_pos <- emm_df %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(y_pos = max(UCL) + 0.5) %>%
  dplyr::left_join(dplyr::select(con_df, group, sig), by = "group")

fig_emm <- ggplot() +
  geom_jitter(data = dplyr::filter(mbg_ubg_x_pop, log2tpm > 0),
              aes(x = sex_bias, y = log2tpm, colour = sex_bias),
              width = 0.15, alpha = 0.3, size = 0.9) +
  geom_pointrange(data = emm_df, aes(x = sex_bias, y = emmean, ymin = LCL, ymax = UCL),
                  colour = "black", size = 0.6) +
  geom_text(data = sig_pos, aes(x = 1.5, y = y_pos, label = sig),
            size = 4.5, fontface = "bold") +
  facet_wrap(~ group, nrow = 1) +
  labs(x = NULL, y = expression(log[2]("TPM + 1"))) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")
fig_emm

## 14.3 Forest: MBG - UBG per group -------------------------------------------

fig_con <- ggplot(con_df, aes(x = estimate, y = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = LCL, xmax = UCL), colour = "firebrick", size = 0.6) +
  geom_text(aes(x = UCL, label = sig), hjust = -0.4, size = 4) +
  labs(x = expression(Delta * log[2]("TPM") ~ "(MBG - UBG)"), y = NULL) +
  theme_bw(base_size = 12)
fig_con

## 14.4 Forest: does the MBG - UBG gap differ between groups? (Tukey) ---------

fig_diff <- ggplot(diff_df, aes(x = estimate, y = reorder(contrast, estimate),
                                colour = sig != "ns")) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = LCL, xmax = UCL), size = 0.5) +
  geom_text(aes(x = UCL, label = sig), hjust = -0.4, colour = "black", size = 3.5) +
  scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey50"), guide = "none") +
  labs(x = "Difference in (MBG - UBG) between groups", y = NULL) +
  theme_bw(base_size = 11)
fig_diff


## 14.5 Save -------------------------------------------------------------------

ggsave("emm_MBG_vs_UBG_X_mod_zig3_g3.pdf",      fig_emm,  width = 9, height = 4)
ggsave("forest_MBG_minus_UBG_mod_zig3_g3.pdf",  fig_con,  width = 6, height = 3)
ggsave("forest_gap_between_groups_mod_zig3_g3.pdf", fig_diff, width = 7, height = 4.5)


# 14. emmeans + plots: mod_zig3_g3 ------------------------------------------

## 14.0 Choose model component -------------------------------------------------
# "response" = zero-inflation + conditional combined: (1 - P(zero)) x mean
# "cond"     = conditional only: mean log2TPM among expressed genes
COMP <- "response"

## 14.1 emmeans + contrasts -----------------------------------------------------

em.sexbias <- emmeans(mod_zig3_g3, specs = revpairwise ~ sex_bias | group,
                      component = COMP, infer = TRUE)                       # MBG - UBG
con_diff_between <- pairs(em.sexbias$contrasts, by = NULL, adjust = "tukey", infer = TRUE)

em.group <- emmeans(mod_zig3_g3, specs = pairwise ~ group | sex_bias,
                    component = COMP, infer = TRUE)

## 14.2 Tidy ---------------------------------------------------------------

std_ci <- function(df) {
  names(df)[grep("LCL$|lower", names(df))] <- "LCL"
  names(df)[grep("UCL$|upper", names(df))] <- "UCL"
  names(df)[names(df) %in% c("emmean", "response", "prob")] <- "emmean"   # name differs by component
  df
}
add_sig <- function(df) {
  df %>% dplyr::mutate(sig = dplyr::case_when(p.value < 0.001 ~ "***",
                                              p.value < 0.01  ~ "**",
                                              p.value < 0.05  ~ "*",
                                              TRUE ~ "ns"))
}

emm_df  <- std_ci(as.data.frame(em.sexbias$emmeans))
con_df  <- add_sig(std_ci(as.data.frame(em.sexbias$contrasts)))
diff_df <- add_sig(std_ci(as.data.frame(con_diff_between)))

y_lab <- expression(log[2]("TPM + 1"))
raw_pts <- if (COMP == "response") mbg_ubg_x_pop else dplyr::filter(mbg_ubg_x_pop, log2tpm > 0)

## 14.3 Estimated means: MBG vs UBG per group -----------------------------------
grp_labels <- c(AXI_PG = "AXI-PG", AXP_WB = "AXP", AXG = "AXG",
                cli_female = "CLI (female)", cli_male = "CLI (male)")
grp_order  <- c("AXI-PG", "AXP", "AXG", "CLI (female)", "CLI (male)")
sbx_cols   <- c(UBG = "#E69F00", MBG = "steelblue")

emm_plot <- emm_df %>%
  mutate(group = factor(grp_labels[as.character(group)], levels = grp_order),
         LCL0  = pmax(LCL, 0))                                    # CI truncated at 0 for display

pts_plot <- raw_pts %>%
  mutate(group = factor(grp_labels[as.character(group)], levels = grp_order))

star_y <- max(pts_plot$log2tpm, na.rm = TRUE) + 0.4              # one height for all panels
sig_plot <- con_df %>%
  mutate(group = factor(grp_labels[as.character(group)], levels = grp_order),
         sig   = ifelse(sig == "ns", "", sig))

fig_emm <- ggplot() +
  geom_jitter(data = pts_plot, aes(x = sex_bias, y = log2tpm, colour = sex_bias),
              width = 0.15, height = 0, alpha = 0.4, size = 1) +
  geom_pointrange(data = emm_plot, aes(x = sex_bias, y = emmean, ymin = LCL0, ymax = UCL),
                  colour = "black", size = 0.5, linewidth = 0.7) +
  geom_text(data = sig_plot, aes(x = 1.5, y = star_y, label = sig),
            size = 5, fontface = "bold") +
  scale_colour_manual(values = sbx_cols) +
  scale_y_continuous(limits = c(0, star_y + 0.3), expand = expansion(mult = c(0.02, 0))) +
  facet_wrap(~ group, nrow = 1) +
  labs(x = NULL, y = expression("Log"[2]*"(TPM + 1)")) +
  theme_bw(base_size = 12) +
  theme(legend.position  = "none",
        strip.background = element_rect(fill = "grey90", colour = NA),
        strip.text       = element_text(face = "bold"),
        axis.text        = element_text(colour = "black"))

fig_emm
ggsave(file.path(TM_DIR, "emm_MBG_vs_UBG_X_gonads_pub.pdf"), fig_emm, width = 10, height = 4.5)

## 14.4 Forest: MBG - UBG per group -------------------------------------------

fig_con <- ggplot(con_df, aes(x = estimate, y = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = LCL, xmax = UCL), colour = "firebrick", size = 0.6) +
  geom_text(aes(x = UCL, label = sig), hjust = -0.4, size = 4) +
  labs(x = expression(Delta * log[2]("TPM + 1") ~ "(MBG - UBG)"), y = NULL) +
  theme_bw(base_size = 12)
fig_con


## 14.5 Forest: does the MBG - UBG gap differ between groups? (Tukey) ---------

fig_diff <- ggplot(diff_df, aes(x = estimate, y = reorder(contrast, estimate),
                                colour = sig != "ns")) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = LCL, xmax = UCL), size = 0.5) +
  geom_text(aes(x = UCL, label = sig), hjust = -0.4, colour = "black", size = 3.5) +
  scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey50"), guide = "none") +
  labs(x = "log2FC(MBG) - log2FC(UBG)", y = NULL) +
  theme_bw(base_size = 11)
fig_diff



## 14.6 Contrasts table ---------------------------------------------------------

fix_grp <- function(x) str_replace_all(as.character(x), setNames(grp_labels, names(grp_labels)))

contrast_table_zi <- bind_rows(
  # MBG - UBG within each group
  con_df %>%
    transmute(Comparison          = "MBG vs UBG within group",
              `Pairwise contrast` = as.character(contrast),
              Group               = fix_grp(group),
              estimate, SE, LCL, UCL, z.ratio, p.value),
  
  # MBG - UBG gap compared between groups (Tukey)
  diff_df %>%
    transmute(Comparison          = "MBG - UBG gap between groups (Tukey)",
              `Pairwise contrast` = str_squish(str_remove_all(as.character(contrast), "MBG - UBG|\\(|\\)")) %>%
                fix_grp() %>% str_replace(" - ", " vs "),
              Group               = "-",
              estimate, SE, LCL, UCL, z.ratio, p.value),
  
  # Groups compared within each sex-bias class (Tukey)
  std_ci(as.data.frame(em.group$contrasts)) %>%
    transmute(Comparison          = "Groups within sex-bias class (Tukey)",
              `Pairwise contrast` = fix_grp(contrast) %>% str_replace(" - ", " vs "),
              Group               = as.character(sex_bias),
              estimate, SE, LCL, UCL, z.ratio, p.value)
) %>%
  as_tibble() %>%
  filter(!is.na(estimate)) %>%
  transmute(Comparison, `Pairwise contrast`, Group,
            `Estimate (Δlog2TPM)` = round(estimate, 3),
            SE                    = round(SE, 3),
            `95% CI lower`        = round(LCL, 3),
            `95% CI upper`        = round(UCL, 3),
            `Z ratio`             = round(z.ratio, 2),
            `P (adj.)`            = ifelse(p.value < 0.001,
                                           formatC(p.value, format = "e", digits = 2),
                                           sprintf("%.3f", p.value)),
            Significant           = case_when(p.value < 0.001 ~ "***",
                                              p.value < 0.01  ~ "**",
                                              p.value < 0.05  ~ "*",
                                              TRUE            ~ "ns"))

contrast_table_zi %>% print(n = Inf)

write_excel_csv(contrast_table_zi, file.path(TM_DIR, "contrasts_all_MBG_UBG_X_gonads.csv"))


## 14.7 Save -------------------------------------------------------------------

ggsave(paste0("emm_MBG_vs_UBG_", COMP, ".pdf"),          fig_emm,  width = 9, height = 4)
ggsave(paste0("forest_MBG_minus_UBG_", COMP, ".pdf"),    fig_con,  width = 6, height = 3)
ggsave(paste0("forest_gap_between_groups_", COMP, ".pdf"), fig_diff, width = 7, height = 4.5)


# AXI-WB stats ------------------------------------------------------------

axi.wb <- mbg_ubg_x[mbg_ubg_x$group=="AXI_WB",]
View(axi.wb)
wilcox.test(axi.wb$log2tpm ~ axi.wb$sex_bias)
tapply(axi.wb$log2tpm, axi.wb$sex_bias, summary)

summary(mbg_ubg_x$log2tpm[mbg_ubg_x$group=="AXI_PG" & mbg_ubg_x$sex_bias=="UBG"])



## 14.5b Forest: does the MBG - UBG gap differ between groups? (publication) ----
diff_plot <- diff_df %>%
  mutate(contrast    = str_remove_all(contrast, "MBG - UBG|\\(|\\)"),        # keep group names only
         contrast    = str_squish(contrast),
         contrast    = str_replace_all(contrast, setNames(grp_labels, names(grp_labels))),
         contrast    = str_replace(contrast, " - ", " vs "),
         significant = ifelse(sig == "ns", "Not significant", "Significant"),
         sig         = ifelse(sig == "ns", "", sig))

fig_diff_pub <- ggplot(diff_plot, aes(estimate, reorder(contrast, estimate), colour = significant)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = LCL, xmax = UCL), size = 0.4, linewidth = 0.7) +
  geom_text(aes(x = UCL, label = sig), hjust = -0.3, size = 4.5, colour = "black") +
  scale_colour_manual(values = c("Significant" = "firebrick", "Not significant" = "grey60")) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = expression("Log"[2]*"(TPM + 1) MBG - UBG between populations"),
       y = NULL, colour = NULL) +
  theme_bw(base_size = 12) +
  theme(axis.text = element_text(colour = "black"), legend.position = "right")

ggsave(file.path(TM_DIR, "forest_gap_between_groups_pub.pdf"), fig_diff_pub, width = 8, height = 11)


# GGBETWEENSTATSPLOT -----------------------------------------------------------

# Figure: gonadal X-linked MBGs ----

fig_groups <- c("cli_male", "cli_female", "AXG", "AXP_WB", "AXI_WB", "AXI_PG")
FIG_TISSUE <- "gonads"

## a. Detection per group: MBG X vs UBG X ----
# detected = raw count > 0 for a gene in a sample; rate = mean over genes x replicates
x_detect_fig <- dat %>%
  filter(tissue == FIG_TISSUE, ChrType == "X") %>%
  group_by(group, sex_bias) %>%
  summarise(n_OG          = n_distinct(OG),
            n_obs         = n(),
            n_detected    = sum(detected),
            prop_detected = mean(detected),
            .groups = "drop") %>%
  mutate(group    = factor(group, levels = fig_groups),
         sex_bias = factor(sex_bias, levels = c("male-biased", "unbiased")))
x_detect_fig

# legend labels with gene numbers
sb_lab <- x_detect_fig %>%
  distinct(sex_bias, n_OG) %>%
  mutate(lab = paste0(sex_bias, " (", n_OG, " genes)"))
sb_lab <- setNames(sb_lab$lab, sb_lab$sex_bias)

p_x_detect <- ggplot(x_detect_fig, aes(group, prop_detected, fill = sex_bias)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = paste0(round(100 * prop_detected), "%")),
            position = position_dodge(width = 0.8), vjust = -0.4, size = 3) +
  scale_fill_manual(values = c("male-biased" = "steelblue", "unbiased" = "grey60"), labels = sb_lab) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1.08), expand = c(0, 0)) +
  labs(x = NULL, y = "Observations with count > 0\n(genes x replicates)", fill = NULL, title = "A") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top")
p_x_detect

## b. Per-gene heatmap: MBG X ----
mbg_X_gene_fig <- dat %>%
  filter(tissue == FIG_TISSUE, ChrType == "X", sex_bias == "male-biased") %>%
  group_by(OG, group) %>%
  summarise(prop_detected = mean(detected),
            mean_log2tpm  = mean(log2tpm),
            .groups = "drop") %>%
  mutate(OG    = as.character(OG),
         group = factor(group, levels = fig_groups))

# order genes by CLI male expression
og_order <- mbg_X_gene_fig %>%
  filter(group == "cli_male") %>%
  arrange(mean_log2tpm) %>%
  pull(OG)
mbg_X_gene_fig <- mbg_X_gene_fig %>% mutate(OG = factor(OG, levels = og_order))

p_x_heat <- ggplot(mbg_X_gene_fig, aes(group, OG, fill = prop_detected)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = round(mean_log2tpm, 1)), size = 2.6) +
  scale_fill_gradient(low = "grey95", high = "steelblue", labels = scales::percent, limits = c(0, 1)) +
  labs(x = NULL, y = NULL, fill = "Replicates\nwith count > 0", title = "B",
       caption = "Cell values: mean log2(TPM + 1); 0 = zero in all replicates") +   # FIXED: PSEUDO = 1
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), axis.text.y = element_text(size = 7))
p_x_heat

## c. Combine and save ----
fig_x <- p_x_detect + p_x_heat + plot_layout(widths = c(1, 1))
fig_x
ggsave(file.path(EX_DIR, paste0("Fig_", FIG_TISSUE, "_MBG_X_detection.pdf")), fig_x, width = 12, height = 5.5)
ggsave(file.path(EX_DIR, paste0("Fig_", FIG_TISSUE, "_MBG_X_detection.png")), fig_x, width = 12, height = 5.5, dpi = 300)



# MBG: gene-level log2(mean TPM), autosomes and X ----

library(ggstatsplot)

plot_order <- c("cli_male", "cli_female", "AXG", "AXP_WB", "AXI_WB", "AXI_PG")

## a. Mean TPM over replicates per gene x group, then log2 (zeros included) ----
mbg_gene <- dat %>%
  filter(sex_bias == "male-biased") %>%
  group_by(tissue, ChrType, OG, group) %>%
  summarise(log2tpm = log2(mean(tpm) + PSEUDO), .groups = "drop") %>%
  mutate(group = factor(group, levels = plot_order))

## b. Gonads ----
p_gon_mbg <- grouped_ggbetweenstats(
  data             = filter(mbg_gene, tissue == "gonads"),
  x                = group,
  y                = log2tpm,
  grouping.var     = ChrType,
  type             = "np",
  pairwise.display = "none",
  point.args       = list(position = position_jitter(width = 0.15, height = 0),
                          alpha = 0.4, size = 1.5, stroke = 0),
  xlab             = "",
  ylab             = "log2(mean TPM + 1)",   # FIXED: PSEUDO = 1
  package          = "ggsci",
  palette          = "nrc_npg",
  annotation.args  = list(title = "Gonads: male-biased genes"),
  plotgrid.args    = list(ncol = 2)
)
p_gon_mbg

EX_DIR="/nesi/nobackup/ga02470/Acanthoxyla_sex_chromosomes"
ggsave(file.path(EX_DIR, "MBG_gonads_auto_X.pdf"), p_gon_mbg, width = 16, height = 7)


## c. Legs ----
p_legs_mbg <- grouped_ggbetweenstats(
  data             = filter(mbg_gene, tissue == "legs"),
  x                = group,
  y                = log2tpm,
  grouping.var     = ChrType,
  type             = "np",
  pairwise.display = "none",
  point.args       = list(position = position_jitter(width = 0.15, height = 0),
                          alpha = 0.4, size = 1.5, stroke = 0),
  xlab             = "",
  ylab             = "log2(mean TPM + 1)",   # FIXED: PSEUDO = 1
  package          = "ggsci",
  palette          = "nrc_npg",
  annotation.args  = list(title = "Legs: male-biased genes"),
  plotgrid.args    = list(ncol = 2)
)
p_legs_mbg
ggsave(file.path(EX_DIR, "MBG_legs_auto_X.pdf"), p_legs_mbg, width = 16, height = 7)



# JM
dat_male <- dat %>% filter(ChrType == "X")

library(glmmTMB)
mod1 <- glmmTMB(log2tpm ~ sex_bias*population + (1|OG), ziformula=~1, data = dat_male)
summary(mod1)
Anova(mod1)
# emmeans()   # FIXED: empty call errors, specify e.g. emmeans(mod1, ~ sex_bias | population)












