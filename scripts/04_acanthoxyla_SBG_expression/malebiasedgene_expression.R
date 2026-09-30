# MBG vs UBG expression: data prep, exploration and test models ----
#
# Question: are CLI male-biased genes (MBG) expressed in parthenogen females
# (B subgenome) like CLI females (female-like) or like CLI males (masculinised)?
#
# Unbiased genes (UBG) are the baseline. B counts have extra zeros for technical
# reasons (phasing dropout, lower depth), and these affect MBG and UBG alike.
# The test is therefore always MBG RELATIVE TO UBG, in each group, compared with
# CLI females:
#   [(MBG - UBG) in group] - [(MBG - UBG) in CLI females]
#   > 0 = MBG shifted towards CLI males (masculinised), ~0 = female-like
#
# This script stops at exploration and three test models per tissue:
#   T1  Gaussian LMM, log2TPM, all values (zeros included)
#   T2  Gaussian LMM, log2TPM, detected values only (count > 0)
#   T3  Binomial GLMM, detected (count > 0) yes/no. CLI males are left out:
#       MBGs are detected in (almost) every CLI male replicate, so that group
#       cannot be estimated (complete separation).
# ChrType is left out of the test models (few X MBGs in legs, none in gonads).


# 1. Setup ---------------------------------------------------------------------

library(tidyverse)
library(lme4)
library(emmeans)
library(DHARMa)
library(patchwork)
library(writexl)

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
emm_options(lmer.df = "asymptotic")        # fast emmeans df
ctrl  <- lmerControl(calc.derivs = FALSE)  # speed-up for large crossed models
gctrl <- glmerControl(calc.derivs = FALSE)

TPM_MIN <- 1    # OG kept if mean TPM over CLI samples (both sexes) >= TPM_MIN
PSEUDO  <- 0.5  # pseudocount for log2
N_UBG   <- 2000 # UBG OGs subsampled per tissue for the test models (speed)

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

## a. Ortholog table: single-copy in CLI and every B haplotype ----
og_tab <- read_tsv(OG_TABLE, col_types = cols(.default = "c")) %>%
  dplyr::select(Orthogroup, cli, axg_B, axp_B, axi_B1)

og_sc <- og_tab %>%
  filter(if_all(-Orthogroup, ~ !is.na(.x) & .x != "" & !str_detect(.x, ","))) %>%
  mutate(across(-Orthogroup, ~ str_remove(str_trim(.x), "\\.t\\d+$")))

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

## b. CLI sex bias (DESeq2 CLI males vs females) ----
deg <- bind_rows(
  read_tsv(file.path(DEG_DIR, "DEG_MvF_legs_cli_sexual.tsv"),   col_types = cols()) %>% mutate(tissue = "legs"),
  read_tsv(file.path(DEG_DIR, "DEG_MvF_gonads_cli_sexual.tsv"), col_types = cols()) %>% mutate(tissue = "gonads")
) %>%
  transmute(tissue, cli_gene = str_remove(gene_id, "\\.t\\d+$"), sex_bias)

deg %>% dplyr::count(tissue, sex_bias)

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

## d. Keep ogset2 single-copy genes present in all 5 count tables ----
counts_og <- counts_long %>%
  inner_join(og_genes, by = c("population", "Geneid" = "gene_id"))

og_complete <- counts_og %>%
  distinct(OG, population) %>%
  dplyr::count(OG) %>%
  filter(n == 5) %>%
  pull(OG)
length(og_complete) #10752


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


# 5. TPM -----------------------------------------------------------------------
# Per sample, over ALL kept OGs, each genome with its own gene lengths

tpm_og <- counts_og %>%
  filter(OG %in% og_keep) %>%
  inner_join(samples %>% filter(!is.na(tissue)), by = c("population", "sample")) %>%
  group_by(sample) %>%
  mutate(rate = cnt / Length,
         tpm  = rate / sum(rate) * 1e6) %>%
  ungroup() %>%
  # calculate log2TPM adding pseudocount of 0.5
  mutate(log2tpm  = log2(tpm + PSEUDO),
         detected = as.integer(cnt > 0))


# 6. MBG + UBG data ------------------------------------------------------------

## a. Add CLI sex bias; keep MBG and UBG only ----
dat_all <- tpm_og %>%
  inner_join(og_sc %>% transmute(OG = Orthogroup, cli_gene = cli), by = "OG") %>%
  inner_join(og_chr %>% dplyr::select(OG, ChrType), by = "OG") %>%
  inner_join(deg, by = c("tissue", "cli_gene")) %>%
  filter(sex_bias %in% c("unbiased", "male-biased"))

## b. Expression filter: CLI only (both sexes) ----
# Not filtering on B expression: that would remove MBGs that are low in
# parthenogens, i.e. exactly the female-like ones.
og_cli_expr <- dat_all %>%
  filter(population == "CLI") %>%
  group_by(tissue, OG) %>%
  summarise(cli_mean_tpm = mean(tpm), .groups = "drop")

dat <- dat_all %>%
  semi_join(og_cli_expr %>% filter(cli_mean_tpm >= TPM_MIN), by = c("tissue", "OG")) %>%
  mutate(sex_bias   = factor(sex_bias, levels = c("unbiased", "male-biased")), # ref = UBG
         group      = factor(group, levels = group_order),                    # ref = cli_female
         comparison = factor(comparison, levels = comparison_order),
         ChrType    = factor(ChrType, levels = c("Autosomes", "X")),
         tissue     = factor(tissue, levels = c("legs", "gonads")),
         OG         = factor(OG),
         sample     = factor(sample))

dim(dat)


# 7. Explore -------------------------------------------------------------------

## a. Design ----
dat %>% distinct(tissue, OG, sex_bias, ChrType) %>% dplyr::count(tissue, sex_bias, ChrType)
dat %>% distinct(tissue, sample, group) %>% dplyr::count(tissue, group)

## b. Zeros: MBG vs UBG ----
# UBG zeros in B (vs ~5% in CLI) = technical dropout.
# MBG zeros above the UBG level in the same group = MBGs switched off.
zero_tab <-dat %>%
  group_by(tissue, ChrType, group, sex_bias) %>%
  summarise(prop_zero = mean(cnt == 0), n_OG = n_distinct(OG), .groups = "drop") %>%
  pivot_wider(names_from = sex_bias, values_from = c(prop_zero, n_OG)) %>%
  print(n = Inf)

zero_tab
#write_csv(zero_tab, file.path(EX_DIR, "zeros_MBG_vs_UBG.csv"))

## c. Per-OG x group summaries (replicate means) ----
og_group <- dat %>%
  group_by(tissue, OG, sex_bias, ChrType, group, comparison) %>%
  # detected-only mean first: summarise() overwrites log2tpm in order
  summarise(log2tpm_det   = mean(log2tpm[detected == 1]),           # detected only (NaN if none)
            log2tpm       = mean(log2tpm),                          # zeros included
            prop_detected = mean(detected),
            .groups = "drop")

# CLI female and CLI male level of each OG (reference axes)
og_ref <- og_group %>%
  filter(group %in% c("cli_female", "cli_male")) %>%
  dplyr::select(tissue, OG, group, log2tpm) %>%
  pivot_wider(names_from = group, values_from = log2tpm, names_prefix = "ref_")

og_group <- og_group %>% left_join(og_ref, by = c("tissue", "OG"))

## d. Detection vs CLI-female expression (key check) ----
# B dropout is stronger for low-expressed genes. MBGs are low in females, so a
# fair comparison holds female expression fixed: at the same CLI-female level,
# MBG detection ABOVE UBG detection = masculinised; overlapping = female-like.
det_curve <- og_group %>%
  mutate(cliF_bin = cut(ref_cli_female, breaks = c(-Inf, -0.99, 0, 1, 2, 3, 4, 5, 6, 8, Inf))) %>%
  group_by(tissue, group, sex_bias, cliF_bin) %>%
  summarise(prop_detected = mean(prop_detected), n_OG = n(), .groups = "drop") %>%
  filter(n_OG >= 10)
det_curve

p_det <- ggplot(det_curve, aes(cliF_bin, prop_detected, colour = sex_bias, group = sex_bias)) +
  geom_line() + geom_point(aes(size = n_OG)) +
  scale_colour_manual(values = sb_cols) +
  scale_size_area(max_size = 3) +
  scale_y_continuous(labels = scales::percent) +
  facet_grid(tissue ~ group) +
  labs(x = "CLI female log2(TPM + 0.5), binned", y = "Replicates with count > 0", colour = NULL,
       caption = "Bins with >= 10 OGs. Lowest bin = zero in all CLI female replicates") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
p_det
#ggsave(file.path(EX_DIR, "detection_vs_cli_female_expression.png"), p_det, width = 14, height = 6, dpi = 300)

## e. Level vs CLI-female level (detected values), binned ----
level_curve <- og_group %>%
  filter(!is.nan(log2tpm_det), group != "cli_female") %>%
  mutate(cliF_bin = cut(ref_cli_female, breaks = c(-Inf, -0.99, 0, 1, 2, 3, 4, 5, 6, 8, Inf))) %>%
  group_by(tissue, group, sex_bias, cliF_bin) %>%
  summarise(median = median(log2tpm_det),
            q25    = quantile(log2tpm_det, 0.25),
            q75    = quantile(log2tpm_det, 0.75),
            n_OG   = n(), .groups = "drop") %>%
  filter(n_OG >= 10)

p_level <- ggplot(level_curve, aes(cliF_bin, median, colour = sex_bias, group = sex_bias)) +
  geom_linerange(aes(ymin = q25, ymax = q75), position = position_dodge(width = 0.4)) +
  geom_line(position = position_dodge(width = 0.4)) +
  geom_point(aes(size = n_OG), position = position_dodge(width = 0.4)) +
  scale_colour_manual(values = sb_cols) +
  scale_size_area(max_size = 3) +
  facet_grid(tissue ~ group) +
  labs(x = "CLI female log2(TPM + 0.5), binned", y = "Group log2TPM, detected only (median, IQR)", colour = NULL) +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
p_level
#ggsave(file.path(EX_DIR, "level_vs_cli_female_expression.png"), p_level, width = 14, height = 6, dpi = 300)

## h. Replicate noise vs expression (detected values), binned ----
mv_curve <- dat %>%
  filter(detected == 1) %>%
  group_by(tissue, OG, group) %>%
  filter(n() >= 2) %>%
  summarise(mean = mean(log2tpm), sd = sd(log2tpm), .groups = "drop") %>%
  mutate(mean_bin = cut(mean, breaks = seq(-1, 17, 1))) %>%
  group_by(tissue, group, mean_bin) %>%
  summarise(median_sd = median(sd), n = n(), .groups = "drop") %>%
  filter(n >= 20)

p_mv <- ggplot(mv_curve, aes(mean_bin, median_sd, colour = group, group = group)) +
  geom_line() + geom_point(size = 1) +
  facet_wrap(~ tissue) +
  labs(x = "Mean log2TPM (detected), binned", y = "Median SD across replicates") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
p_mv
#ggsave(file.path(EX_DIR, "mean_sd_detected.png"), p_mv, width = 10, height = 4.5, dpi = 300)

## f. Response distribution: all values vs detected only ----
p_hist_all <- ggplot(dat, aes(log2tpm, fill = sex_bias)) +
  geom_histogram(bins = 60, position = "identity", alpha = 0.6) +
  scale_fill_manual(values = sb_cols) +
  facet_grid(group ~ tissue, scales = "free_y") +
  labs(x = "log2(TPM + 0.5), all values", y = "Count", fill = NULL) +
  theme_bw(base_size = 10)

p_hist_det <- ggplot(filter(dat, detected == 1), aes(log2tpm, fill = sex_bias)) +
  geom_histogram(bins = 60, position = "identity", alpha = 0.6) +
  scale_fill_manual(values = sb_cols) +
  facet_grid(group ~ tissue, scales = "free_y") +
  labs(x = "log2(TPM + 0.5), detected only", y = "Count", fill = NULL) +
  theme_bw(base_size = 10)

p_hist <- (p_hist_all | p_hist_det) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
p_hist
#ggsave(file.path(EX_DIR, "log2tpm_histograms_all_vs_detected.png"), p_hist, width = 12, height = 10, dpi = 300)

## g. Parker-style: change vs CLI females, MBG vs UBG ----
delta <- og_group %>%
  filter(group != "cli_female") %>%
  mutate(delta_vs_F = log2tpm - ref_cli_female)

p_delta <- ggplot(delta, aes(group, delta_vs_F, fill = sex_bias)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_boxplot(outlier.shape = NA) +
  scale_fill_manual(values = sb_cols) +
  coord_cartesian(ylim = quantile(delta$delta_vs_F, c(0.02, 0.98), na.rm = TRUE)) +
  facet_wrap(~ tissue) +
  labs(x = NULL, y = "log2TPM(group) - log2TPM(CLI female), per OG", fill = NULL,
       caption = "Replicate means incl. zeros; outliers not shown") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
p_delta
#ggsave(file.path(EX_DIR, "delta_vs_cli_female_MBG_UBG.png"), p_delta, width = 10, height = 4.5, dpi = 300)

# Wilcoxon: is the MBG shift different from the UBG shift? (descriptive, per group)
wilcox_tab <- delta %>%
  group_by(tissue, group) %>%
  summarise(median_UBG = median(delta_vs_F[sex_bias == "unbiased"]),
            median_MBG = median(delta_vs_F[sex_bias == "male-biased"]),
            p          = wilcox.test(delta_vs_F[sex_bias == "male-biased"],
                                     delta_vs_F[sex_bias == "unbiased"])$p.value,
            .groups = "drop") %>%
  mutate(MBG_minus_UBG = median_MBG - median_UBG,
         padj          = p.adjust(p, method = "BH"))
wilcox_tab
#write_csv(wilcox_tab, file.path(EX_DIR, "wilcoxon_delta_MBG_vs_UBG.csv"))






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
       caption = "Cell values: mean log2(TPM + 0.5); -1 = zero in all replicates") +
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
  ylab             = "log2(mean TPM + 0.5)",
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
  ylab             = "log2(mean TPM + 0.5)",
  package          = "ggsci",
  palette          = "nrc_npg",
  annotation.args  = list(title = "Legs: male-biased genes"),
  plotgrid.args    = list(ncol = 2)
)
p_legs_mbg
ggsave(file.path(EX_DIR, "MBG_legs_auto_X.pdf"), p_legs_mbg, width = 16, height = 7)



















