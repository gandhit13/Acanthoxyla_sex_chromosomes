# 1. Setup ---------------------------------------------------------------------

library(tidyverse)
library(lme4)
library(lmerTest)
library(glmmTMB)
library(car)
library(emmeans)
library(performance)
library(see)
library(sjPlot)
library(DHARMa)
library(patchwork)

BASE_DIR <- "/nesi/nobackup/ga02470/sex_chromosome/partheno_sbg_expression/B_vs_Cli"
OGSET    <- "ogset2_common_B_cli" #common OGs across B haps and cli
RES_RDS  <- file.path(BASE_DIR, OGSET, "results", "res_ogset2_sb_chr.rds") #DESeq2 results created previously
CLI_BED  <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/cli/cli_superscf_AGcombined.cds.bed"

OUT_DIR <- file.path(BASE_DIR, "models", OGSET)
dir.create(file.path(OUT_DIR, "01_explore"),     showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT_DIR, "02_legs"),        showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT_DIR, "03_ovaries"),     showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT_DIR, "04_combined"),    showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT_DIR, "05_sensitivity"), showWarnings = FALSE, recursive = TRUE)

OV_DIR <- file.path(OUT_DIR, "03_ovaries")
LG_DIR <- file.path(OUT_DIR, "02_legs")

# asymptotic df for emmeans (Kenward-Roger is very slow with tens of thousands of rows)
emm_options(lmer.df = "asymptotic")

sex_bias_order <- c("unbiased", "male-biased", "female-biased")
pop_order      <- c("AXG", "AXP_WB", "AXI_WB", "AXI_PG")
sb_cols        <- c("unbiased" = "grey60", "male-biased" = "steelblue", "female-biased" = "firebrick")
chr_cols       <- c("Autosomes" = "grey30", "X" = "darkorange")

# Expression filter: normalised expression must be >= this in BOTH B and Cli.
# At this coverage, near-zero haplotype-specific counts cannot be distinguished
# from complete silencing, and their log2FC is dominated by the near-zero group.
EXPR_MIN <- 1

# Helper to collect Anova results: one LRT row from anova(full, reduced) (models refitted with ML automatically)
lrt_row <- function(full, reduced, term) {
  a <- anova(full, reduced)
  tibble(term_dropped = term, Chisq = a$Chisq[2], Df = a$Df[2], p = a$`Pr(>Chisq)`[2],
         AIC_full = a$AIC[2], AIC_reduced = a$AIC[1])
}

# Helper to save an emmeans / contrast object
save_emm <- function(x, dir, name) {
  write_csv(as.data.frame(summary(x, infer = TRUE)), file.path(dir, paste0(name, ".csv")))
}

# Helper to format an Anova term as X2(df)=value, P
fmt_term <- function(chisq, df, p) {
  ifelse(is.na(chisq), "-",
         paste0("X2(", df, ")=", sprintf("%.2f", chisq), ", ",
                ifelse(p < 0.001, "P<0.001", paste0("P=", sprintf("%.3f", p)))))
}


# 2. Load data -----------------------------------------------------------------

# Read DESeq2 results using orthoset2
res <- readRDS(RES_RDS)
head(res)
str(res)

## Read CLI gene bed file that links the gene IDs to chromosome names
chr_cli <- read_delim(CLI_BED, delim = "\t",
                      col_names = c("chrom", "start", "end", "gene_id", "score", "strand"),
                      col_types = cols()) %>%
  mutate(gene_id = str_remove(gene_id, "\\.t\\d+$"),
         ChrType_cli = if_else(chrom == "scaffold_2", "X", "Autosomes")) %>%
  distinct(gene_id, .keep_all = TRUE) %>%
  select(gene_id, ChrType_cli)

head(chr_cli)

## Tidy table
dat_all <- res %>%
  # Join to chromosome annotations
  left_join(chr_cli, by = c("cli" = "gene_id")) %>%
  # Renaming some cols
  transmute(
    OG          = Orthogroup,
    cli_gene    = cli,
    tissue      = tissue,
    population  = dplyr::recode(lineage, axg_B = "AXG", axp_B = "AXP_WB",
                                axi_WB_B1 = "AXI_WB", axi_PG_B1 = "AXI_PG"),
    lineage     = dplyr::recode(lineage, axg_B = "AXG", axp_B = "AXP",
                                axi_WB_B1 = "AXI", axi_PG_B1 = "AXI"),
    sex_bias    = sex_bias,
    ChrType_B   = ChrType, # B hap X = chr02_*
    ChrType_cli = ChrType_cli,
    lfc         = log2FoldChange,
    lfcSE       = lfcSE,
    baseMean    = baseMean,
    padj        = padj,
    mean_cli    = mean_norm_sexual,
    mean_B      = mean_norm_obligate_partheno
  )

dim(dat_all) #39631 x 14
head(dat_all)

# Count how many OGs from each results df
dat_all %>% dplyr::count(tissue, population) # all within the same range ~4500-5500
dat_all %>% distinct(tissue, OG) %>% dplyr::count(tissue) # 5087 in legs, 5736 in ovaries



# 3. X assignment: Cli vs B haplotypes -----------------------------------------

# ChrType should be a property of the OG (same in every population).
# Keep OGs where Cli and ALL B haps agree on X vs autosome.
og_chr <- dat_all %>%
  group_by(OG) %>%
  summarise(ChrType_cli  = dplyr::first(ChrType_cli),
            n_B_ChrTypes = n_distinct(ChrType_B),
            ChrType_B    = dplyr::first(ChrType_B),
            .groups = "drop") %>%
  # checks that B and CLI annotations match aka same OG is annotated as X or Autosome for both methods
  # it does for all OGs except one which I filtered out
  mutate(concordant = !is.na(ChrType_cli) & n_B_ChrTypes == 1 & ChrType_cli == ChrType_B)


og_chr %>% dplyr::count(ChrType_cli, ChrType_B, n_B_ChrTypes, concordant)
og_keep <- og_chr %>% filter(concordant) %>% pull(OG)
length(og_keep) # 6209 OGs in the dataset
head(og_keep)


# 4. Prepare input matrix ------------------------------------------------------

head(dat_all)

# How many observations have near-zero expression on either side?
dat_all %>%
  dplyr::summarise(B_zero   = sum(mean_B   < EXPR_MIN),
                   cli_zero = sum(mean_cli < EXPR_MIN),
                   both     = sum(mean_B < EXPR_MIN & mean_cli < EXPR_MIN))
# 2744 observations B-zero, 5 cli-zero: the asymmetry is expected, because B
# counts are haplotype-specific (a subset of reads) while Cli counts are whole-genome

dat <- dat_all %>%
  # remove that one rogue OG that's not annotated as X/autosome in both CLI and B haps annotations
  filter(OG %in% og_keep) %>%
  mutate(ChrType = ChrType_cli) %>%
  # remove NAs
  filter(!is.na(lfc), !is.na(sex_bias), !is.na(ChrType), baseMean > 0) %>%
  # expression filter, applied to both sides for consistency
  filter(mean_B >= EXPR_MIN, mean_cli >= EXPR_MIN) %>%
  group_by(tissue) %>%
  # Scale log2baseMean within tissue
  mutate(lbm = as.numeric(scale(log2(baseMean)))) %>%
  ungroup() %>%
  # Setting as factor
  mutate(sex_bias   = factor(sex_bias, levels = sex_bias_order),   # ref = unbiased
         ChrType    = factor(ChrType, levels = c("Autosomes", "X")),
         population = factor(population, levels = pop_order),
         lineage    = factor(lineage, levels = c("AXG", "AXP", "AXI")),
         OG         = factor(OG),
         OG_lineage = factor(paste(OG, lineage, sep = "_"))) # implicit nesting

dat_legs  <- dat %>% filter(tissue == "legs")    %>% droplevels()
dim(dat_legs) #17376 x 17

dat_ovary <- dat %>% filter(tissue == "ovaries") %>% droplevels()
dim(dat_ovary) #19504 x 17

# How many genes survive in each cell?
dat %>% dplyr::count(tissue, sex_bias, ChrType)



# 5. Explore -------------------------------------------------------------------

## a. Structure and design ----
str(dat)
dat %>% dplyr::count(tissue)
dat %>% group_by(tissue) %>% summarise(n_OG = n_distinct(OG), n_OG_lineage = n_distinct(OG_lineage))

# Shared OGs across populations, in each tissue
dat %>% dplyr::count(tissue, OG) %>% dplyr::count(tissue, n, name = "n_OGs")
# majority of OGs are shared across 4 populations

# Level check: sex_bias and ChrType should be constant within OG
dat %>%
  group_by(tissue, OG) %>%
  summarise(n_sb = n_distinct(sex_bias), n_chr = n_distinct(ChrType), .groups = "drop") %>%
  dplyr::count(tissue, n_sb, n_chr)


## b. Expression filter: what did it remove? ----
filter_curve <- purrr::map_dfr(c(0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5, 10), function(thr) {
  dat_all %>%
    dplyr::summarise(threshold = thr,
                     n_total   = dplyr::n(),
                     B_below   = sum(mean_B   < thr, na.rm = TRUE),
                     cli_below = sum(mean_cli < thr, na.rm = TRUE),
                     either    = sum(mean_B < thr | mean_cli < thr, na.rm = TRUE))
}) %>%
  dplyr::mutate(pct_dropped = 100 * either / n_total)
filter_curve
#write_csv(filter_curve, file.path(OUT_DIR, "01_explore", "expression_filter_curve.csv"))

p_filter <- filter_curve %>%
  dplyr::select(threshold, B = B_below, Cli = cli_below, Either = either) %>%
  tidyr::pivot_longer(-threshold, names_to = "group", values_to = "n_dropped") %>%
  ggplot(aes(threshold, n_dropped, colour = group)) +
  geom_vline(xintercept = EXPR_MIN, linetype = 2, colour = "grey50") +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  scale_colour_manual(values = c("B" = "firebrick", "Cli" = "steelblue", "Either" = "grey20")) +
  labs(x = "Normalised expression threshold", y = "Observations dropped", colour = NULL,
       title = "Effect of the expression filter", caption = "Dashed line: threshold used") +
  theme_bw(base_size = 12)
p_filter
#ggsave(file.path(OUT_DIR, "01_explore", "expression_filter_curve.png"), p_filter, width = 7, height = 4.5, dpi = 300)

# Which observations the filter removes (the near-zero-denominator artefact)
p_filter_lfc <- dat_all %>%
  dplyr::mutate(kept = mean_B >= EXPR_MIN & mean_cli >= EXPR_MIN) %>%
  ggplot(aes(log2(mean_B + 0.5), lfc, colour = kept)) +
  geom_point(size = 0.3, alpha = 0.2) +
  scale_colour_manual(values = c("TRUE" = "grey40", "FALSE" = "firebrick"),
                      labels = c("TRUE" = "kept", "FALSE" = "dropped")) +
  facet_wrap(~ tissue) +
  labs(x = "log2(mean B-subgenome expression + 0.5)", y = "log2FC", colour = NULL,
       title = "Which observations the filter removes") +
  theme_bw(base_size = 12) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
p_filter_lfc
#ggsave(file.path(OUT_DIR, "01_explore", "expression_filter_lfc.png"), p_filter_lfc, width = 9, height = 4.5, dpi = 300)


# Does the filter hit some sex-bias classes harder than others?
dat_all %>%
  dplyr::filter(!is.na(sex_bias), !is.na(ChrType_cli)) %>%
  dplyr::group_by(tissue, sex_bias, ChrType_cli) %>%
  dplyr::summarise(n = dplyr::n(),
                   pct_dropped = 100 * mean(mean_B < EXPR_MIN | mean_cli < EXPR_MIN),
                   .groups = "drop") %>%
  print(n = Inf)


## c. Sex-bias categories on X vs autosomes ----
og_counts <- dat %>%
  distinct(tissue, OG, sex_bias, ChrType) %>%
  dplyr::count(tissue, sex_bias, ChrType) %>%
  group_by(tissue, ChrType) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()
og_counts
#write_csv(og_counts, file.path(OUT_DIR, "01_explore", "OG_counts_sexbias_by_chr.csv"))


# Are sex-biased genes enriched/depleted on X? (descriptive)
tab_legs  <- with(distinct(dat_legs,  OG, sex_bias, ChrType), table(sex_bias, ChrType))
tab_ovary <- with(distinct(dat_ovary, OG, sex_bias, ChrType), table(sex_bias, ChrType))
tab_legs
chisq.test(tab_legs) # check expected counts; use fisher.test() if small
tab_ovary
chisq.test(tab_ovary)

p_counts <- ggplot(og_counts, aes(ChrType, prop, fill = sex_bias)) +
  geom_col() +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 3) +
  scale_fill_manual(values = sb_cols) +
  facet_wrap(~ tissue) +
  labs(x = NULL, y = "Proportion of OGs", fill = "Cli sex bias") +
  theme_bw(base_size = 12)
p_counts
#ggsave(file.path(OUT_DIR, "01_explore", "sexbias_proportions_by_chr.png"), p_counts, width = 7, height = 4, dpi = 300)

# Sparse cells limit interactions (aim for >= ~20 OGs)
dat %>% dplyr::count(tissue, population, sex_bias, ChrType) %>% filter(n < 20)


## d. X enrichment of MBG and FBG separately ---------------------------------

# Input df for ovaries/leg, focal is the categories being compared (MBG, FBG), tis is a label for the output table
x_enrich_test <- function(df, focal, tis) {
  og <- df %>%
    # keeps one OG per population
    dplyr::distinct(OG, sex_bias, ChrType) %>%
    # compare each MBG/FBG against UBG group (2 x 2 table)
    dplyr::filter(sex_bias %in% c(focal, "unbiased")) %>%
    dplyr::mutate(sex_bias = factor(sex_bias, levels = c(focal, "unbiased")))
  # Calculates OR from Fisher's test which are the odds of being X-linked
  tab <- table(og$sex_bias, factor(og$ChrType, levels = c("X", "Autosomes")))
  ft  <- fisher.test(tab)
  
  a <- tab[focal, "X"];      b <- tab[focal, "Autosomes"]
  c <- tab["unbiased", "X"]; d <- tab["unbiased", "Autosomes"]
  
  # Output table
  tibble(
    tissue          = tis,
    sex_bias        = focal,
    n_focal_X       = a,
    n_focal_A       = b,
    n_unbiased_X    = c,
    n_unbiased_A    = d,
    prop_X_focal    = a / (a + b),
    prop_X_unbiased = c / (c + d),
    obs_exp_X       = (a / (a + b)) / (c / (c + d)),  # relative enrichment on X
    odds_ratio      = unname(ft$estimate),            # >1 = enriched on X, <1 = depleted
    OR_lower        = ft$conf.int[1],
    OR_upper        = ft$conf.int[2],
    p               = ft$p.value
  )
}

x_enrich <- bind_rows(
  x_enrich_test(dat_legs,  "male-biased",   "legs"),
  x_enrich_test(dat_legs,  "female-biased", "legs"),
  x_enrich_test(dat_ovary, "male-biased",   "ovaries"),
  x_enrich_test(dat_ovary, "female-biased", "ovaries")
) %>%
  dplyr::mutate(padj = p.adjust(p, method = "BH"))

x_enrich
#write_csv(x_enrich, file.path(OUT_DIR, "01_explore", "X_enrichment_MBG_FBG_fisher.csv"))

# Plot: proportion of genes that are X-linked, by sex-bias class
# (proportions rather than odds ratios, because the gonad male-biased cell is 0)
plot_df <- bind_rows(
  x_enrich %>%
    dplyr::transmute(tissue, sex_bias, prop_X = prop_X_focal,
                     n_X = n_focal_X, n_tot = n_focal_X + n_focal_A, padj),
  x_enrich %>%
    dplyr::distinct(tissue, prop_X_unbiased, n_unbiased_X, n_unbiased_A) %>%
    dplyr::transmute(tissue, sex_bias = "unbiased", prop_X = prop_X_unbiased,
                     n_X = n_unbiased_X, n_tot = n_unbiased_X + n_unbiased_A,
                     padj = NA_real_)
) %>%
  dplyr::mutate(sex_bias = factor(sex_bias, levels = sex_bias_order))

p_xenrich <- ggplot(plot_df, aes(sex_bias, prop_X, fill = sex_bias)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = paste0(n_X, "/", n_tot)), vjust = -0.4, size = 3) +
  geom_text(aes(label = ifelse(is.na(padj), "",
                               paste0("padj = ", format(signif(padj, 2), scientific = TRUE)))),
            vjust = -2.0, size = 3, colour = "grey30") +
  scale_fill_manual(values = sb_cols) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.25))) +
  facet_wrap(~ tissue) +
  labs(x = NULL, y = "Genes on the X chromosome",
       caption = "Counts above bars: X-linked / total. padj: Fisher's exact test vs unbiased genes, BH-adjusted") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))
p_xenrich
#ggsave(file.path(OUT_DIR, "01_explore", "X_enrichment_MBG_FBG.png"), p_xenrich, width = 8, height = 4.5, dpi = 300)


## e. LOG2FC (Response variable) distribution ----
dat %>%
  group_by(tissue) %>%
  summarise(mean = mean(lfc), median = median(lfc), sd = sd(lfc),
            q01 = quantile(lfc, 0.01), q99 = quantile(lfc, 0.99))

p_hist <- ggplot(dat, aes(lfc)) +
  geom_histogram(bins = 150) +
  facet_grid(population ~ tissue) +
  labs(x = "log2FC (parthenogen B vs Cli)", y = "Count") +
  theme_bw(base_size = 12)
p_hist
#ggsave(file.path(OUT_DIR, "01_explore", "lfc_histograms.png"), p_hist, width = 7, height = 8, dpi = 300)

# Tails: normal QQ of raw lfc
ggplot(dat, aes(sample = lfc)) + stat_qq(alpha = 0.2) + stat_qq_line(colour = "red") +
  facet_wrap(~ tissue) + theme_bw()


## f. log2FC by sex bias, chromosome and population ----
p_box <- ggplot(dat, aes(sex_bias, lfc, fill = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_boxplot(outlier.alpha = 0.1) +
  facet_grid(tissue ~ population) +
  coord_cartesian(ylim = quantile(dat$lfc, c(0.01, 0.99))) +
  labs(x = NULL, y = "log2FC (parthenogen B vs Cli)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
p_box
#ggsave(file.path(OUT_DIR, "01_explore", "lfc_boxplots.png"), p_box, width = 11, height = 6, dpi = 300)

# Medians relative to unbiased genes (raw version of the model contrasts)
dat %>%
  group_by(tissue, population, ChrType, sex_bias) %>%
  summarise(median_lfc = median(lfc), n = n(), .groups = "drop") %>%
  group_by(tissue, population, ChrType) %>%
  mutate(diff_vs_unbiased = median_lfc - median_lfc[sex_bias == "unbiased"]) %>%
  print(n = Inf)


## g. Expression level ----
# sex-biased genes may differ in expression level -> lbm covariate
dat %>% group_by(tissue, sex_bias) %>% summarise(median_log2bm = median(log2(baseMean)), .groups = "drop")

p_bm <- ggplot(dat, aes(lbm, lfc)) +
  geom_hex(bins = 80) +
  scale_fill_viridis_c(trans = "log10") +
  facet_wrap(~ tissue) +
  labs(x = "scaled log2(baseMean)", y = "log2FC") +
  theme_bw(base_size = 12)
p_bm
#ggsave(file.path(OUT_DIR, "01_explore", "lfc_vs_expression.png"), p_bm, width = 8, height = 4, dpi = 300)


## h. Non-independence: why OG (and OG_lineage) random effects ----
# log2FC for the same OG is correlated across populations
lfc_wide_legs <- dat_legs %>%
  select(OG, population, lfc) %>%
  pivot_wider(names_from = population, values_from = lfc)
lfc_wide_ovary <- dat_ovary %>%
  select(OG, population, lfc) %>%
  pivot_wider(names_from = population, values_from = lfc)

round(cor(select(lfc_wide_legs,  -OG), use = "pairwise.complete.obs"), 2)
round(cor(select(lfc_wide_ovary, -OG), use = "pairwise.complete.obs"), 2)
# expect AXI_WB vs AXI_PG to be the highest (shared gene copy -> OG_lineage)

# Spaghetti plot: 60 random OGs across populations
set.seed(1)
og_sample <- sample(levels(dat_legs$OG), 60)
ggplot(filter(dat_legs, OG %in% og_sample), aes(population, lfc, group = OG, colour = sex_bias)) +
  geom_line(alpha = 0.5) + geom_point(size = 0.8) +
  scale_colour_manual(values = sb_cols) +
  labs(title = "legs: 60 random OGs") + theme_bw()


# 6. Testing random-effects structure in gonads ------------------------------------------
# Testing only the random effects here, keeping the fixed effects constant

## a. Design reminder ----
dat_ovary %>% dplyr::count(sex_bias, ChrType)          # note: 0 male-biased X genes
dat_ovary %>% dplyr::count(population)
dat_ovary %>% dplyr::summarise(n_OG = dplyr::n_distinct(OG),
                               n_OG_lineage = dplyr::n_distinct(OG_lineage))

## b. Models ----
# base LM without OG as random effect
m_lm_ovary  <- lm(lfc ~ sex_bias * ChrType * population + lbm, data = dat_ovary)
# LMM with OG as random intercept
m_re1_ovary <- lmer(lfc ~ sex_bias * ChrType * population + lbm + (1 | OG), data = dat_ovary)

## c. Check the fits ----
summary(m_re1_ovary)        # check "Number of obs ... groups: OG" against part a
icc(m_re1_ovary)            # proportion of variance explained by gene identity
# adjusted ICC ~0.57: 57% between genes, 43% within genes across pops
check_model(m_re1_ovary)

## d. Likelihood-ratio test ----
anova(m_re1_ovary, m_lm_ovary)     # is (1 | OG) needed? = yes, very significant

re_ovary <- as.data.frame(anova(m_re1_ovary, m_lm_ovary)) %>%
  tibble::rownames_to_column("model") %>%
  dplyr::mutate(tissue = "ovaries", test = "OG random intercept")
re_ovary
write_csv(re_ovary, file.path(OV_DIR, "random_effects_LRT.csv"))


# 7. Gonads: model ---------------------------------------------------------

# NOTE: gonads have 0 male-biased X genes, so any model containing
# sex_bias:ChrType is rank deficient. lmer drops that coefficient (warning
# expected); the LRTs are still correct and emmeans returns nonEst for that cell.

## a. Models ---------------------------------------------------------------
# m1: full 3-way
m1_ovary <- lmer(lfc ~ sex_bias * ChrType * population + lbm + (1 | OG), data = dat_ovary)

# m2: all three 2-way interactions
m2_ovary <- lmer(lfc ~ sex_bias + ChrType + population +
                   sex_bias:ChrType + sex_bias:population + ChrType:population +
                   lbm + (1 | OG), data = dat_ovary)

# m3: sex_bias x ChrType only  
m3_ovary <- lmer(lfc ~ sex_bias * ChrType + population + lbm + (1 | OG), data = dat_ovary)

# m4: sex_bias x ChrType + sex_bias x population
m4_ovary <- lmer(lfc ~ sex_bias + ChrType + population +
                   sex_bias:ChrType + sex_bias:population + lbm + (1 | OG), data = dat_ovary)

# m5: sex_bias x population only
m5_ovary <- lmer(lfc ~ sex_bias + ChrType + population +
                   sex_bias:population + lbm + (1 | OG), data = dat_ovary)

# m6: additive
m6_ovary <- lmer(lfc ~ sex_bias + ChrType + population + lbm + (1 | OG), data = dat_ovary)

# m7: no sex bias
m7_ovary <- lmer(lfc ~ ChrType + population + lbm + (1 | OG), data = dat_ovary)

# m8: ChrType x population only
m8_ovary <- lmer(lfc ~ sex_bias + ChrType + population +
                   ChrType:population + lbm + (1 | OG), data = dat_ovary)

# m9: sex_bias x ChrType + ChrType x population
m9_ovary <- lmer(lfc ~ sex_bias + ChrType + population +
                   sex_bias:ChrType + ChrType:population + lbm + (1 | OG), data = dat_ovary)

# m4_nolbm: m4_ovary without log2basemean
m4_ovary_nolbm <- lmer(lfc ~ sex_bias * ChrType + sex_bias * population + (1 | OG), data = dat_ovary)


## b. Likelihood-ratio tests ----
lrt_ovary <- bind_rows(
  lrt_row(m1_ovary, m2_ovary, "sex_bias:ChrType:population"),
  lrt_row(m2_ovary, m4_ovary, "ChrType:population"),
  lrt_row(m4_ovary, m5_ovary, "sex_bias:ChrType"),
  lrt_row(m4_ovary, m3_ovary, "sex_bias:population"),
  lrt_row(m3_ovary, m6_ovary, "sex_bias:ChrType (from additive)"),
  lrt_row(m8_ovary, m6_ovary, "ChrType:population (from additive)"),
  lrt_row(m9_ovary, m3_ovary, "ChrType:population (from hypothesis model)"),
  lrt_row(m9_ovary, m8_ovary, "sex_bias:ChrType (with ChrType:population)"),
  lrt_row(m6_ovary, m7_ovary, "sex_bias")
) %>% dplyr::mutate(tissue = "gonads")
lrt_ovary
write_csv(lrt_ovary, file.path(OV_DIR, "model_ladder_LRT.csv"))

## c. Summary table for all models ----
model_list_ovary <- list("m1" = m1_ovary, "m2" = m2_ovary, "m3" = m3_ovary, "m4" = m4_ovary,
                         "m5" = m5_ovary, "m6" = m6_ovary, "m7" = m7_ovary,
                         "m8" = m8_ovary, "m9" = m9_ovary)

# Table to put into excel
model_table_ovary <- imap_dfr(model_list_ovary, function(m, code) {
  a  <- as.data.frame(car::Anova(m, type = 2)) %>% rownames_to_column("term")
  mm <- refitML(m)
  tibble(
    Model_code = code,
    Type       = "LMM (Gaussian)",
    Response   = "log2FC (parthenogen B vs Cli)",
    Formula    = paste(deparse(formula(m), width.cutoff = 500), collapse = ""),
    Dataset    = paste0("gonads, ogset2, concordant ChrType, expression >= ", EXPR_MIN),
    AIC        = round(AIC(mm), 2),
    BIC        = round(BIC(mm), 2)
  ) %>%
    bind_cols(
      map_dfc(c("sex_bias", "ChrType", "sex_bias:ChrType", "sex_bias:population",
                "ChrType:population", "sex_bias:ChrType:population", "population", "lbm"),
              function(tm) {
                r <- a %>% dplyr::filter(term == tm)
                tibble(!!tm := if (nrow(r) == 0) "-" else
                  fmt_term(r$Chisq, r$Df, r$`Pr(>Chisq)`))
              })
    )
}) %>%
  dplyr::arrange(AIC) %>%
  dplyr::mutate(delta_AIC = round(AIC - min(AIC), 2), .after = BIC,
                Result_summary = "")    # fill in manually

model_table_ovary
write_csv(model_table_ovary, file.path(OV_DIR, "model_table_gonads.csv"))


# m4_ovary ---------------------------------------------------------------------

# sex_bias * ChrType + sex_bias * population + lbm + (1 | OG)
# Keeps the focal sex_bias x ChrType interaction and lets the sex-bias effect
# vary between populations, without the ChrType:population term.
# Male-biased on X returns nonEst: there are no male-biased X genes in gonads.

## a. Model summary ----
summary(m4_ovary)
car::Anova(m4_ovary, type = 2)
icc(m4_ovary)
r2(m4_ovary)

write_csv(as.data.frame(car::Anova(m4_ovary, type = 2)) %>%
            rownames_to_column("Term") %>% dplyr::mutate(model = "m4", tissue = "gonads"),
          file.path(OV_DIR, "m4_anova_typeII.csv"))

## b. Diagnostics ----
pdf(file.path(OV_DIR, "m4_diagnostics.pdf"), width = 10, height = 12)
print(check_model(m4_ovary))
dev.off()

check_collinearity(m4_ovary)     # VIFs inflated by the interaction terms

res_m4 <- simulateResiduals(m4_ovary, n = 250)
pdf(file.path(OV_DIR, "m4_dharma.pdf"), width = 8, height = 6)
plot(res_m4)
plotResiduals(res_m4, form = dat_ovary$sex_bias)
plotResiduals(res_m4, form = dat_ovary$ChrType)
plotResiduals(res_m4, form = dat_ovary$population)
dev.off()

## c. Contrasts, averaged over populations ----
# sex bias within each chromosome type (the masculinisation / feminisation test)
em_m4  <- emmeans(m4_ovary, ~ sex_bias | ChrType)
em_m4
con_m4 <- contrast(em_m4, "trt.vs.ctrl")
summary(con_m4, infer = TRUE)

# X vs autosomes within each sex-bias class
con_m4_chr <- pairs(emmeans(m4_ovary, ~ ChrType | sex_bias))
summary(con_m4_chr, infer = TRUE)

# interaction contrast: (biased - unbiased) on autosomes vs X
con_m4_int <- contrast(emmeans(m4_ovary, ~ sex_bias * ChrType),
                       interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4_int, infer = TRUE)

# sex bias averaged over chromosomes
em_m4_sb  <- emmeans(m4_ovary, ~ sex_bias)
con_m4_sb <- contrast(em_m4_sb, "trt.vs.ctrl")
summary(con_m4_sb, infer = TRUE)

## d. Contrasts within each population ----
em_m4_pop  <- emmeans(m4_ovary, ~ sex_bias | population)
con_m4_pop <- contrast(em_m4_pop, "trt.vs.ctrl")
summary(con_m4_pop, infer = TRUE)

# same, split by chromosome type as well
em_m4_pop_chr  <- emmeans(m4_ovary, ~ sex_bias | ChrType * population)
con_m4_pop_chr <- contrast(em_m4_pop_chr, "trt.vs.ctrl")
summary(con_m4_pop_chr, infer = TRUE)

# does the sex-bias effect differ between populations? (the sex_bias:population term)
con_m4_sbpop <- contrast(emmeans(m4_ovary, ~ sex_bias * population),
                         interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4_sbpop, infer = TRUE)

save_emm(con_m4,         OV_DIR, "m4_contrasts_sexbias_vs_unbiased_by_chr")
save_emm(con_m4_chr,     OV_DIR, "m4_contrasts_X_vs_A_by_sexbias")
save_emm(con_m4_int,     OV_DIR, "m4_contrasts_interaction_sexbias_x_chr")
save_emm(con_m4_sb,      OV_DIR, "m4_contrasts_sexbias_marginal")
save_emm(con_m4_pop,     OV_DIR, "m4_contrasts_sexbias_vs_unbiased_by_population")
save_emm(con_m4_pop_chr, OV_DIR, "m4_contrasts_sexbias_vs_unbiased_by_chr_population")
save_emm(con_m4_sbpop,   OV_DIR, "m4_contrasts_sexbias_x_population")

## e. Plots ----
em_df_m4 <- as.data.frame(summary(em_m4, infer = TRUE)) %>% dplyr::filter(!is.na(emmean))

fig_raw_ovary <- ggplot(dat_ovary, aes(sex_bias, lfc, fill = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.8)) +
  scale_fill_manual(values = c("Autosomes" = "grey70", "X" = "orange")) +
  coord_cartesian(ylim = c(-4, 4)) +
  scale_y_continuous(breaks = seq(-4, 4, 1)) +
  labs(x = NULL, y = "log2FC (observed)", fill = NULL, title = "Gonads: observed",
       caption = "Outliers beyond the axis are not shown") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_raw_ovary


# estimated means; the line is drawn only for autosomes because an unbroken
# X line would imply a male-biased X value that does not exist
fig_m4_means <- ggplot(em_df_m4, aes(sex_bias, emmean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(data = dplyr::filter(em_df_m4, ChrType == "Autosomes"),
            position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.12,
                position = position_dodge(width = 0.3)) +
  scale_colour_manual(values = chr_cols) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 8)) +
  labs(x = NULL, y = "Estimated log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Gonads (m4)", caption = "No male-biased X-linked genes in gonads") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_m4_means


fig_m4_raw_est <- fig_raw_ovary + fig_m4_means
fig_m4_raw_est
ggsave(file.path(OV_DIR, "m4_observed_and_estimated.png"), fig_m4_raw_est,
       width = 11, height = 4.5, dpi = 300)

# contrasts vs unbiased (forest)
con_df_m4 <- as.data.frame(summary(con_m4, infer = TRUE)) %>% dplyr::filter(!is.na(estimate))

fig_m4_con <- ggplot(con_df_m4, aes(estimate, contrast, colour = ChrType)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = chr_cols) +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Gonads (m4)") +
  theme_bw(base_size = 12)
fig_m4_con
ggsave(file.path(OV_DIR, "m4_contrasts_vs_unbiased.png"), fig_m4_con,
       width = 7, height = 3.5, dpi = 300)

# per-population estimated means (the sex_bias:population term)
em_df_m4_pop <- as.data.frame(summary(em_m4_pop, infer = TRUE)) %>% dplyr::filter(!is.na(emmean))

fig_m4_pop <- ggplot(em_df_m4_pop, aes(population, emmean, colour = sex_bias)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  position = position_dodge(width = 0.6), size = 0.5) +
  scale_colour_manual(values = sb_cols) +
  labs(x = NULL, y = "Estimated log2FC", colour = "Cli sex bias", title = "Gonads (m4)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_m4_pop
ggsave(file.path(OV_DIR, "m4_estimated_means_by_population.png"), fig_m4_pop,
       width = 7, height = 4.5, dpi = 300)

# per-population contrasts vs unbiased
con_df_m4_pop <- as.data.frame(summary(con_m4_pop, infer = TRUE)) %>% dplyr::filter(!is.na(estimate))

fig_m4_pop_con <- ggplot(con_df_m4_pop, aes(estimate, population, colour = contrast)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), position = position_dodge(width = 0.5)) +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Gonads (m4)") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
fig_m4_pop_con
ggsave(file.path(OV_DIR, "m4_contrasts_vs_unbiased_by_population.png"), fig_m4_pop_con,
       width = 7, height = 4.5, dpi = 300)

# coefficients
fig_m4_coef <- sjPlot::plot_model(m4_ovary, show.values = TRUE, value.offset = 0.3,
                                  title = "Gonads (m4)") + theme_bw(base_size = 11)
fig_m4_coef
ggsave(file.path(OV_DIR, "m4_coefficients.png"), fig_m4_coef, width = 8, height = 6, dpi = 300)


## Contrasts vs unbiased, per population and chromosome (forest)
con_df_m4_pop_chr <- as.data.frame(summary(con_m4_pop_chr, infer = TRUE)) %>%
  dplyr::filter(!is.na(estimate)) %>%
  dplyr::mutate(
    sex_bias = dplyr::case_when(
      grepl("^\\(?male-biased",   contrast) ~ "male-biased",
      grepl("^\\(?female-biased", contrast) ~ "female-biased"),
    sex_bias = factor(sex_bias, levels = c("male-biased", "female-biased")),
    stars = dplyr::case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns")
  )

fig_m4_con_pop_chr <- ggplot(con_df_m4_pop_chr, aes(estimate, population, colour = sex_bias)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL),
                  position = position_dodge(width = 0.6)) +
  geom_text(aes(x = asymp.UCL, label = stars), position = position_dodge(width = 0.6),
            hjust = -0.3, size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = sb_cols[c("male-biased", "female-biased")],
                      labels = c("male-biased" = "(male-biased) - unbiased",
                                 "female-biased" = "(female-biased) - unbiased")) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  facet_wrap(~ ChrType, scales = "free_x") +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Gonads (m4)") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
fig_m4_con_pop_chr
ggsave(file.path(OV_DIR, "m4_contrasts_population_sexbias_chr.png"), fig_m4_con_pop_chr,
       width = 10, height = 4.5, dpi = 300)



# m1_ovary -----------------------------------------------------------------
# Population x sex bias x chromosome, effects free to vary 
# m1_ovary (full 3-way) lets the sex-bias effect AND the X effect vary freely
# between populations, so every cell gets its own estimate.
# Significance stars are the contrast of each sex-bias class against UNBIASED
# genes within the same chromosome type and population (Dunnett-adjusted).


## a. Estimated means and contrasts per cell ----
em_m1_full  <- emmeans(m1_ovary, ~ sex_bias | ChrType * population)
con_m1_full <- contrast(em_m1_full, "trt.vs.ctrl")

em_df_m1 <- as.data.frame(summary(em_m1_full, infer = TRUE)) %>%
  dplyr::filter(!is.na(emmean))

con_df_m1 <- as.data.frame(summary(con_m1_full, infer = TRUE)) %>%
  dplyr::filter(!is.na(estimate)) %>%
  dplyr::mutate(
    sex_bias = dplyr::case_when(
      grepl("^male-biased",   contrast) ~ "male-biased",
      grepl("^female-biased", contrast) ~ "female-biased"),
    stars = dplyr::case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns")
  )

# attach stars to the cell means so they can be drawn above each point
em_df_m1 <- em_df_m1 %>%
  dplyr::left_join(dplyr::select(con_df_m1, sex_bias, ChrType, population, stars),
                   by = c("sex_bias", "ChrType", "population")) %>%
  dplyr::mutate(sex_bias = factor(sex_bias, levels = sex_bias_order),
                stars    = tidyr::replace_na(stars, ""))   # unbiased = reference, no star

save_emm(con_m1_full, OV_DIR, "m1_contrasts_sexbias_vs_unbiased_by_chr_population")

## b. Plot: population on the x-axis, panels by chromosome ----
fig_m1_pop_chr <- ggplot(em_df_m1, aes(population, emmean, colour = sex_bias, group = sex_bias)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(position = position_dodge(width = 0.6), alpha = 0.4) +
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  position = position_dodge(width = 0.6), size = 0.5) +
  geom_text(aes(y = asymp.UCL, label = stars),
            position = position_dodge(width = 0.6), vjust = -0.3, size = 4,
            show.legend = FALSE) +
  scale_colour_manual(values = sb_cols) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ ChrType, scales = "free_y") +
  labs(x = NULL, y = "Estimated log2FC (parthenogen B vs Cli)", colour = "Cli sex bias",
       title = "Gonads (m1: all effects free to vary between populations)",
       caption = "Stars: each class vs unbiased genes within the same chromosome type and population (Dunnett-adjusted). No male-biased X genes in gonads.") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        plot.caption = element_text(size = 8))
fig_m1_pop_chr
ggsave(file.path(OV_DIR, "m1_estimated_means_population_sexbias_chr.png"), fig_m1_pop_chr,
       width = 10, height = 5, dpi = 300)

## c. Plot: sex bias on the x-axis, one panel per population ----
fig_m1_panels <- ggplot(em_df_m1, aes(sex_bias, emmean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(data = dplyr::filter(em_df_m1, ChrType == "Autosomes"),
            position = position_dodge(width = 0.4)) +
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  position = position_dodge(width = 0.4), size = 0.45) +
  geom_text(aes(y = asymp.UCL, label = stars),
            position = position_dodge(width = 0.4), vjust = -0.3, size = 4,
            show.legend = FALSE) +
  scale_colour_manual(values = chr_cols) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ population, nrow = 1) +
  labs(x = NULL, y = "Estimated log2FC", colour = NULL,
       title = "Gonads (m1)",
       caption = "Stars: vs unbiased genes within the same chromosome type and population") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        plot.caption = element_text(size = 8))
fig_m1_panels
ggsave(file.path(OV_DIR, "m1_estimated_means_by_population_panels.png"), fig_m1_panels,
       width = 12, height = 4.5, dpi = 300)

## d. Contrasts vs unbiased, per population and chromosome (forest) ----
fig_m1_con <- ggplot(con_df_m1, aes(estimate, population, colour = contrast)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), position = position_dodge(width = 0.6)) +
  geom_text(aes(x = asymp.UCL, label = stars), position = position_dodge(width = 0.6),
            hjust = -0.3, size = 3.5, show.legend = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  facet_wrap(~ ChrType, scales = "free_x") +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Gonads (m1)") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
fig_m1_con
ggsave(file.path(OV_DIR, "m1_contrasts_population_sexbias_chr.png"), fig_m1_con,
       width = 10, height = 4.5, dpi = 300)

## e. Gene counts behind each cell ----
dat_ovary %>%
  dplyr::distinct(OG, population, sex_bias, ChrType) %>%
  dplyr::count(population, ChrType, sex_bias) %>%
  tidyr::pivot_wider(names_from = sex_bias, values_from = n, values_fill = 0) %>%
  print(n = Inf)



# 8. Legs: random-effects structure --------------------------------------------
# Testing only the random effects here, keeping the fixed effects constant

## a. Design reminder ----
dat_legs %>% dplyr::count(sex_bias, ChrType)          # all 6 cells present, X cells small
dat_legs %>% dplyr::count(population)
dat_legs %>% dplyr::summarise(n_OG = dplyr::n_distinct(OG),
                              n_OG_lineage = dplyr::n_distinct(OG_lineage))

## b. Models ----
# base LM without OG as random effect
m_lm_legs  <- lm(lfc ~ sex_bias * ChrType * population + lbm, data = dat_legs)
# LMM with OG as random intercept
m_re1_legs <- lmer(lfc ~ sex_bias * ChrType * population + lbm + (1 | OG), data = dat_legs)

## c. Check the fits ----
summary(m_re1_legs)        # check "Number of obs ... groups: OG" against part a
icc(m_re1_legs)            # proportion of variance explained by gene identity
check_model(m_re1_legs)

## d. Likelihood-ratio test ----
anova(m_re1_legs, m_lm_legs)     # is (1 | OG) needed?

re_legs <- as.data.frame(anova(m_re1_legs, m_lm_legs)) %>%
  tibble::rownames_to_column("model") %>%
  dplyr::mutate(tissue = "legs", test = "OG random intercept")
re_legs
#write_csv(re_legs, file.path(LG_DIR, "random_effects_LRT.csv"))


# 9. Legs: model ---------------------------------------------------------------

# NOTE: unlike gonads, all six sex_bias x ChrType cells exist in legs, so no rank
# deficiency. The X cells are small, so expect wide CIs for X-linked contrasts.

## a. Models ----
# m1: full 3-way
m1_legs <- lmer(lfc ~ sex_bias * ChrType * population + lbm + (1 | OG), data = dat_legs)

# m2: all three 2-way interactions
m2_legs <- lmer(lfc ~ sex_bias + ChrType + population +
                  sex_bias:ChrType + sex_bias:population + ChrType:population +
                  lbm + (1 | OG), data = dat_legs)

# m3: sex_bias x ChrType only  <------ HYPOTHESIS-DRIVEN MODEL
m3_legs <- lmer(lfc ~ sex_bias * ChrType + population + lbm + (1 | OG), data = dat_legs)

# m4: sex_bias x ChrType + sex_bias x population
m4_legs <- lmer(lfc ~ sex_bias + ChrType + population +
                  sex_bias:ChrType + sex_bias:population + lbm + (1 | OG), data = dat_legs)

# m5: sex_bias x population only
m5_legs <- lmer(lfc ~ sex_bias + ChrType + population +
                  sex_bias:population + lbm + (1 | OG), data = dat_legs)

# m6: additive
m6_legs <- lmer(lfc ~ sex_bias + ChrType + population + lbm + (1 | OG), data = dat_legs)

# m7: no sex bias
m7_legs <- lmer(lfc ~ ChrType + population + lbm + (1 | OG), data = dat_legs)

# m8: ChrType x population only
m8_legs <- lmer(lfc ~ sex_bias + ChrType + population +
                  ChrType:population + lbm + (1 | OG), data = dat_legs)

# m9: sex_bias x ChrType + ChrType x population
m9_legs <- lmer(lfc ~ sex_bias + ChrType + population +
                  sex_bias:ChrType + ChrType:population + lbm + (1 | OG), data = dat_legs)

## b. Likelihood-ratio tests ----
lrt_legs <- bind_rows(
  lrt_row(m1_legs, m2_legs, "sex_bias:ChrType:population"),
  lrt_row(m2_legs, m4_legs, "ChrType:population"),
  lrt_row(m4_legs, m5_legs, "sex_bias:ChrType"),
  lrt_row(m4_legs, m3_legs, "sex_bias:population"),
  lrt_row(m3_legs, m6_legs, "sex_bias:ChrType (from additive)"),
  lrt_row(m8_legs, m6_legs, "ChrType:population (from additive)"),
  lrt_row(m9_legs, m3_legs, "ChrType:population (from hypothesis model)"),
  lrt_row(m9_legs, m8_legs, "sex_bias:ChrType (with ChrType:population)"),
  lrt_row(m6_legs, m7_legs, "sex_bias")
) %>% dplyr::mutate(tissue = "legs")
lrt_legs
write_csv(lrt_legs, file.path(LG_DIR, "model_ladder_LRT.csv"))              # SUPPLEMENTARY TABLE

## c. Summary table for all models ----
model_list_legs <- list("m1" = m1_legs, "m2" = m2_legs, "m3" = m3_legs, "m4" = m4_legs,
                        "m5" = m5_legs, "m6" = m6_legs, "m7" = m7_legs,
                        "m8" = m8_legs, "m9" = m9_legs)

# Table to put into excel
model_table_legs <- imap_dfr(model_list_legs, function(m, code) {
  a  <- as.data.frame(car::Anova(m, type = 2)) %>% rownames_to_column("term")
  mm <- refitML(m)
  tibble(
    Model_code = code,
    Type       = "LMM (Gaussian)",
    Response   = "log2FC (parthenogen B vs Cli)",
    Formula    = paste(deparse(formula(m), width.cutoff = 500), collapse = ""),
    Dataset    = paste0("legs, ogset2, concordant ChrType, expression >= ", EXPR_MIN),
    AIC        = round(AIC(mm), 2),
    BIC        = round(BIC(mm), 2)
  ) %>%
    bind_cols(
      map_dfc(c("sex_bias", "ChrType", "sex_bias:ChrType", "sex_bias:population",
                "ChrType:population", "sex_bias:ChrType:population", "population", "lbm"),
              function(tm) {
                r <- a %>% dplyr::filter(term == tm)
                tibble(!!tm := if (nrow(r) == 0) "-" else
                  fmt_term(r$Chisq, r$Df, r$`Pr(>Chisq)`))
              })
    )
}) %>%
  dplyr::arrange(AIC) %>%
  dplyr::mutate(delta_AIC = round(AIC - min(AIC), 2), .after = BIC,
                Result_summary = "")    # fill in manually

model_table_legs
write_csv(model_table_legs, file.path(LG_DIR, "model_table_legs.csv"))      # SUPPLEMENTARY TABLE


# m4_legs ----------------------------------------------------------------------
# sex_bias * ChrType + sex_bias * population + lbm + (1 | OG)
# Same structure as the chosen gonad model, for consistency between tissues.
# Check the LRT ladder above: if a different model is clearly better for legs,
# say so, but keeping the same structure makes the tissues directly comparable.

## a. Model summary ----
summary(m4_legs)
car::Anova(m4_legs, type = 2)
icc(m4_legs)
r2(m4_legs)

write_csv(as.data.frame(car::Anova(m4_legs, type = 2)) %>%
            rownames_to_column("Term") %>% dplyr::mutate(model = "m4", tissue = "legs"),
          file.path(LG_DIR, "m4_anova_typeII.csv"))                         # MAIN TABLE

## b. Diagnostics ----
pdf(file.path(LG_DIR, "m4_diagnostics.pdf"), width = 10, height = 12)      # SUPPLEMENTARY FIGURE
print(check_model(m4_legs))
dev.off()

check_collinearity(m4_legs) # VIFs inflated by the interaction terms - all low correlation

res_m4_legs <- simulateResiduals(m4_legs, n = 250)
pdf(file.path(LG_DIR, "m4_dharma.pdf"), width = 8, height = 6)
plot(res_m4_legs)
plotResiduals(res_m4_legs, form = dat_legs$sex_bias)
plotResiduals(res_m4_legs, form = dat_legs$ChrType)
plotResiduals(res_m4_legs, form = dat_legs$population)
dev.off()

## c. Contrasts, averaged over populations ----

compile_contrasts <- function(x, model, comparison, group, adjust_label = NULL) {
  s <- as.data.frame(summary(x, infer = TRUE))
  
  # the "by" column(s), if the contrast was conditioned on something
  by_cols <- setdiff(names(s), c("contrast", "estimate", "SE", "df", "z.ratio", "t.ratio",
                                 "p.value", "asymp.LCL", "asymp.UCL", "lower.CL", "upper.CL",
                                 "null", "sex_bias_trt.vs.ctrl", "ChrType_pairwise",
                                 "population_pairwise"))
  
  # contrast label: use interaction-style columns when present
  lab <- if ("contrast" %in% names(s)) {
    s$contrast
  } else {
    apply(s[, intersect(names(s), c("sex_bias_trt.vs.ctrl", "ChrType_pairwise",
                                    "population_pairwise")), drop = FALSE],
          1, paste, collapse = " | ")
  }
  
  grp <- if (length(by_cols) > 0) {
    apply(s[, by_cols, drop = FALSE], 1, function(r) paste(r, collapse = ", "))
  } else {
    group
  }
  
  tibble(
    Model               = as.character(model),
    Comparison          = as.character(comparison),
    `Pairwise contrast` = as.character(lab),
    Group               = as.character(grp),
    Estimate_log2       = as.numeric(round(s$estimate, 3)),
    SE                  = as.numeric(round(s$SE, 3)),
    `Z ratio`           = as.numeric(round(if ("z.ratio" %in% names(s)) s$z.ratio else s$t.ratio, 3)),
    P                   = as.numeric(s$p.value),
    Adjustment          = as.character(
      if (!is.null(adjust_label)) adjust_label
      else attr(s, "mesg")[grepl("adjust", attr(s, "mesg"))][1])
  ) %>%
    dplyr::filter(!is.na(Estimate_log2)) %>%
    dplyr::mutate(
      P_formatted = as.character(ifelse(P < 0.001, "<0.001", sprintf("%.4f", P))),
      Significant = as.character(dplyr::case_when(
        P < 0.001 ~ "***",
        P < 0.01  ~ "**",
        P < 0.05  ~ "*",
        TRUE      ~ "ns."
      ))
    )
}



# sex bias within each chromosome type (the masculinisation / feminisation test)
em_m4_legs  <- emmeans(m4_legs, ~ sex_bias | ChrType)
em_m4_legs
con_m4_legs <- contrast(em_m4_legs, "trt.vs.ctrl")
summary(con_m4_legs, infer = TRUE)

# X vs autosomes within each sex-bias class
con_m4_chr_legs <- pairs(emmeans(m4_legs, ~ ChrType | sex_bias))
summary(con_m4_chr_legs, infer = TRUE)

# interaction contrast: (biased - unbiased) on autosomes vs X
con_m4_int_legs <- contrast(emmeans(m4_legs, ~ sex_bias * ChrType),
                            interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4_int_legs, infer = TRUE)

# sex bias averaged over chromosomes
em_m4_sb_legs  <- emmeans(m4_legs, ~ sex_bias)
con_m4_sb_legs <- contrast(em_m4_sb_legs, "trt.vs.ctrl")
summary(con_m4_sb_legs, infer = TRUE)

## d. Contrasts within each population ----
em_m4_pop_legs  <- emmeans(m4_legs, ~ sex_bias | population)
con_m4_pop_legs <- contrast(em_m4_pop_legs, "trt.vs.ctrl")
summary(con_m4_pop_legs, infer = TRUE)

# same, split by chromosome type as well
em_m4_pop_chr_legs  <- emmeans(m4_legs, ~ sex_bias | ChrType * population)
con_m4_pop_chr_legs <- contrast(em_m4_pop_chr_legs, "trt.vs.ctrl")
summary(con_m4_pop_chr_legs, infer = TRUE)

# does the sex-bias effect differ between populations? (the sex_bias:population term)
con_m4_sbpop_legs <- contrast(emmeans(m4_legs, ~ sex_bias * population),
                              interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4_sbpop_legs, infer = TRUE)

save_emm(em_m4_legs,          LG_DIR, "m4_emmeans_sexbias_by_chr")
save_emm(con_m4_legs,         LG_DIR, "m4_contrasts_sexbias_vs_unbiased_by_chr")
save_emm(con_m4_chr_legs,     LG_DIR, "m4_contrasts_X_vs_A_by_sexbias")
save_emm(con_m4_int_legs,     LG_DIR, "m4_contrasts_interaction_sexbias_x_chr")
save_emm(con_m4_sb_legs,      LG_DIR, "m4_contrasts_sexbias_marginal")
save_emm(con_m4_pop_legs,     LG_DIR, "m4_contrasts_sexbias_vs_unbiased_by_population")
save_emm(con_m4_pop_chr_legs, LG_DIR, "m4_contrasts_sexbias_vs_unbiased_by_chr_population")
save_emm(con_m4_sbpop_legs,   LG_DIR, "m4_contrasts_sexbias_x_population")

## e. Compiled tables for Excel ----
contrast_table_m4_legs <- bind_rows(
  compile_contrasts(con_m4_legs,         "m4_legs", "~ sex_bias | ChrType",                  NA),
  compile_contrasts(con_m4_int_legs,     "m4_legs", "~ sex_bias * ChrType (interaction)",    "averaged over populations"),
  compile_contrasts(con_m4_pop_legs,     "m4_legs", "~ sex_bias | population",               NA),
  compile_contrasts(con_m4_chr_legs,     "m4_legs", "~ ChrType | sex_bias",                  NA),
  compile_contrasts(con_m4_sb_legs,      "m4_legs", "~ sex_bias",                            "A + X"),
  compile_contrasts(con_m4_pop_chr_legs, "m4_legs", "~ sex_bias | ChrType * population",     NA),
  compile_contrasts(con_m4_sbpop_legs,   "m4_legs", "~ sex_bias * population (interaction)", NA)
) %>%
  dplyr::transmute(Model, Comparison, `Pairwise contrast`, Group,
                   `Estimate (log2 diff)` = Estimate_log2, SE, `Z ratio`,
                   `P (adjusted)` = P_formatted, Significant, Adjustment)

em_m4_df_legs <- as.data.frame(summary(em_m4_legs, infer = TRUE)) %>%
  dplyr::filter(!is.na(emmean)) %>%
  dplyr::transmute(Model = "m4_legs", sex_bias, ChrType,
                   `Estimated log2FC` = round(emmean, 3), SE = round(SE, 3),
                   `95% CI` = paste0("[", round(asymp.LCL, 3), ", ", round(asymp.UCL, 3), "]"))

contrast_table_m4_legs
em_m4_df_legs
writexl::write_xlsx(list(contrasts = contrast_table_m4_legs, estimated_means = em_m4_df_legs),
                    file.path(LG_DIR, "m4_emmeans_and_contrasts.xlsx"))

## f. Plots ----
em_df_m4_legs <- as.data.frame(summary(em_m4_legs, infer = TRUE)) %>% dplyr::filter(!is.na(emmean))

fig_raw_legs <- ggplot(dat_legs, aes(sex_bias, lfc, fill = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.8)) +
  scale_fill_manual(values = c("Autosomes" = "grey70", "X" = "orange")) +
  coord_cartesian(ylim = c(-4, 4)) +
  scale_y_continuous(breaks = seq(-4, 4, 1)) +
  labs(x = NULL, y = "log2FC (observed)", fill = NULL, title = "Legs: observed",
       caption = "Outliers beyond the axis are not shown") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_raw_legs

# estimated means; both lines drawn because all six cells exist in legs
fig_m4_means_legs <- ggplot(em_df_m4_legs, aes(sex_bias, emmean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.12,
                position = position_dodge(width = 0.3)) +
  scale_colour_manual(values = chr_cols) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 8)) +
  labs(x = NULL, y = "Estimated log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Legs (m4)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_m4_means_legs

# MAIN FIGURE: observed + model estimates side by side
fig_m4_raw_est_legs <- fig_raw_legs + fig_m4_means_legs
fig_m4_raw_est_legs
ggsave(file.path(LG_DIR, "m4_observed_and_estimated.png"), fig_m4_raw_est_legs,
       width = 11, height = 4.5, dpi = 300)

# SUPPLEMENTARY FIGURE: contrasts vs unbiased, averaged over populations (forest)
con_df_m4_legs <- as.data.frame(summary(con_m4_legs, infer = TRUE)) %>% dplyr::filter(!is.na(estimate))

fig_m4_con_legs <- ggplot(con_df_m4_legs, aes(estimate, contrast, colour = ChrType)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = chr_cols) +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Legs (m4)") +
  theme_bw(base_size = 12)
fig_m4_con_legs
ggsave(file.path(LG_DIR, "m4_contrasts_vs_unbiased.png"), fig_m4_con_legs,
       width = 7, height = 3.5, dpi = 300)

# SUPPLEMENTARY FIGURE: contrasts vs unbiased, per population and chromosome (forest)
# NOTE: m4 has no ChrType:population, so the X adjustment is identical in every
# population; the m1 version below lets it vary and is the stronger evidence.
con_df_m4_pop_chr_legs <- as.data.frame(summary(con_m4_pop_chr_legs, infer = TRUE)) %>%
  dplyr::filter(!is.na(estimate)) %>%
  dplyr::mutate(
    sex_bias = dplyr::case_when(
      grepl("^\\(?male-biased",   contrast) ~ "male-biased",
      grepl("^\\(?female-biased", contrast) ~ "female-biased"),
    sex_bias = factor(sex_bias, levels = c("male-biased", "female-biased")),
    stars = dplyr::case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns")
  )

fig_m4_con_pop_chr_legs <- ggplot(con_df_m4_pop_chr_legs, aes(estimate, population, colour = sex_bias)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL),
                  position = position_dodge(width = 0.6)) +
  geom_text(aes(x = asymp.UCL, label = stars), position = position_dodge(width = 0.6),
            hjust = -0.3, size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = sb_cols[c("male-biased", "female-biased")],
                      labels = c("male-biased" = "(male-biased) - unbiased",
                                 "female-biased" = "(female-biased) - unbiased")) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  facet_wrap(~ ChrType, scales = "free_x") +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Legs (m4)") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
fig_m4_con_pop_chr_legs
ggsave(file.path(LG_DIR, "m4_contrasts_population_sexbias_chr.png"), fig_m4_con_pop_chr_legs,
       width = 10, height = 4.5, dpi = 300)


# m1_legs ----------------------------------------------------------------------
# Population x sex bias x chromosome, effects free to vary
# m1_legs (full 3-way) lets the sex-bias effect AND the X effect vary freely
# between populations, so every cell gets its own estimate.
# Significance stars are the contrast of each sex-bias class against UNBIASED
# genes within the same chromosome type and population (Dunnett-adjusted).

## a. Estimated means and contrasts per cell ----
em_m1_full_legs  <- emmeans(m1_legs, ~ sex_bias | ChrType * population)
con_m1_full_legs <- contrast(em_m1_full_legs, "trt.vs.ctrl")

em_df_m1_legs <- as.data.frame(summary(em_m1_full_legs, infer = TRUE)) %>%
  dplyr::filter(!is.na(emmean))

con_df_m1_legs <- as.data.frame(summary(con_m1_full_legs, infer = TRUE)) %>%
  dplyr::filter(!is.na(estimate)) %>%
  dplyr::mutate(
    # contrast labels look like "(male-biased) - unbiased", so allow the bracket
    sex_bias = dplyr::case_when(
      grepl("^\\(?male-biased",   contrast) ~ "male-biased",
      grepl("^\\(?female-biased", contrast) ~ "female-biased"),
    stars = dplyr::case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns")
  )

# attach stars to the cell means so they can be drawn above each point
em_df_m1_legs <- em_df_m1_legs %>%
  dplyr::mutate(sex_bias = as.character(sex_bias)) %>%
  dplyr::left_join(dplyr::select(con_df_m1_legs, sex_bias, ChrType, population, stars),
                   by = c("sex_bias", "ChrType", "population")) %>%
  dplyr::mutate(sex_bias = factor(sex_bias, levels = sex_bias_order),
                stars    = tidyr::replace_na(stars, ""))   # unbiased = reference, no star

save_emm(em_m1_full_legs,  LG_DIR, "m1_emmeans_sexbias_by_chr_population")
save_emm(con_m1_full_legs, LG_DIR, "m1_contrasts_sexbias_vs_unbiased_by_chr_population")

## b. Gene counts behind each cell ----
dat_legs %>%
  dplyr::distinct(OG, population, sex_bias, ChrType) %>%
  dplyr::count(population, ChrType, sex_bias) %>%
  tidyr::pivot_wider(names_from = sex_bias, values_from = n, values_fill = 0) %>%
  print(n = Inf)
# X-linked sex-biased cells are small per population: interpret those CIs with care


## c. contrasts vs unbiased, per population and chromosome (forest) ----
# shows whether the pattern is repeatable across all four independent origins
con_df_m1_legs <- con_df_m1_legs %>%
  dplyr::mutate(sex_bias = factor(sex_bias, levels = c("male-biased", "female-biased")))

fig_m1_con_legs <- ggplot(con_df_m1_legs, aes(estimate, population, colour = sex_bias)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), position = position_dodge(width = 0.6)) +
  geom_text(aes(x = asymp.UCL, label = stars), position = position_dodge(width = 0.6),
            hjust = -0.3, size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = sb_cols[c("male-biased", "female-biased")],
                      labels = c("male-biased" = "(male-biased) - unbiased",
                                 "female-biased" = "(female-biased) - unbiased")) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  facet_wrap(~ ChrType, scales = "free_x") +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Legs (m1)",
       caption = "Stars: each class vs unbiased genes within the same chromosome type and population (Dunnett-adjusted).") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", plot.caption = element_text(size = 8))
fig_m1_con_legs
ggsave(file.path(LG_DIR, "m1_contrasts_population_sexbias_chr.png"), fig_m1_con_legs,
       width = 10, height = 4.5, dpi = 300)

## d. estimated means, one panel per population ----
fig_m1_panels_legs <- ggplot(em_df_m1_legs, aes(sex_bias, emmean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(position = position_dodge(width = 0.4)) +
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  position = position_dodge(width = 0.4), size = 0.45) +
  geom_text(aes(y = asymp.UCL, label = stars),
            position = position_dodge(width = 0.4), vjust = -0.3, size = 4,
            show.legend = FALSE) +
  scale_colour_manual(values = chr_cols) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ population, nrow = 1) +
  labs(x = NULL, y = "Estimated log2FC", colour = NULL,
       title = "Legs (m1)",
       caption = "Stars: vs unbiased genes within the same chromosome type and population") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        plot.caption = element_text(size = 8))
fig_m1_panels_legs
ggsave(file.path(LG_DIR, "m1_estimated_means_by_population_panels.png"), fig_m1_panels_legs,
       width = 12, height = 4.5, dpi = 300)


# m4_ovary_nolbm ---------------------------------------------------------------

# sex_bias * ChrType + sex_bias * population + (1 | OG)
# Same as m4_ovary but WITHOUT log2(baseMean): baseMean averages Cli AND
# parthenogen expression, so it partly contains the response and distorts the
# estimated means. Without it, emmeans match the raw means.
# Male-biased on X returns nonEst: there are no male-biased X genes in gonads.

m4_ovary_nolbm <- lmer(lfc ~ sex_bias * ChrType + sex_bias * population + (1 | OG), data = dat_ovary)

## a. Model summary ----
summary(m4_ovary_nolbm)
car::Anova(m4_ovary_nolbm, type = 2)
icc(m4_ovary_nolbm)
r2(m4_ovary_nolbm)

write_csv(as.data.frame(car::Anova(m4_ovary_nolbm, type = 2)) %>%
            rownames_to_column("Term") %>% dplyr::mutate(model = "m4_nolbm", tissue = "gonads"),
          file.path(OV_DIR, "m4_nolbm_anova_typeII.csv"))

## b. Diagnostics ----
pdf(file.path(OV_DIR, "m4_nolbm_diagnostics.pdf"), width = 10, height = 12)
print(check_model(m4_ovary_nolbm))
dev.off()

check_collinearity(m4_ovary_nolbm)     # VIFs inflated by the interaction terms

res_m4_nolbm <- simulateResiduals(m4_ovary_nolbm, n = 250)
pdf(file.path(OV_DIR, "m4_nolbm_dharma.pdf"), width = 8, height = 6)
plot(res_m4_nolbm)
plotResiduals(res_m4_nolbm, form = dat_ovary$sex_bias)
plotResiduals(res_m4_nolbm, form = dat_ovary$ChrType)
plotResiduals(res_m4_nolbm, form = dat_ovary$population)
dev.off()

## c. Contrasts, averaged over populations ----
# sex bias within each chromosome type (the masculinisation / feminisation test)
em_m4n  <- emmeans(m4_ovary_nolbm, ~ sex_bias | ChrType)
em_m4n
con_m4n <- contrast(em_m4n, "trt.vs.ctrl")
summary(con_m4n, infer = TRUE)

# X vs autosomes within each sex-bias class
con_m4n_chr <- pairs(emmeans(m4_ovary_nolbm, ~ ChrType | sex_bias))
summary(con_m4n_chr, infer = TRUE)

# interaction contrast: (biased - unbiased) on autosomes vs X
con_m4n_int <- contrast(emmeans(m4_ovary_nolbm, ~ sex_bias * ChrType),
                        interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4n_int, infer = TRUE)

# sex bias averaged over chromosomes
em_m4n_sb  <- emmeans(m4_ovary_nolbm, ~ sex_bias)
con_m4n_sb <- contrast(em_m4n_sb, "trt.vs.ctrl")
summary(con_m4n_sb, infer = TRUE)

## d. Contrasts within each population ----
em_m4n_pop  <- emmeans(m4_ovary_nolbm, ~ sex_bias | population)
con_m4n_pop <- contrast(em_m4n_pop, "trt.vs.ctrl")
summary(con_m4n_pop, infer = TRUE)

# same, split by chromosome type as well
em_m4n_pop_chr  <- emmeans(m4_ovary_nolbm, ~ sex_bias | ChrType * population)
con_m4n_pop_chr <- contrast(em_m4n_pop_chr, "trt.vs.ctrl")
summary(con_m4n_pop_chr, infer = TRUE)

# does the sex-bias effect differ between populations? (the sex_bias:population term)
con_m4n_sbpop <- contrast(emmeans(m4_ovary_nolbm, ~ sex_bias * population),
                          interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4n_sbpop, infer = TRUE)

## e. Compiled tables for Excel ----
# compile_contrasts() must be defined first (move it to the setup section)
contrast_table_m4n <- bind_rows(
  compile_contrasts(con_m4n,         "m4_ovary_nolbm", "~ sex_bias | ChrType",                  NA),
  compile_contrasts(con_m4n_int,     "m4_ovary_nolbm", "~ sex_bias * ChrType (interaction)",    "averaged over populations"),
  compile_contrasts(con_m4n_pop,     "m4_ovary_nolbm", "~ sex_bias | population",               NA),
  compile_contrasts(con_m4n_chr,     "m4_ovary_nolbm", "~ ChrType | sex_bias",                  NA),
  compile_contrasts(con_m4n_sb,      "m4_ovary_nolbm", "~ sex_bias",                            "A + X"),
  compile_contrasts(con_m4n_pop_chr, "m4_ovary_nolbm", "~ sex_bias | ChrType * population",     NA),
  compile_contrasts(con_m4n_sbpop,   "m4_ovary_nolbm", "~ sex_bias * population (interaction)", NA)
) %>%
  dplyr::transmute(Model, Comparison, `Pairwise contrast`, Group,
                   `Estimate (log2 diff)` = Estimate_log2, SE, `Z ratio`,
                   `P (adjusted)` = P_formatted, Significant, Adjustment)

em_m4n_df <- as.data.frame(summary(em_m4n, infer = TRUE)) %>%
  dplyr::filter(!is.na(emmean)) %>%
  dplyr::transmute(Model = "m4_ovary_nolbm", sex_bias, ChrType,
                   `Estimated log2FC` = round(emmean, 3), SE = round(SE, 3),
                   `95% CI` = paste0("[", round(asymp.LCL, 3), ", ", round(asymp.UCL, 3), "]"))

contrast_table_m4n
em_m4n_df
writexl::write_xlsx(list(contrasts = contrast_table_m4n, estimated_means = em_m4n_df),
                    file.path(OV_DIR, "m4_nolbm_emmeans_and_contrasts.xlsx"))

## f. Plots ----
em_df_m4n <- as.data.frame(summary(em_m4n, infer = TRUE)) %>% dplyr::filter(!is.na(emmean))

# estimated means; the line is drawn only for autosomes because an unbroken
# X line would imply a male-biased X value that does not exist
fig_m4n_means <- ggplot(em_df_m4n, aes(sex_bias, emmean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(data = dplyr::filter(em_df_m4n, ChrType == "Autosomes"),
            position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.12,
                position = position_dodge(width = 0.3)) +
  scale_colour_manual(values = chr_cols) +
  labs(x = NULL, y = "Estimated log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Gonads (m4, no lbm)", caption = "No male-biased X-linked genes in gonads") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_m4n_means
ggsave(file.path(OV_DIR, "m4_nolbm_estimated_means.png"), fig_m4n_means,
       width = 6, height = 4.5, dpi = 300)

# contrasts vs unbiased, per population and chromosome (forest)
con_df_m4n_pop_chr <- as.data.frame(summary(con_m4n_pop_chr, infer = TRUE)) %>%
  tibble::as_tibble() %>%
  dplyr::filter(!is.na(estimate)) %>%
  dplyr::mutate(
    sex_bias = dplyr::case_when(
      grepl("^\\(?male-biased",   contrast) ~ "male-biased",
      grepl("^\\(?female-biased", contrast) ~ "female-biased"),
    sex_bias = factor(sex_bias, levels = c("male-biased", "female-biased")),
    stars = dplyr::case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns")
  )

fig_m4n_con_pop_chr <- ggplot(con_df_m4n_pop_chr, aes(estimate, population, colour = sex_bias)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), position = position_dodge(width = 0.6)) +
  geom_text(aes(x = asymp.UCL, label = stars), position = position_dodge(width = 0.6),
            hjust = -0.3, size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = sb_cols[c("male-biased", "female-biased")],
                      labels = c("male-biased" = "(male-biased) - unbiased",
                                 "female-biased" = "(female-biased) - unbiased")) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ ChrType, scales = "free_x") +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Gonads (m4, no lbm)") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
fig_m4n_con_pop_chr
ggsave(file.path(OV_DIR, "m4_nolbm_contrasts_population_sexbias_chr.png"), fig_m4n_con_pop_chr,
       width = 10, height = 4.5, dpi = 300)


# m4_legs_nolbm ----------------------------------------------------------------
# sex_bias * ChrType + sex_bias * population + (1 | OG)
# Same as m4_legs but WITHOUT log2(baseMean). All six cells exist in legs.

m4_legs_nolbm <- lmer(lfc ~ sex_bias * ChrType + sex_bias * population + (1 | OG), data = dat_legs)

## a. Model summary ----
summary(m4_legs_nolbm)
car::Anova(m4_legs_nolbm, type = 2)
icc(m4_legs_nolbm)
r2(m4_legs_nolbm)

write_csv(as.data.frame(car::Anova(m4_legs_nolbm, type = 2)) %>%
            rownames_to_column("Term") %>% dplyr::mutate(model = "m4_nolbm", tissue = "legs"),
          file.path(LG_DIR, "m4_nolbm_anova_typeII.csv"))

## b. Diagnostics ----
pdf(file.path(LG_DIR, "m4_nolbm_diagnostics.pdf"), width = 10, height = 12)
print(check_model(m4_legs_nolbm))
dev.off()

check_collinearity(m4_legs_nolbm)

res_m4_nolbm_legs <- simulateResiduals(m4_legs_nolbm, n = 250)
pdf(file.path(LG_DIR, "m4_nolbm_dharma.pdf"), width = 8, height = 6)
plot(res_m4_nolbm_legs)
plotResiduals(res_m4_nolbm_legs, form = dat_legs$sex_bias)
plotResiduals(res_m4_nolbm_legs, form = dat_legs$ChrType)
plotResiduals(res_m4_nolbm_legs, form = dat_legs$population)
dev.off()

## c. Contrasts, averaged over populations ----
em_m4n_legs  <- emmeans(m4_legs_nolbm, ~ sex_bias | ChrType)
em_m4n_legs
con_m4n_legs <- contrast(em_m4n_legs, "trt.vs.ctrl")
summary(con_m4n_legs, infer = TRUE)

con_m4n_chr_legs <- pairs(emmeans(m4_legs_nolbm, ~ ChrType | sex_bias))
summary(con_m4n_chr_legs, infer = TRUE)

con_m4n_int_legs <- contrast(emmeans(m4_legs_nolbm, ~ sex_bias * ChrType),
                             interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4n_int_legs, infer = TRUE)

em_m4n_sb_legs  <- emmeans(m4_legs_nolbm, ~ sex_bias)
con_m4n_sb_legs <- contrast(em_m4n_sb_legs, "trt.vs.ctrl")
summary(con_m4n_sb_legs, infer = TRUE)

## d. Contrasts within each population ----
em_m4n_pop_legs  <- emmeans(m4_legs_nolbm, ~ sex_bias | population)
con_m4n_pop_legs <- contrast(em_m4n_pop_legs, "trt.vs.ctrl")
summary(con_m4n_pop_legs, infer = TRUE)

em_m4n_pop_chr_legs  <- emmeans(m4_legs_nolbm, ~ sex_bias | ChrType * population)
con_m4n_pop_chr_legs <- contrast(em_m4n_pop_chr_legs, "trt.vs.ctrl")
summary(con_m4n_pop_chr_legs, infer = TRUE)

con_m4n_sbpop_legs <- contrast(emmeans(m4_legs_nolbm, ~ sex_bias * population),
                               interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4n_sbpop_legs, infer = TRUE)

## e. Compiled tables for Excel ----
contrast_table_m4n_legs <- bind_rows(
  compile_contrasts(con_m4n_legs,         "m4_legs_nolbm", "~ sex_bias | ChrType",                  NA),
  compile_contrasts(con_m4n_int_legs,     "m4_legs_nolbm", "~ sex_bias * ChrType (interaction)",    "averaged over populations"),
  compile_contrasts(con_m4n_pop_legs,     "m4_legs_nolbm", "~ sex_bias | population",               NA),
  compile_contrasts(con_m4n_chr_legs,     "m4_legs_nolbm", "~ ChrType | sex_bias",                  NA),
  compile_contrasts(con_m4n_sb_legs,      "m4_legs_nolbm", "~ sex_bias",                            "A + X"),
  compile_contrasts(con_m4n_pop_chr_legs, "m4_legs_nolbm", "~ sex_bias | ChrType * population",     NA),
  compile_contrasts(con_m4n_sbpop_legs,   "m4_legs_nolbm", "~ sex_bias * population (interaction)", NA)
) %>%
  dplyr::transmute(Model, Comparison, `Pairwise contrast`, Group,
                   `Estimate (log2 diff)` = Estimate_log2, SE, `Z ratio`,
                   `P (adjusted)` = P_formatted, Significant, Adjustment)

em_m4n_df_legs <- as.data.frame(summary(em_m4n_legs, infer = TRUE)) %>%
  dplyr::filter(!is.na(emmean)) %>%
  dplyr::transmute(Model = "m4_legs_nolbm", sex_bias, ChrType,
                   `Estimated log2FC` = round(emmean, 3), SE = round(SE, 3),
                   `95% CI` = paste0("[", round(asymp.LCL, 3), ", ", round(asymp.UCL, 3), "]"))

contrast_table_m4n_legs
em_m4n_df_legs
writexl::write_xlsx(list(contrasts = contrast_table_m4n_legs, estimated_means = em_m4n_df_legs),
                    file.path(LG_DIR, "m4_nolbm_emmeans_and_contrasts.xlsx"))

## f. Plots ----
em_df_m4n_legs <- as.data.frame(summary(em_m4n_legs, infer = TRUE)) %>% dplyr::filter(!is.na(emmean))

# estimated means; both lines drawn because all six cells exist in legs
fig_m4n_means_legs <- ggplot(em_df_m4n_legs, aes(sex_bias, emmean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.12,
                position = position_dodge(width = 0.3)) +
  scale_colour_manual(values = chr_cols) +
  labs(x = NULL, y = "Estimated log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Legs (m4, no lbm)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_m4n_means_legs
ggsave(file.path(LG_DIR, "m4_nolbm_estimated_means.png"), fig_m4n_means_legs,
       width = 6, height = 4.5, dpi = 300)

# contrasts vs unbiased, per population and chromosome (forest)
con_df_m4n_pop_chr_legs <- as.data.frame(summary(con_m4n_pop_chr_legs, infer = TRUE)) %>%
  tibble::as_tibble() %>%
  dplyr::filter(!is.na(estimate)) %>%
  dplyr::mutate(
    sex_bias = dplyr::case_when(
      grepl("^\\(?male-biased",   contrast) ~ "male-biased",
      grepl("^\\(?female-biased", contrast) ~ "female-biased"),
    sex_bias = factor(sex_bias, levels = c("male-biased", "female-biased")),
    stars = dplyr::case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns")
  )

fig_m4n_con_pop_chr_legs <- ggplot(con_df_m4n_pop_chr_legs, aes(estimate, population, colour = sex_bias)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), position = position_dodge(width = 0.6)) +
  geom_text(aes(x = asymp.UCL, label = stars), position = position_dodge(width = 0.6),
            hjust = -0.3, size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = sb_cols[c("male-biased", "female-biased")],
                      labels = c("male-biased" = "(male-biased) - unbiased",
                                 "female-biased" = "(female-biased) - unbiased")) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ ChrType, scales = "free_x") +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Legs (m4, no lbm)") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
fig_m4n_con_pop_chr_legs
ggsave(file.path(LG_DIR, "m4_nolbm_contrasts_population_sexbias_chr.png"), fig_m4n_con_pop_chr_legs,
       width = 10, height = 4.5, dpi = 300)


# Observed vs model: m4 with and without lbm -----------------------------------
# Two separate comparisons:
#   (1) MEANS:   observed mean vs both model estimates (like with like)
#   (2) MEDIANS: observed median vs both model estimates
# Model estimates (emmeans) are always MEANS. The median plot shows how far the
# typical gene sits from the mean because of skew in log2FC.

## a. Observed summaries per cell ----
obs_summary <- bind_rows(
  dat_legs  %>% dplyr::mutate(tissue = "Legs"),
  dat_ovary %>% dplyr::mutate(tissue = "Gonads")
) %>%
  dplyr::group_by(tissue, sex_bias, ChrType) %>%
  dplyr::summarise(n      = dplyr::n(),
                   mean   = mean(lfc),
                   se     = sd(lfc) / sqrt(n),
                   median = median(lfc),
                   q25    = quantile(lfc, 0.25),
                   q75    = quantile(lfc, 0.75),
                   .groups = "drop")

## b. Model estimates, both versions, both tissues ----
em_to_df <- function(m, tissue_label, model_label) {
  as.data.frame(summary(emmeans(m, ~ sex_bias | ChrType), infer = TRUE)) %>%
    tibble::as_tibble() %>%
    dplyr::filter(!is.na(emmean)) %>%
    dplyr::transmute(tissue = tissue_label, sex_bias, ChrType,
                     value = emmean, lower = asymp.LCL, upper = asymp.UCL, type = model_label)
}

model_est <- bind_rows(
  em_to_df(m4_legs,        "Legs",   "m4 with lbm"),
  em_to_df(m4_legs_nolbm,  "Legs",   "m4 without lbm"),
  em_to_df(m4_ovary,       "Gonads", "m4 with lbm"),
  em_to_df(m4_ovary_nolbm, "Gonads", "m4 without lbm")
)

## c. Comparison table ----
compare_tab <- obs_summary %>%
  dplyr::select(tissue, sex_bias, ChrType, n, obs_mean = mean, obs_median = median) %>%
  dplyr::left_join(model_est %>% dplyr::select(tissue, sex_bias, ChrType, type, value) %>%
                     tidyr::pivot_wider(names_from = type, values_from = value),
                   by = c("tissue", "sex_bias", "ChrType")) %>%
  dplyr::mutate(dplyr::across(where(is.double), ~ round(.x, 3)))
compare_tab %>% print(n = Inf)
write_csv(compare_tab, file.path(OUT_DIR, "04_combined", "observed_vs_m4_lbm_nolbm_table.csv"))

series_cols   <- c("Observed mean" = "black", "Observed median" = "grey45",
                   "m4 with lbm" = "firebrick", "m4 without lbm" = "steelblue")
series_shapes <- c("Observed mean" = 18, "Observed median" = 15,
                   "m4 with lbm" = 16, "m4 without lbm" = 17)
series_levels <- c("Observed mean", "Observed median", "m4 with lbm", "m4 without lbm")

## d. Plot 1: observed MEANS vs model estimates ----
plot_means <- bind_rows(
  obs_summary %>% dplyr::transmute(tissue, sex_bias, ChrType, value = mean,
                                   lower = mean - 1.96 * se, upper = mean + 1.96 * se,
                                   type = "Observed mean"),
  model_est
) %>%
  dplyr::mutate(tissue = factor(tissue, levels = c("Legs", "Gonads")),
                type   = factor(type, levels = series_levels))

fig_cmp_means <- ggplot(plot_means, aes(sex_bias, value, colour = type, shape = type)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.15,
                position = position_dodge(width = 0.6)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = series_cols, drop = TRUE) +
  scale_shape_manual(values = series_shapes, drop = TRUE) +
  facet_grid(tissue ~ ChrType, scales = "free_y") +
  labs(x = NULL, y = "log2FC (parthenogen B vs Cli)", colour = NULL, shape = NULL,
       title = "Observed means vs m4 estimates",
       caption = "Error bars: 95% CI. No male-biased X-linked genes in gonads.") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom",
        plot.caption = element_text(size = 8))
fig_cmp_means
ggsave(file.path(OUT_DIR, "04_combined", "compare_means_observed_vs_m4.png"), fig_cmp_means,
       width = 10, height = 7, dpi = 300)

## e. Plot 2: observed MEDIANS vs model estimates ----
plot_medians <- bind_rows(
  obs_summary %>% dplyr::transmute(tissue, sex_bias, ChrType, value = median,
                                   lower = NA_real_, upper = NA_real_,
                                   type = "Observed median"),
  model_est
) %>%
  dplyr::mutate(tissue = factor(tissue, levels = c("Legs", "Gonads")),
                type   = factor(type, levels = series_levels))

fig_cmp_medians <- ggplot(plot_medians, aes(sex_bias, value, colour = type, shape = type)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.15, na.rm = TRUE,
                position = position_dodge(width = 0.6)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = series_cols, drop = TRUE) +
  scale_shape_manual(values = series_shapes, drop = TRUE) +
  facet_grid(tissue ~ ChrType, scales = "free_y") +
  labs(x = NULL, y = "log2FC (parthenogen B vs Cli)", colour = NULL, shape = NULL,
       title = "Observed medians vs m4 estimates",
       caption = "Model estimates are means (95% CI); medians sit above means because log2FC is left-skewed.") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom",
        plot.caption = element_text(size = 8))
fig_cmp_medians
ggsave(file.path(OUT_DIR, "04_combined", "compare_medians_observed_vs_m4.png"), fig_cmp_medians,
       width = 10, height = 7, dpi = 300)

## f. Combined contrast tables for both no-lbm models ----
writexl::write_xlsx(
  list(gonads_contrasts = contrast_table_m4n,      gonads_means = em_m4n_df,
       legs_contrasts   = contrast_table_m4n_legs, legs_means   = em_m4n_df_legs,
       observed_vs_model = compare_tab),
  file.path(OUT_DIR, "04_combined", "m4_nolbm_emmeans_and_contrasts_both_tissues.xlsx")
)



# m4 without lbm: Anova + emmeans tables for Excel -----------------------------

## a. Type II Anova, formatted ----
anova_tidy <- function(m, model_label, tissue_label) {
  as.data.frame(car::Anova(m, type = 2)) %>%
    tibble::rownames_to_column("Term") %>%
    dplyr::transmute(
      Tissue    = tissue_label,
      Model     = model_label,
      Term,
      Chisq     = round(Chisq, 2),
      Df,
      P         = ifelse(`Pr(>Chisq)` < 0.001, "<0.001", sprintf("%.3f", `Pr(>Chisq)`)),
      Result    = fmt_term(Chisq, Df, `Pr(>Chisq)`),
      Significant = dplyr::case_when(
        `Pr(>Chisq)` < 0.001 ~ "***",
        `Pr(>Chisq)` < 0.01  ~ "**",
        `Pr(>Chisq)` < 0.05  ~ "*",
        TRUE                 ~ "ns.")
    )
}

anova_m4n <- bind_rows(
  anova_tidy(m4_ovary_nolbm, "m4_ovary_nolbm", "Gonads"),
  anova_tidy(m4_legs_nolbm,  "m4_legs_nolbm",  "Legs")
)
anova_m4n

## b. Model fit summary ----
fit_m4n <- tibble::tibble(
  Tissue         = c("Gonads", "Legs"),
  Model          = c("m4_ovary_nolbm", "m4_legs_nolbm"),
  Formula        = c(paste(deparse(formula(m4_ovary_nolbm), width.cutoff = 500), collapse = ""),
                     paste(deparse(formula(m4_legs_nolbm),  width.cutoff = 500), collapse = "")),
  N_obs          = c(nobs(m4_ovary_nolbm), nobs(m4_legs_nolbm)),
  N_OG           = c(dplyr::n_distinct(dat_ovary$OG), dplyr::n_distinct(dat_legs$OG)),
  AIC_ML         = round(c(AIC(refitML(m4_ovary_nolbm)), AIC(refitML(m4_legs_nolbm))), 2),
  ICC_adjusted   = round(c(icc(m4_ovary_nolbm)$ICC_adjusted, icc(m4_legs_nolbm)$ICC_adjusted), 3),
  R2_marginal    = round(c(r2(m4_ovary_nolbm)$R2_marginal,    r2(m4_legs_nolbm)$R2_marginal), 3),
  R2_conditional = round(c(r2(m4_ovary_nolbm)$R2_conditional, r2(m4_legs_nolbm)$R2_conditional), 3)
)
fit_m4n

## c. Estimated means (emmeans) ----
emmeans_m4n <- bind_rows(
  em_m4n_df      %>% dplyr::mutate(Tissue = "Gonads", .before = 1),
  em_m4n_df_legs %>% dplyr::mutate(Tissue = "Legs",   .before = 1)
)
emmeans_m4n

## d. Contrasts ----
contrasts_m4n <- bind_rows(
  contrast_table_m4n      %>% dplyr::mutate(Tissue = "Gonads", .before = 1),
  contrast_table_m4n_legs %>% dplyr::mutate(Tissue = "Legs",   .before = 1)
)
contrasts_m4n

## e. Write one workbook ----
writexl::write_xlsx(
  list(model_fit       = fit_m4n,
       anova_typeII    = anova_m4n,
       estimated_means = emmeans_m4n,
       contrasts       = contrasts_m4n),
  file.path(OUT_DIR, "04_combined", "m4_nolbm_anova_emmeans_contrasts.xlsx")
)















