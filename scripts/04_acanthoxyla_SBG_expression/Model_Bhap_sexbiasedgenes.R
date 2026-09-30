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
CB_DIR <- file.path(OUT_DIR, "04_combined")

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


## Helpers ----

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

# Helper to turn a Type II Anova into an Excel-ready table
anova_tidy <- function(m, model_label, tissue_label) {
  as.data.frame(car::Anova(m, type = 2)) %>%
    tibble::rownames_to_column("Term") %>%
    dplyr::transmute(Tissue = tissue_label, Model = model_label, Term,
                     Chisq  = round(Chisq, 2), Df,
                     P      = ifelse(`Pr(>Chisq)` < 0.001, "<0.001", sprintf("%.3f", `Pr(>Chisq)`)),
                     Result = fmt_term(Chisq, Df, `Pr(>Chisq)`),
                     Significant = dplyr::case_when(`Pr(>Chisq)` < 0.001 ~ "***",
                                                    `Pr(>Chisq)` < 0.01  ~ "**",
                                                    `Pr(>Chisq)` < 0.05  ~ "*",
                                                    TRUE                 ~ "ns."))
}

# Helper to turn one contrast object into Excel-ready rows
# NOTE: these are Gaussian models on log2FC, so the effect is a DIFFERENCE in
# log2 units (not a ratio as in the Gamma/log-link HEB models).
# Rows with nonEst (male-biased X in gonads) are dropped.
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
  # Calculates and scales log2baseMean within tissue
  # NOTE: baseMean = mean of normalised counts over Cli AND parthenogen samples,
  # so lbm partly contains the response; kept only for the with-lbm comparison
  mutate(lbm = as.numeric(scale(log2(baseMean)))) %>%
  ungroup() %>%
  # Setting as factor
  mutate(sex_bias   = factor(sex_bias, levels = sex_bias_order),   # ref = unbiased
         ChrType    = factor(ChrType, levels = c("Autosomes", "X")),
         population = factor(population, levels = pop_order),
         lineage    = factor(lineage, levels = c("AXG", "AXP", "AXI")),
         OG         = factor(OG),
         OG_lineage = factor(paste(OG, lineage, sep = "_"))) # implicit nesting

dat_legs  <- dat %>% filter(tissue == "legs") %>% droplevels()
dim(dat_legs) #17376 x 17

dat_ovary <- dat %>% filter(tissue == "ovaries") %>% droplevels()
dim(dat_ovary) #19504 x 17

# How many genes survive in each cell?
dat %>% dplyr::count(tissue, sex_bias, ChrType, population)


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


## d. X enrichment of MBG and FBG separately ----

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

# mean LFC
dat %>%
  dplyr::group_by(tissue, ChrType) %>%
  dplyr::summarise(n      = dplyr::n(),
                   mean   = mean(lfc),
                   se     = sd(lfc) / sqrt(n),
                   lower  = mean - 1.96 * se,
                   upper  = mean + 1.96 * se,
                   median = median(lfc),
                   .groups = "drop")

#plots the median, diamond for mean
p_box <- ggplot(dat, aes(sex_bias, lfc, fill = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_boxplot(outlier.alpha = 0.1, position = position_dodge(width = 0.8)) +
  stat_summary(aes(group = ChrType), fun = mean, geom = "point", shape = 23, size = 2.5,
               fill = "white", colour = "black", position = position_dodge(width = 0.8)) +
  facet_grid(tissue ~ population) +
  coord_cartesian(ylim = quantile(dat$lfc, c(0.01, 0.99))) +
  labs(x = NULL, y = "log2FC (parthenogen B vs Cli)",
       caption = "Line = median; diamond = mean, per chromosome type") +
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

# Cli vs parthenogen B expression (vertical distance from the line = log2FC)
ggplot(dat, aes(log2(mean_cli), log2(mean_B))) +
  geom_hex(bins = 80) +
  geom_abline(slope = 1, intercept = 0, colour = "red", linetype = 2) +
  scale_fill_viridis_c(trans = "log10") +
  facet_wrap(~ tissue) +
  labs(x = "log2 mean expression, Cli", y = "log2 mean expression, parthenogen B",
       caption = "Red dashed line: equal expression (log2FC = 0)") +
  theme_bw(base_size = 12)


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


# 6. Testing random-effects structure in gonads --------------------------------
# Testing only the random effects here, keeping the fixed effects constant

## a. Design reminder 
dat_ovary %>% dplyr::count(sex_bias, ChrType)          # note: 0 male-biased X genes
dat_ovary %>% dplyr::count(population)
dat_ovary %>% dplyr::summarise(n_OG = dplyr::n_distinct(OG),
                               n_OG_lineage = dplyr::n_distinct(OG_lineage))

## b. Models
m_lm_ovary  <- lm(lfc ~ sex_bias * ChrType * population + lbm, data = dat_ovary)
m_re1_ovary <- lmer(lfc ~ sex_bias * ChrType * population + lbm + (1 | OG), data = dat_ovary)

summary(m_re1_ovary)    
icc(m_re1_ovary)  
# adjusted ICC ~0.57: 57% between genes, 43% within genes across pops
check_model(m_re1_ovary)

# is (1 | OG) needed? = yes, very significant
anova(m_re1_ovary, m_lm_ovary)     

re_ovary <- as.data.frame(anova(m_re1_ovary, m_lm_ovary)) %>%
  tibble::rownames_to_column("model") %>%
  dplyr::mutate(tissue = "ovaries", test = "OG random intercept")
re_ovary
write_csv(re_ovary, file.path(OV_DIR, "random_effects_LRT.csv"))


# 7. Gonads: models ------------------------------------------------------------

# NOTE: gonads have 0 male-biased X genes, so any model containing
# sex_bias:ChrType is rank deficient. lmer drops that coefficient (warning
# expected); the LRTs are still correct and emmeans returns nonEst for that cell.

## a. DISCONTINUED: Models with lbm ----
m1_ovary <- lmer(lfc ~ sex_bias * ChrType * population + lbm + (1 | OG), data = dat_ovary)

m2_ovary <- lmer(lfc ~ sex_bias + ChrType + population +
                   sex_bias:ChrType + sex_bias:population + ChrType:population +
                   lbm + (1 | OG), data = dat_ovary)

m3_ovary <- lmer(lfc ~ sex_bias * ChrType + population + lbm + (1 | OG), data = dat_ovary)

m4_ovary <- lmer(lfc ~ sex_bias + ChrType + population +
                   sex_bias:ChrType + sex_bias:population + lbm + (1 | OG), data = dat_ovary)

m5_ovary <- lmer(lfc ~ sex_bias + ChrType + population +
                   sex_bias:population + lbm + (1 | OG), data = dat_ovary)

m6_ovary <- lmer(lfc ~ sex_bias + ChrType + population + lbm + (1 | OG), data = dat_ovary)

m7_ovary <- lmer(lfc ~ ChrType + population + lbm + (1 | OG), data = dat_ovary)

m8_ovary <- lmer(lfc ~ sex_bias + ChrType + population +
                   ChrType:population + lbm + (1 | OG), data = dat_ovary)

m9_ovary <- lmer(lfc ~ sex_bias + ChrType + population +
                   sex_bias:ChrType + ChrType:population + lbm + (1 | OG), data = dat_ovary)


# LRT
car::Anova(m1_ovary, type = 2)
car::Anova(m2_ovary, type = 2)
car::Anova(m3_ovary, type = 2)
car::Anova(m4_ovary, type = 2)
car::Anova(m5_ovary, type = 2)
car::Anova(m6_ovary, type = 2)
car::Anova(m7_ovary, type = 2)
car::Anova(m8_ovary, type = 2)
car::Anova(m9_ovary, type = 2)

## b. Models without lbm ----

# baseMean averages Cli AND parthenogen expression
# within an OG the Cli reference is fixed, so lbm and log2FC are mechanically coupled
m1_ovary_nolbm <- lmer(lfc ~ sex_bias * ChrType * population + (1 | OG), data = dat_ovary)

m2_ovary_nolbm <- lmer(lfc ~ sex_bias + ChrType + population +
                         sex_bias:ChrType + sex_bias:population + ChrType:population +
                         (1 | OG), data = dat_ovary)

m3_ovary_nolbm <- lmer(lfc ~ sex_bias * ChrType + population + (1 | OG), data = dat_ovary)

m4_ovary_nolbm <- lmer(lfc ~ sex_bias + ChrType + population +
                         sex_bias:ChrType + sex_bias:population + (1 | OG), data = dat_ovary)

m5_ovary_nolbm <- lmer(lfc ~ sex_bias + ChrType + population +
                         sex_bias:population + (1 | OG), data = dat_ovary)

m6_ovary_nolbm <- lmer(lfc ~ sex_bias + ChrType + population + (1 | OG), data = dat_ovary)

m7_ovary_nolbm <- lmer(lfc ~ ChrType + population + (1 | OG), data = dat_ovary)

m8_ovary_nolbm <- lmer(lfc ~ sex_bias + ChrType + population +
                         ChrType:population + (1 | OG), data = dat_ovary)

m9_ovary_nolbm <- lmer(lfc ~ sex_bias + ChrType + population +
                         sex_bias:ChrType + ChrType:population + (1 | OG), data = dat_ovary)

# LRT no lbm
car::Anova(m1_ovary_nolbm, type = 2)
car::Anova(m2_ovary_nolbm, type = 2)
car::Anova(m3_ovary_nolbm, type = 2)
car::Anova(m4_ovary_nolbm, type = 2)
car::Anova(m5_ovary_nolbm, type = 2)
car::Anova(m6_ovary_nolbm, type = 2)
car::Anova(m7_ovary_nolbm, type = 2)
car::Anova(m8_ovary_nolbm, type = 2)
car::Anova(m9_ovary_nolbm, type = 2)


# Save LRT results to excel
model_list_ovary <- list(
  "m1" = m1_ovary, "m2" = m2_ovary, "m3" = m3_ovary, "m4" = m4_ovary, "m5" = m5_ovary,
  "m6" = m6_ovary, "m7" = m7_ovary, "m8" = m8_ovary, "m9" = m9_ovary,
  "m1_nolbm" = m1_ovary_nolbm, "m2_nolbm" = m2_ovary_nolbm, "m3_nolbm" = m3_ovary_nolbm,
  "m4_nolbm" = m4_ovary_nolbm, "m5_nolbm" = m5_ovary_nolbm, "m6_nolbm" = m6_ovary_nolbm,
  "m7_nolbm" = m7_ovary_nolbm, "m8_nolbm" = m8_ovary_nolbm, "m9_nolbm" = m9_ovary_nolbm
)

terms_wanted <- c("sex_bias", "ChrType", "sex_bias:ChrType", "sex_bias:population",
                  "ChrType:population", "sex_bias:ChrType:population", "population", "lbm")

model_table_ovary <- NULL

for (code in names(model_list_ovary)) {
  m  <- model_list_ovary[[code]]
  mm <- refitML(m)
  a  <- as.data.frame(car::Anova(m, type = 2)) %>% rownames_to_column("term")
  
  row <- tibble(
    `Model code` = code,
    Type         = "LMM (Gaussian)",
    Response     = "log2FC (parthenogen B vs Cli)",
    Formula      = paste(deparse(formula(m), width.cutoff = 500), collapse = ""),
    Dataset      = paste0("gonads, ogset2, concordant ChrType, expression >= ", EXPR_MIN),
    AIC          = round(AIC(mm), 2),
    BIC          = round(BIC(mm), 2)
  )
  
  # one column per fixed effect, "-" when the term is not in the model
  for (tm in terms_wanted) {
    r <- a %>% dplyr::filter(term == tm)
    row[[tm]] <- if (nrow(r) == 0) "-" else
      paste0("X2(", r$Df, ")=", sprintf("%.2f", r$Chisq), ", ",
             ifelse(r$`Pr(>Chisq)` < 0.001, "P<0.001", paste0("P=", sprintf("%.3f", r$`Pr(>Chisq)`))))
  }
  
  model_table_ovary <- bind_rows(model_table_ovary, row)
}

model_table_ovary <- model_table_ovary %>%
  dplyr::rename(log2basemean = lbm) %>%
  dplyr::arrange(AIC) %>%
  dplyr::mutate(delta_AIC = round(AIC - min(AIC), 2), .after = BIC)

model_table_ovary
write_csv(model_table_ovary, file.path(OV_DIR, "model_table_gonads.csv"))



## d. Observed data ----
# boxplot: line = median, diamond = mean
fig_raw_ovary <- ggplot(dat_ovary, aes(sex_bias, lfc, fill = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.8)) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2.5, fill = "white",
               position = position_dodge(width = 0.8)) +
  scale_fill_manual(values = c("Autosomes" = "grey70", "X" = "orange")) +
  coord_cartesian(ylim = c(-4, 4)) +
  scale_y_continuous(breaks = seq(-4, 4, 1)) +
  labs(x = NULL, y = "log2FC (observed)", fill = NULL, title = "Gonads: observed",
       caption = "Line = median; diamond = mean. Outliers beyond the axis are not shown") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_raw_ovary



# m4_ovary (discontinued) -------------------------------------------------------------------

summary(m4_ovary)
car::Anova(m4_ovary, type = 2)
icc(m4_ovary)
r2(m4_ovary)

pdf(file.path(OV_DIR, "m4_diagnostics.pdf"), width = 10, height = 12)
print(check_model(m4_ovary))
dev.off()

check_collinearity(m4_ovary)     # VIFs inflated by the interaction terms

res_m4_ov <- simulateResiduals(m4_ovary, n = 250)
pdf(file.path(OV_DIR, "m4_dharma.pdf"), width = 8, height = 6)
plot(res_m4_ov)
plotResiduals(res_m4_ov, form = dat_ovary$sex_bias)
plotResiduals(res_m4_ov, form = dat_ovary$ChrType)
plotResiduals(res_m4_ov, form = dat_ovary$population)
dev.off()

# emmeans contrasts, averaged over populations 
# sex bias within each chromosome type (the masculinisation / feminisation test)
em_m4_ov  <- emmeans(m4_ovary, ~ sex_bias | ChrType)
em_m4_ov
con_m4_ov <- contrast(em_m4_ov, "trt.vs.ctrl")
summary(con_m4_ov, infer = TRUE)

# X vs autosomes within each sex-bias class
con_m4_ov_chr <- pairs(emmeans(m4_ovary, ~ ChrType | sex_bias))
summary(con_m4_ov_chr, infer = TRUE)

# interaction contrast: (biased - unbiased) on autosomes vs X
con_m4_ov_int <- contrast(emmeans(m4_ovary, ~ sex_bias * ChrType),
                          interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4_ov_int, infer = TRUE)

# sex bias averaged over chromosomes
con_m4_ov_sb <- contrast(emmeans(m4_ovary, ~ sex_bias), "trt.vs.ctrl")
summary(con_m4_ov_sb, infer = TRUE)

# contrasts within each population
con_m4_ov_pop <- contrast(emmeans(m4_ovary, ~ sex_bias | population), "trt.vs.ctrl")
summary(con_m4_ov_pop, infer = TRUE)

# same, split by chromosome type as well
con_m4_ov_pop_chr <- contrast(emmeans(m4_ovary, ~ sex_bias | ChrType * population), "trt.vs.ctrl")
summary(con_m4_ov_pop_chr, infer = TRUE)

# does the sex-bias effect differ between populations? (the sex_bias:population term)
con_m4_ov_sbpop <- contrast(emmeans(m4_ovary, ~ sex_bias * population),
                            interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4_ov_sbpop, infer = TRUE)

# compiled tables for Excel
contrast_table_m4_ov <- bind_rows(
  compile_contrasts(con_m4_ov,         "m4_ovary", "~ sex_bias | ChrType",                  NA),
  compile_contrasts(con_m4_ov_int,     "m4_ovary", "~ sex_bias * ChrType (interaction)",    "averaged over populations"),
  compile_contrasts(con_m4_ov_pop,     "m4_ovary", "~ sex_bias | population",               NA),
  compile_contrasts(con_m4_ov_chr,     "m4_ovary", "~ ChrType | sex_bias",                  NA),
  compile_contrasts(con_m4_ov_sb,      "m4_ovary", "~ sex_bias",                            "A + X"),
  compile_contrasts(con_m4_ov_pop_chr, "m4_ovary", "~ sex_bias | ChrType * population",     NA),
  compile_contrasts(con_m4_ov_sbpop,   "m4_ovary", "~ sex_bias * population (interaction)", NA)
) %>%
  dplyr::transmute(Tissue = "Gonads", Model, Comparison, `Pairwise contrast`, Group,
                   `Estimate (log2 diff)` = Estimate_log2, SE, `Z ratio`,
                   `P (adjusted)` = P_formatted, Significant, Adjustment)
contrast_table_m4_ov

em_df_m4_ov <- as.data.frame(summary(em_m4_ov, infer = TRUE)) %>%
  tibble::as_tibble() %>%
  dplyr::filter(!is.na(emmean))

em_table_m4_ov <- em_df_m4_ov %>%
  dplyr::transmute(Tissue = "Gonads", Model = "m4_ovary", sex_bias, ChrType,
                   `Estimated log2FC` = round(emmean, 3), SE = round(SE, 3),
                   `95% CI` = paste0("[", round(asymp.LCL, 3), ", ", round(asymp.UCL, 3), "]"))
em_table_m4_ov

writexl::write_xlsx(list(model_fit = fit_m4_ov, anova_typeII = anova_m4_ov,
                         estimated_means = em_table_m4_ov, contrasts = contrast_table_m4_ov),
                    file.path(OV_DIR, "m4_anova_emmeans_contrasts.xlsx"))

# plots
# estimated means; a line is drawn only where all three classes exist
# (an unbroken gonad X line would imply a male-biased X value that does not exist)
fig_m4_ov_means <- ggplot(em_df_m4_ov, aes(sex_bias, emmean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(data = em_df_m4_ov %>% dplyr::group_by(ChrType) %>% dplyr::filter(dplyr::n() == 3),
            position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.12,
                position = position_dodge(width = 0.3)) +
  scale_colour_manual(values = chr_cols) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 8)) +
  labs(x = NULL, y = "Estimated log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Gonads (m4_ovary)",
       caption = "No male-biased X-linked genes in gonads") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_m4_ov_means
ggsave(file.path(OV_DIR, "m4_estimated_means.png"), fig_m4_ov_means,
       width = 6, height = 4.5, dpi = 300)

# observed + model estimates side by side
obs_ovary <- dat_ovary %>%
  dplyr::group_by(sex_bias, ChrType) %>%
  dplyr::summarise(n = dplyr::n(), mean = mean(lfc), se = sd(lfc) / sqrt(n),
                   lower = mean - 1.96 * se, upper = mean + 1.96 * se,
                   .groups = "drop")
obs_ovary

# shared y-axis so the panels are directly comparable
ylim_ovary <- range(c(obs_ovary$lower, obs_ovary$upper,
                      em_df_m4_ov$asymp.LCL, em_df_m4_ov$asymp.UCL))

# observed means; a line is drawn only where all three classes exist
fig_obs_ovary <- ggplot(obs_ovary, aes(sex_bias, mean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(data = obs_ovary %>% dplyr::group_by(ChrType) %>% dplyr::filter(dplyr::n() == 3),
            position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5, shape = 18) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.12,
                position = position_dodge(width = 0.3)) +
  geom_text(aes(y = upper, label = paste0("n=", n)), vjust = -0.6, size = 3,
            position = position_dodge(width = 0.3), show.legend = FALSE) +
  scale_colour_manual(values = chr_cols) +
  coord_cartesian(ylim = c(-1,1)) +
  labs(x = NULL, y = "Mean log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Gonads: observed means (95% CI)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_obs_ovary

# observed + model estimates side by side, same y-axis
fig_m4_ov_raw_est <- (fig_obs_ovary + (fig_m4_ov_means + coord_cartesian(ylim = ylim_ovary))) +
  patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom")

fig_m4_ov_raw_est
ggsave(file.path(OV_DIR, "m4_observed_and_estimated.png"), fig_m4_ov_raw_est,
       width = 11, height = 4.5, dpi = 300)


# contrasts vs unbiased, per population and chromosome (forest)
# contrast labels look like "(male-biased) - unbiased", so allow the bracket
forest_m4_ov <- as.data.frame(summary(con_m4_ov_pop_chr, infer = TRUE)) %>%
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

fig_m4_ov_forest <- ggplot(forest_m4_ov, aes(estimate, population, colour = sex_bias)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), position = position_dodge(width = 0.6)) +
  geom_text(aes(x = asymp.UCL, label = stars), position = position_dodge(width = 0.6),
            hjust = -0.3, size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = sb_cols[c("male-biased", "female-biased")],
                      labels = c("male-biased"   = "(male-biased) - unbiased",
                                 "female-biased" = "(female-biased) - unbiased")) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ ChrType, scales = "free_x") +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Gonads (m4_ovary)") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
fig_m4_ov_forest
ggsave(file.path(OV_DIR, "m4_contrasts_population_sexbias_chr.png"), fig_m4_ov_forest,
       width = 10, height = 4.5, dpi = 300)


# m4_ovary_nolbm --------------------------------------------------------------

summary(m4_ovary_nolbm)
car::Anova(m4_ovary_nolbm, type = 2)
icc(m4_ovary_nolbm)
r2(m4_ovary_nolbm)

pdf(file.path(OV_DIR, "m4_nolbm_diagnostics.pdf"), width = 10, height = 12)
print(check_model(m4_ovary_nolbm))
dev.off()

check_collinearity(m4_ovary_nolbm)     # VIFs inflated by the interaction terms

res_m4n_ov <- simulateResiduals(m4_ovary_nolbm, n = 250)
pdf(file.path(OV_DIR, "m4_nolbm_dharma.pdf"), width = 8, height = 6)
plot(res_m4n_ov)
plotResiduals(res_m4n_ov, form = dat_ovary$sex_bias)
plotResiduals(res_m4n_ov, form = dat_ovary$ChrType)
plotResiduals(res_m4n_ov, form = dat_ovary$population)
dev.off()


# emmeans contrasts, averaged over populations
# sex bias within each chromosome type (the masculinisation / feminisation test)
em_m4n_ov  <- emmeans(m4_ovary_nolbm, ~ sex_bias | ChrType)
em_m4n_ov
con_m4n_ov <- contrast(em_m4n_ov, "trt.vs.ctrl")
summary(con_m4n_ov, infer = TRUE)

# X vs autosomes within each sex-bias class
con_m4n_ov_chr <- pairs(emmeans(m4_ovary_nolbm, ~ ChrType | sex_bias))
summary(con_m4n_ov_chr, infer = TRUE)

# interaction contrast: (biased - unbiased) on autosomes vs X
con_m4n_ov_int <- contrast(emmeans(m4_ovary_nolbm, ~ sex_bias * ChrType),
                           interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4n_ov_int, infer = TRUE)

# sex bias averaged over chromosomes
con_m4n_ov_sb <- contrast(emmeans(m4_ovary_nolbm, ~ sex_bias), "trt.vs.ctrl")
summary(con_m4n_ov_sb, infer = TRUE)

# contrasts within each population
con_m4n_ov_pop <- contrast(emmeans(m4_ovary_nolbm, ~ sex_bias | population), "trt.vs.ctrl")
summary(con_m4n_ov_pop, infer = TRUE)

# same, split by chromosome type as well
con_m4n_ov_pop_chr <- contrast(emmeans(m4_ovary_nolbm, ~ sex_bias | ChrType * population), "trt.vs.ctrl")
summary(con_m4n_ov_pop_chr, infer = TRUE)

# does the sex-bias effect differ between populations? (the sex_bias:population term)
con_m4n_ov_sbpop <- contrast(emmeans(m4_ovary_nolbm, ~ sex_bias * population),
                             interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4n_ov_sbpop, infer = TRUE)

# compiled tables for Excel
contrast_table_m4n_ov <- bind_rows(
  compile_contrasts(con_m4n_ov,         "m4_ovary_nolbm", "~ sex_bias | ChrType",                  NA),
  compile_contrasts(con_m4n_ov_int,     "m4_ovary_nolbm", "~ sex_bias * ChrType (interaction)",    "averaged over populations"),
  compile_contrasts(con_m4n_ov_pop,     "m4_ovary_nolbm", "~ sex_bias | population",               NA),
  compile_contrasts(con_m4n_ov_chr,     "m4_ovary_nolbm", "~ ChrType | sex_bias",                  NA),
  compile_contrasts(con_m4n_ov_sb,      "m4_ovary_nolbm", "~ sex_bias",                            "A + X"),
  compile_contrasts(con_m4n_ov_pop_chr, "m4_ovary_nolbm", "~ sex_bias | ChrType * population",     NA),
  compile_contrasts(con_m4n_ov_sbpop,   "m4_ovary_nolbm", "~ sex_bias * population (interaction)", NA)
) %>%
  dplyr::transmute(Tissue = "Gonads", Model, Comparison, `Pairwise contrast`, Group,
                   `Estimate (log2 diff)` = Estimate_log2, SE, `Z ratio`,
                   `P (adjusted)` = P_formatted, Significant, Adjustment)
contrast_table_m4n_ov

em_df_m4n_ov <- as.data.frame(summary(em_m4n_ov, infer = TRUE)) %>%
  tibble::as_tibble() %>%
  dplyr::filter(!is.na(emmean))

em_table_m4n_ov <- em_df_m4n_ov %>%
  dplyr::transmute(Tissue = "Gonads", Model = "m4_ovary_nolbm", sex_bias, ChrType,
                   `Estimated log2FC` = round(emmean, 3), SE = round(SE, 3),
                   `95% CI` = paste0("[", round(asymp.LCL, 3), ", ", round(asymp.UCL, 3), "]"))
em_table_m4n_ov

anova_m4n_ov <- as.data.frame(car::Anova(m4_ovary_nolbm, type = 2)) %>%
  rownames_to_column("Term") %>%
  dplyr::transmute(Tissue = "Gonads", Model = "m4_ovary_nolbm", Term,
                   Chisq = round(Chisq, 2), Df,
                   P = ifelse(`Pr(>Chisq)` < 0.001, "<0.001", sprintf("%.3f", `Pr(>Chisq)`)),
                   Significant = dplyr::case_when(`Pr(>Chisq)` < 0.001 ~ "***",
                                                  `Pr(>Chisq)` < 0.01  ~ "**",
                                                  `Pr(>Chisq)` < 0.05  ~ "*",
                                                  TRUE                 ~ "ns."))
anova_m4n_ov

fit_m4n_ov <- tibble(
  Tissue         = "Gonads",
  Model          = "m4_ovary_nolbm",
  Formula        = paste(deparse(formula(m4_ovary_nolbm), width.cutoff = 500), collapse = ""),
  N_obs          = nobs(m4_ovary_nolbm),
  N_OG           = dplyr::n_distinct(dat_ovary$OG),
  AIC_ML         = round(AIC(refitML(m4_ovary_nolbm)), 2),
  ICC_adjusted   = round(icc(m4_ovary_nolbm)$ICC_adjusted, 3),
  R2_marginal    = round(r2(m4_ovary_nolbm)$R2_marginal, 3),
  R2_conditional = round(r2(m4_ovary_nolbm)$R2_conditional, 3)
)
fit_m4n_ov

writexl::write_xlsx(list(model_fit = fit_m4n_ov, anova_typeII = anova_m4n_ov,
                         estimated_means = em_table_m4n_ov, contrasts = contrast_table_m4n_ov),
                    file.path(OV_DIR, "m4_nolbm_anova_emmeans_contrasts.xlsx"))


# plots
# estimated means; a line is drawn only where all three classes exist
# (an unbroken gonad X line would imply a male-biased X value that does not exist)
fig_m4n_ov_means <- ggplot(em_df_m4n_ov, aes(sex_bias, emmean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(data = em_df_m4n_ov %>% dplyr::group_by(ChrType) %>% dplyr::filter(dplyr::n() == 3),
            position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.12,
                position = position_dodge(width = 0.3)) +
  scale_colour_manual(values = chr_cols) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 8)) +
  labs(x = NULL, y = "Estimated log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Gonads (m4_ovary_nolbm)",
       caption = "No male-biased X-linked genes in gonads") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_m4n_ov_means
ggsave(file.path(OV_DIR, "m4_nolbm_estimated_means.png"), fig_m4n_ov_means, width = 6, height = 4.5, dpi = 300)


# observed + model estimates side by side
obs_ovary <- dat_ovary %>%
  dplyr::group_by(sex_bias, ChrType) %>%
  dplyr::summarise(n = dplyr::n(), mean = mean(lfc), se = sd(lfc) / sqrt(n),
                   lower = mean - 1.96 * se, upper = mean + 1.96 * se,
                   .groups = "drop")
obs_ovary

ylim_ovary_n <- range(c(obs_ovary$lower, obs_ovary$upper,
                        em_df_m4n_ov$asymp.LCL, em_df_m4n_ov$asymp.UCL))

fig_obs_ovary_n <- ggplot(obs_ovary, aes(sex_bias, mean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(data = obs_ovary %>% dplyr::group_by(ChrType) %>% dplyr::filter(dplyr::n() == 3),
            position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5, shape = 18) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.12,
                position = position_dodge(width = 0.3)) +
  geom_text(aes(y = upper, label = paste0("n=", n)), vjust = -0.6, size = 3,
            position = position_dodge(width = 0.3), show.legend = FALSE) +
  scale_colour_manual(values = chr_cols) +
  coord_cartesian(ylim = ylim_ovary_n) +
  labs(x = NULL, y = "Mean log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Gonads: observed means (95% CI)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_obs_ovary_n

fig_m4n_ov_raw_est <- (fig_obs_ovary_n + (fig_m4n_ov_means + coord_cartesian(ylim = ylim_ovary_n))) +
  patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom")

fig_m4n_ov_raw_est
ggsave(file.path(OV_DIR, "m4_nolbm_observed_and_estimated.png"), fig_m4n_ov_raw_est,
       width = 11, height = 7, dpi = 300)

ggsave(file.path(OV_DIR, "m4_nolbm_observed_and_estimated.pdf"), fig_m4n_ov_raw_est,
       width = 11, height = 7)


# contrasts vs unbiased, per population and chromosome (forest)
# contrast labels look like "(male-biased) - unbiased", so allow the bracket
forest_m4n_ov <- as.data.frame(summary(con_m4n_ov_pop_chr, infer = TRUE)) %>%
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

fig_m4n_ov_forest <- ggplot(forest_m4n_ov, aes(estimate, population, colour = sex_bias)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), position = position_dodge(width = 0.6)) +
  geom_text(aes(x = asymp.UCL, label = stars), position = position_dodge(width = 0.6),
            hjust = -0.3, size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = sb_cols[c("male-biased", "female-biased")],
                      labels = c("male-biased"   = "(male-biased) - unbiased",
                                 "female-biased" = "(female-biased) - unbiased")) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ ChrType, scales = "free_x") +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Gonads (m4_ovary_nolbm)") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
fig_m4n_ov_forest

ggsave(file.path(OV_DIR, "m4_nolbm_contrasts_population_sexbias_chr.png"), fig_m4n_ov_forest,
       width = 10, height = 4.5, dpi = 300)

ggsave(file.path(OV_DIR, "m4_nolbm_contrasts_population_sexbias_chr.pdf"), fig_m4n_ov_forest,
       width = 10, height = 4.5)


# 8. Testing random-effects structure in legs ----------------------------------

## a. Design reminder
dat_legs %>% dplyr::count(sex_bias, ChrType)          # all 6 cells present, X cells small
dat_legs %>% dplyr::count(population)
dat_legs %>% dplyr::summarise(n_OG = dplyr::n_distinct(OG),
                              n_OG_lineage = dplyr::n_distinct(OG_lineage))

## b. Models
m_lm_legs  <- lm(lfc ~ sex_bias * ChrType * population + lbm, data = dat_legs)
m_re1_legs <- lmer(lfc ~ sex_bias * ChrType * population + lbm + (1 | OG), data = dat_legs)

summary(m_re1_legs)
icc(m_re1_legs)
check_model(m_re1_legs)

# is (1 | OG) needed?
anova(m_re1_legs, m_lm_legs)

re_legs <- as.data.frame(anova(m_re1_legs, m_lm_legs)) %>%
  tibble::rownames_to_column("model") %>%
  dplyr::mutate(tissue = "legs", test = "OG random intercept")
re_legs
#write_csv(re_legs, file.path(LG_DIR, "random_effects_LRT.csv"))


# 9. Legs: models --------------------------------------------------------------

# NOTE: unlike gonads, all six sex_bias x ChrType cells exist in legs, so no rank deficiency. The X cells are small, so expect wide CIs for X-linked contrasts.

## a. DISCONTINUED: Models with lbm ----
m1_legs <- lmer(lfc ~ sex_bias * ChrType * population + lbm + (1 | OG), data = dat_legs)

m2_legs <- lmer(lfc ~ sex_bias + ChrType + population +
                  sex_bias:ChrType + sex_bias:population + ChrType:population +
                  lbm + (1 | OG), data = dat_legs)

m3_legs <- lmer(lfc ~ sex_bias * ChrType + population + lbm + (1 | OG), data = dat_legs)

m4_legs <- lmer(lfc ~ sex_bias + ChrType + population +
                  sex_bias:ChrType + sex_bias:population + lbm + (1 | OG), data = dat_legs)

m5_legs <- lmer(lfc ~ sex_bias + ChrType + population +
                  sex_bias:population + lbm + (1 | OG), data = dat_legs)

m6_legs <- lmer(lfc ~ sex_bias + ChrType + population + lbm + (1 | OG), data = dat_legs)

m7_legs <- lmer(lfc ~ ChrType + population + lbm + (1 | OG), data = dat_legs)

m8_legs <- lmer(lfc ~ sex_bias + ChrType + population +
                  ChrType:population + lbm + (1 | OG), data = dat_legs)

m9_legs <- lmer(lfc ~ sex_bias + ChrType + population +
                  sex_bias:ChrType + ChrType:population + lbm + (1 | OG), data = dat_legs)


# LRT
car::Anova(m1_legs, type = 2)
car::Anova(m2_legs, type = 2)
car::Anova(m3_legs, type = 2)
car::Anova(m4_legs, type = 2)
car::Anova(m5_legs, type = 2)
car::Anova(m6_legs, type = 2)
car::Anova(m7_legs, type = 2)
car::Anova(m8_legs, type = 2)
car::Anova(m9_legs, type = 2)

## b. Models without lbm ----

# baseMean averages Cli AND parthenogen expression
# within an OG the Cli reference is fixed, so lbm and log2FC are mechanically coupled
m1_legs_nolbm <- lmer(lfc ~ sex_bias * ChrType * population + (1 | OG), data = dat_legs)

m2_legs_nolbm <- lmer(lfc ~ sex_bias + ChrType + population +
                        sex_bias:ChrType + sex_bias:population + ChrType:population +
                        (1 | OG), data = dat_legs)

m3_legs_nolbm <- lmer(lfc ~ sex_bias * ChrType + population + (1 | OG), data = dat_legs)

m4_legs_nolbm <- lmer(lfc ~ sex_bias + ChrType + population +
                        sex_bias:ChrType + sex_bias:population + (1 | OG), data = dat_legs)

m5_legs_nolbm <- lmer(lfc ~ sex_bias + ChrType + population +
                        sex_bias:population + (1 | OG), data = dat_legs)

m6_legs_nolbm <- lmer(lfc ~ sex_bias + ChrType + population + (1 | OG), data = dat_legs)

m7_legs_nolbm <- lmer(lfc ~ ChrType + population + (1 | OG), data = dat_legs)

m8_legs_nolbm <- lmer(lfc ~ sex_bias + ChrType + population +
                        ChrType:population + (1 | OG), data = dat_legs)

m9_legs_nolbm <- lmer(lfc ~ sex_bias + ChrType + population +
                        sex_bias:ChrType + ChrType:population + (1 | OG), data = dat_legs)

# LRT no lbm
car::Anova(m1_legs_nolbm, type = 2)
car::Anova(m2_legs_nolbm, type = 2)
car::Anova(m3_legs_nolbm, type = 2)
car::Anova(m4_legs_nolbm, type = 2)
car::Anova(m5_legs_nolbm, type = 2)
car::Anova(m6_legs_nolbm, type = 2)
car::Anova(m7_legs_nolbm, type = 2)
car::Anova(m8_legs_nolbm, type = 2)
car::Anova(m9_legs_nolbm, type = 2)


# LRT with and without lbm
anova(m1_legs, m1_legs_nolbm)
anova(m2_legs, m2_legs_nolbm)
anova(m3_legs, m3_legs_nolbm)
anova(m4_legs, m4_legs_nolbm)
anova(m5_legs, m5_legs_nolbm)
anova(m6_legs, m6_legs_nolbm)
anova(m7_legs, m7_legs_nolbm)
anova(m8_legs, m8_legs_nolbm)
anova(m9_legs, m9_legs_nolbm)


# Save LRT results to excel
model_list_legs <- list(
  "m1" = m1_legs, "m2" = m2_legs, "m3" = m3_legs, "m4" = m4_legs, "m5" = m5_legs,
  "m6" = m6_legs, "m7" = m7_legs, "m8" = m8_legs, "m9" = m9_legs,
  "m1_nolbm" = m1_legs_nolbm, "m2_nolbm" = m2_legs_nolbm, "m3_nolbm" = m3_legs_nolbm,
  "m4_nolbm" = m4_legs_nolbm, "m5_nolbm" = m5_legs_nolbm, "m6_nolbm" = m6_legs_nolbm,
  "m7_nolbm" = m7_legs_nolbm, "m8_nolbm" = m8_legs_nolbm, "m9_nolbm" = m9_legs_nolbm
)

terms_wanted <- c("sex_bias", "ChrType", "sex_bias:ChrType", "sex_bias:population",
                  "ChrType:population", "sex_bias:ChrType:population", "population", "lbm")

model_table_legs <- NULL

for (code in names(model_list_legs)) {
  m  <- model_list_legs[[code]]
  mm <- refitML(m)
  a  <- as.data.frame(car::Anova(m, type = 2)) %>% rownames_to_column("term")
  
  row <- tibble(
    `Model code` = code,
    Type         = "LMM (Gaussian)",
    Response     = "log2FC (parthenogen B vs Cli)",
    Formula      = paste(deparse(formula(m), width.cutoff = 500), collapse = ""),
    Dataset      = paste0("legs, ogset2, concordant ChrType, expression >= ", EXPR_MIN),
    AIC          = round(AIC(mm), 2),
    BIC          = round(BIC(mm), 2)
  )
  
  # one column per fixed effect, "-" when the term is not in the model
  for (tm in terms_wanted) {
    r <- a %>% dplyr::filter(term == tm)
    row[[tm]] <- if (nrow(r) == 0) "-" else
      paste0("X2(", r$Df, ")=", sprintf("%.2f", r$Chisq), ", ",
             ifelse(r$`Pr(>Chisq)` < 0.001, "P<0.001", paste0("P=", sprintf("%.3f", r$`Pr(>Chisq)`))))
  }
  
  model_table_legs <- bind_rows(model_table_legs, row)
}

model_table_legs <- model_table_legs %>%
  dplyr::rename(log2basemean = lbm) %>%
  dplyr::arrange(AIC) %>%
  dplyr::mutate(delta_AIC = round(AIC - min(AIC), 2), .after = BIC)

model_table_legs
write_csv(model_table_legs, file.path(LG_DIR, "model_table_legs.csv"))



# m4_legs (discontinued) --------------------------------------------------------------------

summary(m4_legs)
car::Anova(m4_legs, type = 2)
icc(m4_legs)
r2(m4_legs)

pdf(file.path(LG_DIR, "m4_diagnostics.pdf"), width = 10, height = 12)
print(check_model(m4_legs))
dev.off()

check_collinearity(m4_legs)     # VIFs inflated by the interaction terms

res_m4_lg <- simulateResiduals(m4_legs, n = 250)
pdf(file.path(LG_DIR, "m4_dharma.pdf"), width = 8, height = 6)
plot(res_m4_lg)
plotResiduals(res_m4_lg, form = dat_legs$sex_bias)
plotResiduals(res_m4_lg, form = dat_legs$ChrType)
plotResiduals(res_m4_lg, form = dat_legs$population)
dev.off()

# emmeans contrasts, averaged over populations
# sex bias within each chromosome type (the masculinisation / feminisation test)
em_m4_lg  <- emmeans(m4_legs, ~ sex_bias | ChrType)
em_m4_lg
con_m4_lg <- contrast(em_m4_lg, "trt.vs.ctrl")
summary(con_m4_lg, infer = TRUE)

# X vs autosomes within each sex-bias class
con_m4_lg_chr <- pairs(emmeans(m4_legs, ~ ChrType | sex_bias))
summary(con_m4_lg_chr, infer = TRUE)

# interaction contrast: (biased - unbiased) on autosomes vs X
con_m4_lg_int <- contrast(emmeans(m4_legs, ~ sex_bias * ChrType),
                          interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4_lg_int, infer = TRUE)

# sex bias averaged over chromosomes
con_m4_lg_sb <- contrast(emmeans(m4_legs, ~ sex_bias), "trt.vs.ctrl")
summary(con_m4_lg_sb, infer = TRUE)

# contrasts within each population
con_m4_lg_pop <- contrast(emmeans(m4_legs, ~ sex_bias | population), "trt.vs.ctrl")
summary(con_m4_lg_pop, infer = TRUE)

# same, split by chromosome type as well
con_m4_lg_pop_chr <- contrast(emmeans(m4_legs, ~ sex_bias | ChrType * population), "trt.vs.ctrl")
summary(con_m4_lg_pop_chr, infer = TRUE)

# does the sex-bias effect differ between populations? (the sex_bias:population term)
con_m4_lg_sbpop <- contrast(emmeans(m4_legs, ~ sex_bias * population),
                            interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4_lg_sbpop, infer = TRUE)

# compiled tables for Excel
contrast_table_m4_lg <- bind_rows(
  compile_contrasts(con_m4_lg,         "m4_legs", "~ sex_bias | ChrType",                  NA),
  compile_contrasts(con_m4_lg_int,     "m4_legs", "~ sex_bias * ChrType (interaction)",    "averaged over populations"),
  compile_contrasts(con_m4_lg_pop,     "m4_legs", "~ sex_bias | population",               NA),
  compile_contrasts(con_m4_lg_chr,     "m4_legs", "~ ChrType | sex_bias",                  NA),
  compile_contrasts(con_m4_lg_sb,      "m4_legs", "~ sex_bias",                            "A + X"),
  compile_contrasts(con_m4_lg_pop_chr, "m4_legs", "~ sex_bias | ChrType * population",     NA),
  compile_contrasts(con_m4_lg_sbpop,   "m4_legs", "~ sex_bias * population (interaction)", NA)
) %>%
  dplyr::transmute(Tissue = "Legs", Model, Comparison, `Pairwise contrast`, Group,
                   `Estimate (log2 diff)` = Estimate_log2, SE, `Z ratio`,
                   `P (adjusted)` = P_formatted, Significant, Adjustment)
contrast_table_m4_lg

em_df_m4_lg <- as.data.frame(summary(em_m4_lg, infer = TRUE)) %>%
  tibble::as_tibble() %>%
  dplyr::filter(!is.na(emmean))

em_table_m4_lg <- em_df_m4_lg %>%
  dplyr::transmute(Tissue = "Legs", Model = "m4_legs", sex_bias, ChrType,
                   `Estimated log2FC` = round(emmean, 3), SE = round(SE, 3),
                   `95% CI` = paste0("[", round(asymp.LCL, 3), ", ", round(asymp.UCL, 3), "]"))
em_table_m4_lg

anova_m4_lg <- as.data.frame(car::Anova(m4_legs, type = 2)) %>%
  rownames_to_column("Term") %>%
  dplyr::transmute(Tissue = "Legs", Model = "m4_legs", Term,
                   Chisq = round(Chisq, 2), Df,
                   P = ifelse(`Pr(>Chisq)` < 0.001, "<0.001", sprintf("%.3f", `Pr(>Chisq)`)),
                   Significant = dplyr::case_when(`Pr(>Chisq)` < 0.001 ~ "***",
                                                  `Pr(>Chisq)` < 0.01  ~ "**",
                                                  `Pr(>Chisq)` < 0.05  ~ "*",
                                                  TRUE                 ~ "ns."))
anova_m4_lg

fit_m4_lg <- tibble(
  Tissue         = "Legs",
  Model          = "m4_legs",
  Formula        = paste(deparse(formula(m4_legs), width.cutoff = 500), collapse = ""),
  N_obs          = nobs(m4_legs),
  N_OG           = dplyr::n_distinct(dat_legs$OG),
  AIC_ML         = round(AIC(refitML(m4_legs)), 2),
  ICC_adjusted   = round(icc(m4_legs)$ICC_adjusted, 3),
  R2_marginal    = round(r2(m4_legs)$R2_marginal, 3),
  R2_conditional = round(r2(m4_legs)$R2_conditional, 3)
)
fit_m4_lg

writexl::write_xlsx(list(model_fit = fit_m4_lg, anova_typeII = anova_m4_lg,
                         estimated_means = em_table_m4_lg, contrasts = contrast_table_m4_lg),
                    file.path(LG_DIR, "m4_anova_emmeans_contrasts.xlsx"))

# plots
# estimated means; both lines drawn because all six cells exist in legs
fig_m4_lg_means <- ggplot(em_df_m4_lg, aes(sex_bias, emmean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(data = em_df_m4_lg %>% dplyr::group_by(ChrType) %>% dplyr::filter(dplyr::n() == 3),
            position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.12,
                position = position_dodge(width = 0.3)) +
  scale_colour_manual(values = chr_cols) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 8)) +
  labs(x = NULL, y = "Estimated log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Legs (m4_legs)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_m4_lg_means
ggsave(file.path(LG_DIR, "m4_estimated_means.png"), fig_m4_lg_means,
       width = 6, height = 4.5, dpi = 300)

# observed + model estimates side by side
obs_legs <- dat_legs %>%
  dplyr::group_by(sex_bias, ChrType) %>%
  dplyr::summarise(n = dplyr::n(), mean = mean(lfc), se = sd(lfc) / sqrt(n),
                   lower = mean - 1.96 * se, upper = mean + 1.96 * se,
                   .groups = "drop")
obs_legs

# shared y-axis so the panels are directly comparable
ylim_legs <- range(c(obs_legs$lower, obs_legs$upper,
                     em_df_m4_lg$asymp.LCL, em_df_m4_lg$asymp.UCL))

# observed means; both lines drawn because all six cells exist in legs
fig_obs_legs <- ggplot(obs_legs, aes(sex_bias, mean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(data = obs_legs %>% dplyr::group_by(ChrType) %>% dplyr::filter(dplyr::n() == 3),
            position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5, shape = 18) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.12,
                position = position_dodge(width = 0.3)) +
  geom_text(aes(y = upper, label = paste0("n=", n)), vjust = -0.6, size = 3,
            position = position_dodge(width = 0.3), show.legend = FALSE) +
  scale_colour_manual(values = chr_cols) +
  coord_cartesian(ylim = ylim_legs) +
  labs(x = NULL, y = "Mean log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Legs: observed means (95% CI)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_obs_legs

# observed + model estimates side by side, same y-axis
fig_m4_lg_raw_est <- (fig_obs_legs + (fig_m4_lg_means + coord_cartesian(ylim = ylim_legs))) +
  patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom")

fig_m4_lg_raw_est
ggsave(file.path(LG_DIR, "m4_observed_and_estimated.png"), fig_m4_lg_raw_est,
       width = 11, height = 4.5, dpi = 300)


# contrasts vs unbiased, per population and chromosome (forest)
# contrast labels look like "(male-biased) - unbiased", so allow the bracket
forest_m4_lg <- as.data.frame(summary(con_m4_lg_pop_chr, infer = TRUE)) %>%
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

fig_m4_lg_forest <- ggplot(forest_m4_lg, aes(estimate, population, colour = sex_bias)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), position = position_dodge(width = 0.6)) +
  geom_text(aes(x = asymp.UCL, label = stars), position = position_dodge(width = 0.6),
            hjust = -0.3, size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = sb_cols[c("male-biased", "female-biased")],
                      labels = c("male-biased"   = "(male-biased) - unbiased",
                                 "female-biased" = "(female-biased) - unbiased")) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ ChrType, scales = "free_x") +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Legs (m4_legs)") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
fig_m4_lg_forest
ggsave(file.path(LG_DIR, "m4_contrasts_population_sexbias_chr.png"), fig_m4_lg_forest,
       width = 10, height = 4.5, dpi = 300)


# m4_legs_nolbm ---------------------------------------------------------------

summary(m4_legs_nolbm)
car::Anova(m4_legs_nolbm, type = 2)
icc(m4_legs_nolbm)
r2(m4_legs_nolbm)

pdf(file.path(LG_DIR, "m4_nolbm_diagnostics.pdf"), width = 10, height = 12)
print(check_model(m4_legs_nolbm))
dev.off()

check_collinearity(m4_legs_nolbm)     # VIFs inflated by the interaction terms

res_m4n_lg <- simulateResiduals(m4_legs_nolbm, n = 250)
pdf(file.path(LG_DIR, "m4_nolbm_dharma.pdf"), width = 8, height = 6)
plot(res_m4n_lg)
plotResiduals(res_m4n_lg, form = dat_legs$sex_bias)
plotResiduals(res_m4n_lg, form = dat_legs$ChrType)
plotResiduals(res_m4n_lg, form = dat_legs$population)
dev.off()

# emmeans contrasts, averaged over populations
# sex bias within each chromosome type (the masculinisation / feminisation test)
em_m4n_lg  <- emmeans(m4_legs_nolbm, ~ sex_bias | ChrType)
em_m4n_lg
con_m4n_lg <- contrast(em_m4n_lg, "trt.vs.ctrl")
summary(con_m4n_lg, infer = TRUE)

# X vs autosomes within each sex-bias class
con_m4n_lg_chr <- pairs(emmeans(m4_legs_nolbm, ~ ChrType | sex_bias))
summary(con_m4n_lg_chr, infer = TRUE)

# interaction contrast: (biased - unbiased) on autosomes vs X
con_m4n_lg_int <- contrast(emmeans(m4_legs_nolbm, ~ sex_bias * ChrType),
                           interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4n_lg_int, infer = TRUE)

# sex bias averaged over chromosomes
con_m4n_lg_sb <- contrast(emmeans(m4_legs_nolbm, ~ sex_bias), "trt.vs.ctrl")
summary(con_m4n_lg_sb, infer = TRUE)

# contrasts within each population
con_m4n_lg_pop <- contrast(emmeans(m4_legs_nolbm, ~ sex_bias | population), "trt.vs.ctrl")
summary(con_m4n_lg_pop, infer = TRUE)

# same, split by chromosome type as well
con_m4n_lg_pop_chr <- contrast(emmeans(m4_legs_nolbm, ~ sex_bias | ChrType * population), "trt.vs.ctrl")
summary(con_m4n_lg_pop_chr, infer = TRUE)

# does the sex-bias effect differ between populations? (the sex_bias:population term)
con_m4n_lg_sbpop <- contrast(emmeans(m4_legs_nolbm, ~ sex_bias * population),
                             interaction = c("trt.vs.ctrl", "pairwise"))
summary(con_m4n_lg_sbpop, infer = TRUE)

# compiled tables for Excel
contrast_table_m4n_lg <- bind_rows(
  compile_contrasts(con_m4n_lg,         "m4_legs_nolbm", "~ sex_bias | ChrType",                  NA),
  compile_contrasts(con_m4n_lg_int,     "m4_legs_nolbm", "~ sex_bias * ChrType (interaction)",    "averaged over populations"),
  compile_contrasts(con_m4n_lg_pop,     "m4_legs_nolbm", "~ sex_bias | population",               NA),
  compile_contrasts(con_m4n_lg_chr,     "m4_legs_nolbm", "~ ChrType | sex_bias",                  NA),
  compile_contrasts(con_m4n_lg_sb,      "m4_legs_nolbm", "~ sex_bias",                            "A + X"),
  compile_contrasts(con_m4n_lg_pop_chr, "m4_legs_nolbm", "~ sex_bias | ChrType * population",     NA),
  compile_contrasts(con_m4n_lg_sbpop,   "m4_legs_nolbm", "~ sex_bias * population (interaction)", NA)
) %>%
  dplyr::transmute(Tissue = "Legs", Model, Comparison, `Pairwise contrast`, Group,
                   `Estimate (log2 diff)` = Estimate_log2, SE, `Z ratio`,
                   `P (adjusted)` = P_formatted, Significant, Adjustment)
contrast_table_m4n_lg

em_df_m4n_lg <- as.data.frame(summary(em_m4n_lg, infer = TRUE)) %>%
  tibble::as_tibble() %>%
  dplyr::filter(!is.na(emmean))

em_table_m4n_lg <- em_df_m4n_lg %>%
  dplyr::transmute(Tissue = "Legs", Model = "m4_legs_nolbm", sex_bias, ChrType,
                   `Estimated log2FC` = round(emmean, 3), SE = round(SE, 3),
                   `95% CI` = paste0("[", round(asymp.LCL, 3), ", ", round(asymp.UCL, 3), "]"))
em_table_m4n_lg

anova_m4n_lg <- as.data.frame(car::Anova(m4_legs_nolbm, type = 2)) %>%
  rownames_to_column("Term") %>%
  dplyr::transmute(Tissue = "Legs", Model = "m4_legs_nolbm", Term,
                   Chisq = round(Chisq, 2), Df,
                   P = ifelse(`Pr(>Chisq)` < 0.001, "<0.001", sprintf("%.3f", `Pr(>Chisq)`)),
                   Significant = dplyr::case_when(`Pr(>Chisq)` < 0.001 ~ "***",
                                                  `Pr(>Chisq)` < 0.01  ~ "**",
                                                  `Pr(>Chisq)` < 0.05  ~ "*",
                                                  TRUE                 ~ "ns."))
anova_m4n_lg

fit_m4n_lg <- tibble(
  Tissue         = "Legs",
  Model          = "m4_legs_nolbm",
  Formula        = paste(deparse(formula(m4_legs_nolbm), width.cutoff = 500), collapse = ""),
  N_obs          = nobs(m4_legs_nolbm),
  N_OG           = dplyr::n_distinct(dat_legs$OG),
  AIC_ML         = round(AIC(refitML(m4_legs_nolbm)), 2),
  ICC_adjusted   = round(icc(m4_legs_nolbm)$ICC_adjusted, 3),
  R2_marginal    = round(r2(m4_legs_nolbm)$R2_marginal, 3),
  R2_conditional = round(r2(m4_legs_nolbm)$R2_conditional, 3)
)
fit_m4n_lg


writexl::write_xlsx(list(model_fit = fit_m4n_lg, anova_typeII = anova_m4n_lg,
                         estimated_means = em_table_m4n_lg, contrasts = contrast_table_m4n_lg),
                    file.path(LG_DIR, "m4_nolbm_anova_emmeans_contrasts.xlsx"))

# plots
# estimated means; both lines drawn because all six cells exist in legs
fig_m4n_lg_means <- ggplot(em_df_m4n_lg, aes(sex_bias, emmean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(data = em_df_m4n_lg %>% dplyr::group_by(ChrType) %>% dplyr::filter(dplyr::n() == 3),
            position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.12,
                position = position_dodge(width = 0.3)) +
  scale_colour_manual(values = chr_cols) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 8)) +
  labs(x = NULL, y = "Estimated log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Legs (m4_legs_nolbm)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_m4n_lg_means
ggsave(file.path(LG_DIR, "m4_nolbm_estimated_means.png"), fig_m4n_lg_means,
       width = 6, height = 4.5, dpi = 300)

# observed + model estimates side by side
obs_legs <- dat_legs %>%
  dplyr::group_by(sex_bias, ChrType) %>%
  dplyr::summarise(n = dplyr::n(), mean = mean(lfc), se = sd(lfc) / sqrt(n),
                   lower = mean - 1.96 * se, upper = mean + 1.96 * se,
                   .groups = "drop")
obs_legs

ylim_legs_n <- range(c(obs_legs$lower, obs_legs$upper,
                       em_df_m4n_lg$asymp.LCL, em_df_m4n_lg$asymp.UCL))

fig_obs_legs_n <- ggplot(obs_legs, aes(sex_bias, mean, colour = ChrType, group = ChrType)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_line(data = obs_legs %>% dplyr::group_by(ChrType) %>% dplyr::filter(dplyr::n() == 3),
            position = position_dodge(width = 0.3)) +
  geom_point(position = position_dodge(width = 0.3), size = 2.5, shape = 18) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.12,
                position = position_dodge(width = 0.3)) +
  geom_text(aes(y = upper, label = paste0("n=", n)), vjust = -0.6, size = 3,
            position = position_dodge(width = 0.3), show.legend = FALSE) +
  scale_colour_manual(values = chr_cols) +
  coord_cartesian(ylim = ylim_legs_n) +
  labs(x = NULL, y = "Mean log2FC (parthenogen B vs Cli)", colour = NULL,
       title = "Legs: observed means (95% CI)") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_obs_legs_n

fig_m4n_lg_raw_est <- (fig_obs_legs_n + (fig_m4n_lg_means + coord_cartesian(ylim = ylim_legs_n))) +
  patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom")

fig_m4n_lg_raw_est
ggsave(file.path(LG_DIR, "m4_nolbm_observed_and_estimated.pdf"), fig_m4n_lg_raw_est,
       width = 11, height = 6)
ggsave(file.path(LG_DIR, "m4_nolbm_observed_and_estimated.png"), fig_m4n_lg_raw_est,
       width = 11, height = 6, dpi = 300)


# contrasts vs unbiased, per population and chromosome (forest)
# contrast labels look like "(male-biased) - unbiased", so allow the bracket
forest_m4n_lg <- as.data.frame(summary(con_m4n_lg_pop_chr, infer = TRUE)) %>%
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

fig_m4n_lg_forest <- ggplot(forest_m4n_lg, aes(estimate, population, colour = sex_bias)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL), position = position_dodge(width = 0.6)) +
  geom_text(aes(x = asymp.UCL, label = stars), position = position_dodge(width = 0.6),
            hjust = -0.3, size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = sb_cols[c("male-biased", "female-biased")],
                      labels = c("male-biased"   = "(male-biased) - unbiased",
                                 "female-biased" = "(female-biased) - unbiased")) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ ChrType, scales = "free_x") +
  labs(x = "Difference in log2FC vs unbiased genes", y = NULL, colour = NULL,
       title = "Legs (m4_legs_nolbm)") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")

fig_m4n_lg_forest
ggsave(file.path(LG_DIR, "m4_nolbm_contrasts_population_sexbias_chr.pdf"), fig_m4n_lg_forest,
       width = 10, height = 4.5)

ggsave(file.path(LG_DIR, "m4_nolbm_contrasts_population_sexbias_chr.png"), fig_m4n_lg_forest,
       width = 10, height = 4.5, dpi = 300)



## TO DO
tab_model(m4_ovary_nolbm, m4_legs_nolbm,
          dv.labels  = c("Gonads", "Legs"),
          show.ci    = 0.95,
          show.obs   = TRUE,
          show.ngroups = TRUE,
          file       = file.path(OUT_DIR, "m4_nolbm_models.html"))










