# A vs B expression (HEB) across sex-bias classes ----------------------------
# Question: is A vs B subgenome expression similar for unbiased, male-biased
# and female-biased genes?
# Genes  = same set as Model_Bhap_sexbiasedgenes.R (ogset2, concordant ChrType, expression >= 1)
# Sex bias = C. hookeri male vs female (legs, gonads)
# HEB    = A vs B DESeq2 per population x tissue (MAIN__partheno_DESeq2_eagleVCF_filtOG.R)
#          log2FC > 0 = A higher, < 0 = B higher


# 1. Setup ---------------------------------------------------------------------

library(tidyverse)
library(lme4)
library(lmerTest)
library(car)
library(emmeans)
library(glmmTMB)

# A vs B expression
HEB_DIR  <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts"
BASE_DIR <- "/nesi/nobackup/ga02470/sex_chromosome/partheno_sbg_expression/A_vs_B"
# B hap vs Cli
RES_RDS  <- "/nesi/nobackup/ga02470/sex_chromosome/partheno_sbg_expression/B_vs_Cli/ogset2_common_B_cli/results/res_ogset2_sb_chr.rds"
# contains bed file that links Cli genes to scaffold
CLI_BED  <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/cli/cli_superscf_AGcombined.cds.bed"

OUT_DIR <- BASE_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

EXPR_MIN <- 1                                  # same expression filter as the sex-bias model
sex_bias_order <- c("unbiased", "male-biased", "female-biased")
pop_order      <- c("AXG", "AXP_WB", "AXI_WB", "AXI_PG")
sb_cols        <- c("unbiased" = "grey60", "male-biased" = "steelblue", "female-biased" = "firebrick")
heb_cols       <- c("A-biased" = "#0072B2", "Unbiased" = "grey85", "B-biased" = "#D55E00")


# 2. Genes from the sex-bias model ---------------------------------------------
# Same filters as Model_Bhap_sexbiasedgenes.R sections 2-4

## Cli gene ID to chromosome ----
chr_cli <- read_delim(CLI_BED, delim = "\t",
                      col_names = c("chrom", "start", "end", "gene_id", "score", "strand"),
                      col_types = cols()) %>%
  dplyr::mutate(gene_id     = str_remove(gene_id, "\\.t\\d+$"),
                ChrType_cli = if_else(chrom == "scaffold_2", "X", "Autosomes")) %>%
  dplyr::distinct(gene_id, .keep_all = TRUE) %>%
  dplyr::select(gene_id, ChrType_cli)

chr_cli$ChrType_cli %>% unique()


## Partheno vs C. hookeri ----
sb_all <- readRDS(RES_RDS) %>%
  dplyr::left_join(chr_cli, by = c("cli" = "gene_id")) %>%
  dplyr::transmute(
    OG          = Orthogroup,
    tissue      = tissue,
    population  = dplyr::recode(lineage, axg_B = "AXG", axp_B = "AXP_WB",
                                axi_WB_B1 = "AXI_WB", axi_PG_B1 = "AXI_PG"),
    sex_bias    = sex_bias,
    ChrType_B   = ChrType,
    ChrType_cli = ChrType_cli,
    lfc         = log2FoldChange,
    baseMean    = baseMean,
    mean_cli    = mean_norm_sexual,
    mean_B      = mean_norm_obligate_partheno
  )

sb_all %>% head
sb_all %>% dplyr::filter(tissue == "legs") %>% dplyr::distinct(OG) %>% nrow() #6547
sb_all %>% dplyr::filter(tissue == "ovaries") %>% dplyr::distinct(OG) %>% nrow() #6457


## Keep OGs where Cli and all B haps agree on X vs autosome ----
og_keep <- sb_all %>%
  dplyr::group_by(OG) %>%
  dplyr::summarise(ChrType_cli  = dplyr::first(ChrType_cli),
                   n_B_ChrTypes = dplyr::n_distinct(ChrType_B),
                   ChrType_B    = dplyr::first(ChrType_B),
                   .groups      = "drop") %>%
  dplyr::filter(!is.na(ChrType_cli), n_B_ChrTypes == 1, ChrType_cli == ChrType_B) %>%
  dplyr::pull(OG)

og_keep %>% length() #6881


## Apply model filters ----
sb_genes <- sb_all %>%
  dplyr::filter(OG %in% og_keep, !is.na(lfc), !is.na(sex_bias), baseMean > 0,
                mean_B >= EXPR_MIN, mean_cli >= EXPR_MIN) %>%
  dplyr::transmute(OG,
                   tissue = dplyr::recode(tissue, legs = "Legs", ovaries = "Ovary"),  # match HEB labels
                   population, sex_bias, ChrType = ChrType_cli)

sb_genes %>% dplyr::count(tissue)   # both now matches the model: legs 17376, ovaries 19504
sb_genes %>% dplyr::filter(tissue == "Legs") %>% dplyr::distinct(OG) %>% nrow() #5468
sb_genes %>% dplyr::filter(tissue == "Ovary") %>% dplyr::distinct(OG) %>% nrow() #6147
sb_genes %>% head()


# 3. HEB results (A vs B) ------------------------------------------------------

heb_files <- c(
  AXG_Legs     = "axg_vcf_legs_full.rds",     AXG_Ovary    = "axg_vcf_ovary_full.rds",
  AXP_WB_Legs  = "axp_WB_vcf_legs_full.rds",  AXP_WB_Ovary = "axp_WB_vcf_ovary_full.rds",
  AXI_WB_Legs  = "axi_WB_vcf_legs_full.rds",  AXI_WB_Ovary = "axi_WB_vcf_ovary_full.rds",
  AXI_PG_Legs  = "axi_PG_vcf_legs_full.rds",  AXI_PG_Ovary = "axi_PG_vcf_ovary_full.rds"
)

heb <- purrr::imap_dfr(heb_files, function(f, nm) {
  readRDS(file.path(HEB_DIR, f))$res_df %>%
    dplyr::filter(!is.na(log2FoldChange)) %>% # all genes DESeq2 tested
    dplyr::transmute(
      OG         = Orthogroup,
      heb_lfc    = log2FoldChange,                             # A / B
      HEB        = dplyr::case_when(grepl("^A", dominance) ~ "A-biased",
                                    grepl("^B", dominance) ~ "B-biased",
                                    TRUE                   ~ "Unbiased"),
      population = sub("_(Legs|Ovary)$", "", nm),
      tissue     = sub("^.*_", "", nm)
    )
})

heb %>% dplyr::count(population, tissue, HEB) # matches the HEB results
heb %>% head()


# 4. Join sex bias and HEB -----------------------------------------------------
# One row per OG x population x tissue, present in both analyses

dat_heb <- sb_genes %>%
  dplyr::inner_join(heb, by = c("OG", "population", "tissue")) %>%
  dplyr::mutate(sex_bias   = factor(sex_bias,   levels = sex_bias_order),
                population = factor(population, levels = pop_order),
                HEB        = factor(HEB,        levels = names(heb_cols)),
                OG         = factor(OG))


# genes per class (OGs shared by both gene sets only)
dat_heb %>% dplyr::count(tissue, sex_bias)
dat_heb %>% dplyr::count(tissue, sex_bias, ChrType)
dat_heb %>% dplyr::distinct(tissue, OG) %>% dplyr::count(tissue)


# 5. Test 1: proportion of HEB genes per sex-bias class ------------------------
# Is the mix of A-biased / unbiased / B-biased genes the same in each class?

## Proportions ----
heb_props <- dat_heb %>%
  dplyr::count(tissue, population, sex_bias, HEB) %>%
  dplyr::group_by(tissue, population, sex_bias) %>%
  dplyr::mutate(prop = n / sum(n)) %>%
  dplyr::ungroup()
heb_props

## Fisher's exact test per population x tissue (sex_bias x HEB table) ----
heb_fisher <- dat_heb %>%
  dplyr::group_by(tissue, population) %>%
  dplyr::summarise(
    n = dplyr::n(),
    p = fisher.test(table(droplevels(sex_bias), droplevels(HEB)),
                    simulate.p.value = TRUE, B = 1e5)$p.value,
    .groups = "drop"
  ) %>%
  dplyr::mutate(padj = p.adjust(p, method = "BH"))    # correct across 8 tests
heb_fisher

#write_csv(heb_props,  file.path(OUT_DIR, "HEB_proportions_by_sexbias.csv"))
#write_csv(heb_fisher, file.path(OUT_DIR, "HEB_proportions_by_sexbias_fisher.csv"))


# 6. Test 2: A vs B log2FC per sex-bias class ----------------------------------
# Does the size and direction of A vs B expression differ between classes?
# (1 | OG): the same OG is measured in up to 4 populations

## Models ----
m_heb_legs  <- glmmTMB(heb_lfc ~ sex_bias * population + (1 | OG),
                       data = dplyr::filter(dat_heb, tissue == "Legs"))
m_heb_ovary <- glmmTMB(heb_lfc ~ sex_bias * population + (1 | OG),
                       data = dplyr::filter(dat_heb, tissue == "Ovary"))

## Type II Anova ----
anova_heb <- dplyr::bind_rows(
  as.data.frame(car::Anova(m_heb_legs,  type = 2)) %>% tibble::rownames_to_column("Term") %>% dplyr::mutate(Tissue = "Legs"),
  as.data.frame(car::Anova(m_heb_ovary, type = 2)) %>% tibble::rownames_to_column("Term") %>% dplyr::mutate(Tissue = "Ovary")
) %>%
  dplyr::select(Tissue, Term, Chisq, Df, P = `Pr(>Chisq)`)
anova_heb

## Contrasts vs unbiased genes ----
# averaged over populations
con_legs  <- contrast(emmeans(m_heb_legs,  ~ sex_bias), "trt.vs.ctrl")
con_ovary <- contrast(emmeans(m_heb_ovary, ~ sex_bias), "trt.vs.ctrl")
summary(con_legs,  infer = TRUE)
summary(con_ovary, infer = TRUE)

# within each population
con_legs_pop  <- contrast(emmeans(m_heb_legs,  ~ sex_bias | population), "trt.vs.ctrl")
con_ovary_pop <- contrast(emmeans(m_heb_ovary, ~ sex_bias | population), "trt.vs.ctrl")

contrasts_heb <- dplyr::bind_rows(
  as.data.frame(summary(con_legs,      infer = TRUE)) %>% dplyr::mutate(Tissue = "Legs",  population = "averaged"),
  as.data.frame(summary(con_ovary,     infer = TRUE)) %>% dplyr::mutate(Tissue = "Ovary", population = "averaged"),
  as.data.frame(summary(con_legs_pop,  infer = TRUE)) %>% dplyr::mutate(Tissue = "Legs"),
  as.data.frame(summary(con_ovary_pop, infer = TRUE)) %>% dplyr::mutate(Tissue = "Ovary")
) %>%
  dplyr::select(Tissue, population, contrast, estimate, SE,
                lower = asymp.LCL, upper = asymp.UCL, p.value)
contrasts_heb
# estimate = difference in A/B log2FC vs unbiased genes
# small estimates with CIs close to 0 = A vs B expression is similar across classes

write_csv(anova_heb,     file.path(OUT_DIR, "HEB_lfc_by_sexbias_anova.csv"))
write_csv(contrasts_heb, file.path(OUT_DIR, "HEB_lfc_by_sexbias_contrasts.csv"))


# 7. Plots ---------------------------------------------------------------------

## HEB proportions ----
p_props <- ggplot(heb_props, aes(sex_bias, prop, fill = HEB)) +
  geom_col(width = 0.75) +
  facet_grid(tissue ~ population) +
  scale_fill_manual(values = heb_cols, name = "HEB") +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(x = NULL, y = "Genes") +
  theme_bw(base_size = 12) +
  theme(axis.text   = element_text(colour = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1),
        strip.background = element_blank())
p_props

## A/B log2FC ----
p_lfc <- ggplot(dat_heb, aes(sex_bias, heb_lfc, fill = sex_bias)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  coord_cartesian(ylim = c(-3, 3)) +
  facet_grid(tissue ~ population) +
  scale_fill_manual(values = sb_cols, guide = "none") +
  labs(x = NULL, y = expression(log[2] * "FC (A / B)")) +
  theme_bw(base_size = 12) +
  theme(axis.text   = element_text(colour = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1),
        strip.background = element_blank())
p_lfc

ggsave(file.path(OUT_DIR, "HEB_proportions_by_sexbias.pdf"), p_props, width = 10, height = 6)
ggsave(file.path(OUT_DIR, "HEB_lfc_by_sexbias.pdf"),         p_lfc,   width = 10, height = 6)