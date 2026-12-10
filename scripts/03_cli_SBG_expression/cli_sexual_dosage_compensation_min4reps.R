library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(ggplot2)
library(tibble)
library(purrr)
library(ggstatsplot)
library(rstatix)
library(ggpubr)
setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC")

# Read TPM table ----------------------------------------------------------

tpm <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts_eagleNGI/tpm_cli/cli_sexual_alltissues_gene_counts_cleaned_tpm.txt",
                  delim = "\t") 
tpm <- as.data.frame(tpm)

dim(tpm) # 36,533 Geneid
head(tpm)

# clean the Chr col
tpm <- tpm %>%
  mutate(Chr = map_chr(str_split(Chr, ";"), 1))

head(tpm)


# Annotate X vs autosomes -------------------------------------------------

# Identify the X scf
x_scaffold_cli <- "scaffold_2"

# Filtering to 18 superscf
scaffolds_1_18 <- paste0("scaffold_", 1:18)

# Annotating TPM df with X vs auto in superscf
tpm_annot <- tpm %>%
  mutate(ChrType = ifelse(Chr %in% x_scaffold_cli, "X", "Autosome")) %>% 
  filter(Chr %in% scaffolds_1_18)

dim(tpm_annot) #35,654 Geneid
head(tpm_annot)
tpm_annot$Chr %>% table()


# Define comparisons ----------------------------------------------------------

# Define columns
head_male   <- grep("CLM.*\\.H\\.", colnames(tpm_annot), value = TRUE)
head_female <- grep("CLF.*\\.H\\.", colnames(tpm_annot), value = TRUE)

legs_male   <- grep("CLM.*\\.L\\.", colnames(tpm_annot), value = TRUE)
legs_female <- grep("CLF.*\\.L\\.", colnames(tpm_annot), value = TRUE)

testes_male <- grep("CLM.*\\.T\\.", colnames(tpm_annot), value = TRUE)
ovary_female <- grep("CLF.*\\.O\\.", colnames(tpm_annot), value = TRUE)

# Head 
head_df <- tpm_annot %>%
  select(Geneid, Chr, ChrType,
         all_of(head_female), all_of(head_male))

# Legs
legs_df <- tpm_annot %>% 
  select(Geneid, Chr, ChrType,
         all_of(legs_male), all_of(legs_female))

# Ovary vs testes
ov_test_df <- tpm_annot %>%
  select(Geneid, Chr, ChrType,
         all_of(ovary_female), all_of(testes_male))


# Filter genes with TPM>1 in at least 4 reps per tissue/sex -----------------------

filter_genes <- function(df, female_cols, male_cols){
  df %>% 
    filter(
      rowSums(across(all_of(male_cols)) > 1, na.rm = T) >= 4,
      rowSums(across(all_of(female_cols)) > 1, na.rm = T) >= 4
    )
}

# Head filtered
head_filtered <- filter_genes(head_df, head_female, head_male)
head_filtered %>% dim()
## 35654 genes retained - with min 4 reps filter

# Legs filtered
legs_filtered <- filter_genes(legs_df, legs_female, legs_male)
legs_filtered %>% dim()
## 8874 genes retained - with min 2 reps filter

# Ovary vs testes
ov_test_filtered <- filter_genes(ov_test_df, ovary_female, testes_male)
ov_test_filtered %>% dim()
## 8525 genes retained - with min 2 reps filter



# Average across reps -----------------------------------------------------

# Head
head_avg <- head_filtered %>%
  mutate(
    Female = rowMeans(across(all_of(head_female)), na.rm = TRUE),
    Male   = rowMeans(across(all_of(head_male)), na.rm = TRUE)
  ) %>%
  select(Geneid, Chr, ChrType, Female, Male)

# Legs
legs_avg <- legs_df %>%
  filter_genes(legs_female, legs_male) %>%
  mutate(
    Female = rowMeans(across(all_of(legs_female)), na.rm = TRUE),
    Male   = rowMeans(across(all_of(legs_male)), na.rm = TRUE)
  ) %>%
  select(Geneid, Chr, ChrType, Female, Male)

# Ovary vs testes
ov_test_avg <- ov_test_df %>%
  filter_genes(ovary_female, testes_male) %>%
  mutate(
    Female = rowMeans(across(all_of(ovary_female)), na.rm = TRUE),
    Male   = rowMeans(across(all_of(testes_male)), na.rm = TRUE)
  ) %>%
  select(Geneid, Chr, ChrType, Female, Male)


# Summary counts ----------------------------------------------------------

# Total N genes in each comparison
head_avg %>%
  pivot_longer(cols = c(Female, Male), names_to = "Sex", values_to = "TPM") %>%
  group_by(ChrType, Sex) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(pct = round(n / sum(n) * 100, 1))

legs_avg %>%
  pivot_longer(cols = c(Female, Male), names_to = "Sex", values_to = "TPM") %>%
  group_by(ChrType, Sex) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(pct = round(n / sum(n) * 100, 1))

ov_test_avg %>%
  pivot_longer(cols = c(Female, Male), names_to = "Sex", values_to = "TPM") %>%
  group_by(ChrType, Sex) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(pct = round(n / sum(n) * 100, 1))


# Calc log2TPM ------------------------------------------------------------

# Function to calc log2TPM (add 0.5 to avoid log(0) issues) 
calc_log2TPM <- function(df){
  df %>% 
    mutate(log2TPM_Female = log2(Female + 1)) %>% 
    mutate(log2TPM_Male = log2(Male + 1))
}

head_log2TPM <- calc_log2TPM(head_avg)
legs_log2TPM <- calc_log2TPM(legs_avg)
ov_test_log2TPM <- calc_log2TPM(ov_test_avg)


# Plot log2TPM ------------------------------------------------------------

# Make df into long format, creating cols for sex and log2TPM

head_long <- head_log2TPM %>% 
  pivot_longer(cols = c(log2TPM_Female, log2TPM_Male),
               names_to = "sex",
               values_to = "log2TPM") %>% 
  mutate(sex = gsub("log2TPM_", "", sex),
         tissue = "Head",
         group = paste(sex, ChrType, sep = "_"))

legs_long <- legs_log2TPM %>% 
  pivot_longer(cols = c(log2TPM_Female, log2TPM_Male),
               names_to = "sex",
               values_to = "log2TPM") %>% 
  mutate(sex = gsub("log2TPM_", "", sex),
         tissue = "Legs",
         group = paste(sex, ChrType, sep = "_"))

ov_test_long <- ov_test_log2TPM %>% 
  pivot_longer(cols = c(log2TPM_Female, log2TPM_Male),
               names_to = "sex",
               values_to = "log2TPM") %>% 
  mutate(sex = gsub("log2TPM_", "", sex),
         tissue = "Gonads",
         group = paste(sex, ChrType, sep = "_"))



# Filter df for tissue/sex combination

male_head_long <- head_long %>% filter(tissue == "Head", sex == "Male")
female_head_long <- head_long %>% filter(tissue == "Head", sex == "Female")
male_legs_long <- legs_long %>% filter(tissue == "Legs", sex == "Male")
female_legs_long <- legs_long %>% filter(tissue == "Legs", sex == "Female")

female_ov_test <- ov_test_long %>% filter(tissue == "Gonads", sex == "Female") #from ov vs testes comparison
male_testes <- ov_test_long %>% filter(tissue == "Gonads", sex == "Male")


# Plot function - log2TPM per tissue/sex combination

plot_log2TPM_per_tissue_sex <- function(data, value_col, title = NULL) {
  
  y_col <- rlang::sym(value_col)
  
  ggbetweenstats(
    data = data,
    x = ChrType,        # X vs Autosome
    y = !!y_col,
    xlab = "",
    ylab = "log2(TPM)",
    type = "np",
    plot.type = "box",
    pairwise.display = "significant",
    p.adjust.method = "BH",
    title = title,
    package = "ggsci",
    palette = "nrc_npg",
    results.subtitle = FALSE
  )+
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
}

### Somatic:
plot_log2TPM_per_tissue_sex(male_head_long, "log2TPM", title = "Male Head")
ggsave("./DC_plots/log2TPM_male_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_per_tissue_sex(female_head_long, "log2TPM", title = "Female Head")
ggsave("./DC_plots/log2TPM_female_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_per_tissue_sex(male_legs_long, "log2TPM", title = "Male Legs")
ggsave("./DC_plots/log2TPM_male_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_per_tissue_sex(female_legs_long, "log2TPM", title = "Female Legs")
ggsave("./DC_plots/log2TPM_female_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

### Ovaries:
plot_log2TPM_per_tissue_sex(female_ov_test, "log2TPM", title = "Female Ovaries") 
ggsave("./DC_plots/log2TPM_female_ovaries.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

### Male repro:
plot_log2TPM_per_tissue_sex(male_testes, "log2TPM", title = "Male Testes")
ggsave("./DC_plots/log2TPM_male_testes.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

# Plot function - log2TPM per tissue

plot_log2TPM_groups <- function(data, value_col, title = NULL) {
  
  y_col <- rlang::sym(value_col)
  
  ggbetweenstats(
    data = data,
    x = group,
    y = !!y_col,
    xlab = "",
    ylab = "log2(TPM)",
    type = "np",
    plot.type = "box",
    pairwise.display = "significant",
    p.adjust.method = "BH",
    title = title,
    package = "ggsci",
    palette = "nrc_npg",
    results.subtitle = FALSE
  )+
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
}

plot_log2TPM_groups(head_long, "log2TPM", title = "Head")
ggsave("./DC_plots/log2TPM_all_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_groups(legs_long, "log2TPM", title = "Legs")
ggsave("./DC_plots/log2TPM_all_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_groups(ov_test_long, "log2TPM", title = "Gonads")
ggsave("./DC_plots/log2TPM_ov_vs_testes.pdf",
       width = 8, height = 6, units = "in", dpi = 600)


# Calculate log2(M/F TPM) ------------------------------------------------------

# Function to calc log2(M/F TPM) (add 0.5 to avoid log(0) issues) 
calc_log2TPM_MvF <- function(df){
  df %>% 
    mutate(log2TPM_MvF = log2((Male + 1) / (Female + 1)))
}

head_log2TPM <- calc_log2TPM_MvF(head_avg) 
legs_log2TPM <- calc_log2TPM_MvF(legs_avg)
ov_test_log2TPM <- calc_log2TPM_MvF(ov_test_avg)


# Stats log2(M/F TPM) -----------------------------------------------------

# Function to get padj and medians

get_wilcox_and_median <- function(df, comparison_name, group1 = "X", group2 = "Autosome"){
  
  # keep only the two groups
  df_sub <- df %>% filter(ChrType %in% c(group1, group2))
  
  # Wilcoxon test
  wilcox_res <- df_sub %>% 
    wilcox_test(log2TPM_MvF ~ ChrType) %>% 
    adjust_pvalue(method = "BH") %>% 
    add_significance("p.adj")
  
  # Medians
  median_res <- df_sub %>% group_by(ChrType) %>% 
    summarise(median_value = median(log2TPM_MvF, na.rm = T), .groups = "drop")
  
  # Return as tibble
  tibble(
    comparison = comparison_name,
    group1 = group1,
    median_group1 = median_res$median_value[median_res$ChrType == group1],
    group2 = group2,
    median_group2 = median_res$median_value[median_res$ChrType == group2],
    wilcox_p = wilcox_res$p, # raw p-value
    padj = wilcox_res$p.adj, # adjusted p-value
    significance = wilcox_res$p.adj.signif # significance stars
  )
}

# Run on each df independently
head_DC <- get_wilcox_and_median(head_log2TPM, comparison_name = "Head")
legs_DC <- get_wilcox_and_median(legs_log2TPM, comparison_name = "Legs")
ov_test_DC <- get_wilcox_and_median(ov_test_log2TPM, comparison_name = "Gonads")

# Combine into one df
all_stats <- bind_rows(head_DC, legs_DC, ov_test_DC) %>% 
  mutate(padj = p.adjust(wilcox_p, method = "BH"))
all_stats

# Save
readr::write_tsv(all_stats, "./DC_plots/stats_log2MvF_cli_sexual.tsv")


# Plot log2(M/F TPM) ------------------------------------------------------

# Plot function per comparison

plot_log2MvF <- function(df, title, padj) {
  
  # label: p[FDR-adj.] = x.xxe-xx
  lab <- paste0("italic(p)[\"FDR-adj.\"]==\"",
                formatC(padj, format = "e", digits = 2), "\"")
  
  ggbetweenstats(
    data = df,
    x = ChrType,
    y = log2TPM_MvF,
    type = "np", # non-parametric test
    plot.type = "box",         
    pairwise.display = "all",
    p.adjust.method = "BH", # multiple testing correction
    conf.level = 0.99,
    title = title,
    xlab = "",
    ylab = "log2(M/F TPM)",
    package = "ggsci",
    palette = "nrc_npg",
    results.subtitle = FALSE
  )+
    ggsignif::geom_signif(comparisons = list(c("Autosome", "X")),
                          annotations = lab, parse = TRUE,
                          tip_length = 0.01, textsize = 4) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
}

plot_log2MvF(head_log2TPM, "Head",
             all_stats$padj[all_stats$comparison == "Head"])
ggsave("./DC_plots/log2MvF_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2MvF(legs_log2TPM, "Legs",
             all_stats$padj[all_stats$comparison == "Legs"])
ggsave("./DC_plots/log2MvF_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2MvF(ov_test_log2TPM, "Gonads",
             all_stats$padj[all_stats$comparison == "Gonads"])
ggsave("./DC_plots/log2MvF_ovaryVStestes.pdf",
       width = 8, height = 6, units = "in", dpi = 600)


# TPM comparison - male vs female -----------------------------------------

# Mean and median TPM per sex/ChrType

head_long %>% mutate(TPM = ifelse(sex == "Female", Female, Male)) %>% 
  group_by(group) %>% 
  summarise(mean_TPM = mean(TPM, na.rm = T),
            median_TPM = median(TPM, na.rm = T))

legs_long %>% mutate(TPM = ifelse(sex == "Female", Female, Male)) %>% 
  group_by(group) %>% 
  summarise(mean_TPM = mean(TPM, na.rm = T),
            median_TPM = median(TPM, na.rm = T))

ov_test_long %>% mutate(TPM = ifelse(sex == "Female", Female, Male)) %>% 
  group_by(group) %>% 
  summarise(mean_TPM = mean(TPM, na.rm = T),
            median_TPM = median(TPM, na.rm = T))



# does extent of DC vary along X? (S30-S34 in timema paper)- log2(M/F TPM) along X as dotplot

# tissue specificity of X vs auto using Tau?



# Combined DC figure (A4 landscape, 3 x 3) --------------------------------

library(patchwork)

## Colours and theme ----
chr_cols <- c(Autosome = "#E08E45", X = "#7B5EA7")

theme_dc <- theme(
  plot.title  = element_text(size = 17, face = "bold", hjust = 0),
  axis.title  = element_text(size = 15, face = "bold"),
  axis.text   = element_text(size = 13, colour = "black"),
  plot.margin = margin(15, 15, 5, 10)        # extra top margin for p labels
)

## P values: X vs autosome for log2TPM, BH across the six tests ----
tpm_sets <- list(
  Male_Head    = male_head_long,  Female_Head  = female_head_long,
  Male_Leg     = male_legs_long,  Female_Leg   = female_legs_long,
  Male_Gonad   = male_testes,     Female_Gonad = female_ov_test
)

tpm_stats <- imap_dfr(tpm_sets, ~ .x %>%
                        wilcox_test(log2TPM ~ ChrType) %>%
                        mutate(panel = .y)) %>%
  mutate(padj = p.adjust(p, method = "BH"))

tpm_stats   # check
readr::write_tsv(tpm_stats, "./DC_plots/stats_log2TPM_XvsA_cli_sexual.tsv")

## Plot function: one panel, X vs autosome ----
plot_dc_panel <- function(df, value_col, ylab, title, padj) {
  
  y_col <- rlang::sym(value_col)
  
  # label: p[FDR-adj.] = x.xxe-xx
  lab <- paste0("italic(p)[\"FDR-adj.\"]==\"",
                formatC(padj, format = "e", digits = 2), "\"")
  
  ggbetweenstats(
    data = df,
    x = ChrType,
    y = !!y_col,
    type = "np",
    plot.type = "boxviolin",
    title = title,
    xlab = "",
    ylab = ylab,
    results.subtitle = FALSE,
    point.args = list(alpha = 0.3, size = 1,
                      position = ggplot2::position_jitter(width = 0.08)),   # narrower jitter
    violin.args = list(width = 0.5, alpha = 0.2, na.rm = TRUE),             # narrower violins
    boxplot.args = list(width = 0.15, alpha = 0.5, na.rm = TRUE),
    centrality.point.args = list(size = 3.5, colour = "darkred"),
    centrality.label.args = list(size = 3.2, nudge_x = 0.38,               # smaller, pushed right
                                 label.padding = 0.15, segment.linetype = 4,
                                 min.segment.length = 0)
  ) +
    ggsignif::geom_signif(comparisons = list(c("Autosome", "X")),
                          annotations = lab, parse = TRUE,
                          tip_length = 0.01, textsize = 4.5, vjust = -0.2) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +          # headroom for p label
    coord_cartesian(clip = "off") +
    scale_colour_manual(values = chr_cols) +
    theme_dc
}

## Panels ----
# row 1: head
p1 <- plot_dc_panel(male_head_long,   "log2TPM", "log2(TPM)", "Male Head",
                    tpm_stats$padj[tpm_stats$panel == "Male_Head"])
p2 <- plot_dc_panel(female_head_long, "log2TPM", "log2(TPM)", "Female Head",
                    tpm_stats$padj[tpm_stats$panel == "Female_Head"])
p3 <- plot_dc_panel(head_log2TPM, "log2TPM_MvF", "log2(M/F TPM)", "Male to Female Ratio - Head",
                    all_stats$padj[all_stats$comparison == "Head"])

# row 2: legs
p4 <- plot_dc_panel(male_legs_long,   "log2TPM", "log2(TPM)", "Male Leg",
                    tpm_stats$padj[tpm_stats$panel == "Male_Leg"])
p5 <- plot_dc_panel(female_legs_long, "log2TPM", "log2(TPM)", "Female Leg",
                    tpm_stats$padj[tpm_stats$panel == "Female_Leg"])
p6 <- plot_dc_panel(legs_log2TPM, "log2TPM_MvF", "log2(M/F TPM)", "Male to Female Ratio - Leg",
                    all_stats$padj[all_stats$comparison == "Legs"])

# row 3: gonads
p7 <- plot_dc_panel(male_testes,    "log2TPM", "log2(TPM)", "Male Gonad",
                    tpm_stats$padj[tpm_stats$panel == "Male_Gonad"])
p8 <- plot_dc_panel(female_ov_test, "log2TPM", "log2(TPM)", "Female Gonad",
                    tpm_stats$padj[tpm_stats$panel == "Female_Gonad"])
p9 <- plot_dc_panel(ov_test_log2TPM, "log2TPM_MvF", "log2(M/F TPM)", "Male to Female Ratio - Gonad",
                    all_stats$padj[all_stats$comparison == "Gonads"])

## Combine and save ----
# 16 x 11.3 in keeps the A4 landscape ratio; scales down evenly onto an A4 page
p_dc <- (p1 | p2 | p3) /
  (p4 | p5 | p6) /
  (p7 | p8 | p9)

ggsave("./DC_plots/DC_3x3_landscape.pdf", p_dc,
       width = 16, height = 11.3, units = "in", device = cairo_pdf)














