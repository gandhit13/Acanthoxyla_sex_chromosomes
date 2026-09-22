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

tpm <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/intermediate_df/counts_CLM_CLF-TP_tpm.txt",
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


# Define comparisons ----------------------------------------------------------

# Define columns
head_male   <- grep("CLM.*\\.H\\.", colnames(tpm_annot), value = TRUE)
head_female <- grep("CLF.*\\.H\\.", colnames(tpm_annot), value = TRUE)

legs_male   <- grep("CLM.*\\.L\\.", colnames(tpm_annot), value = TRUE)
legs_female <- grep("CLF.*\\.L\\.", colnames(tpm_annot), value = TRUE)

testes_male <- grep("CLM.*\\.T\\.", colnames(tpm_annot), value = TRUE)
ovary_female <- grep("CLF.*\\.O\\.", colnames(tpm_annot), value = TRUE)

accessory_male <- grep("CLM.*\\.A\\.", colnames(tpm_annot), value = TRUE)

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

# Ovary vs accessory
ov_acc_df <- tpm_annot %>%
  select(Geneid, Chr, ChrType,
         all_of(ovary_female), all_of(accessory_male))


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
head_df %>% dim()
    ## 35654 genes retained - with min 4 reps filter

# Legs filtered
legs_filtered <- filter_genes(legs_df, legs_female, legs_male)
legs_filtered %>% dim()
  ## 8874 genes retained - with min 2 reps filter

# Ovary vs testes
ov_test_filtered <- filter_genes(ov_test_df, ovary_female, testes_male)
ov_test_filtered %>% dim()
  ## 8525 genes retained - with min 2 reps filter

# Ovary vs accessory
ov_acc_filtered <- filter_genes(ov_acc_df, ovary_female, accessory_male)
ov_acc_filtered %>% dim()
  ## 4746 genes retained - with min 2 reps filter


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

# Ovary vs accessory
ov_acc_avg <- ov_acc_df %>%
  filter_genes(ovary_female, accessory_male) %>%
  mutate(
    Female = rowMeans(across(all_of(ovary_female)), na.rm = TRUE),
    Male   = rowMeans(across(all_of(accessory_male)), na.rm = TRUE)
  ) %>%
  select(Geneid, Chr, ChrType, Female, Male)

## how many A/auto retained in accessory with TPM>1
ov_test_avg %>%
  group_by(ChrType) %>%
  summarise(male_genes = sum(Male > 1, na.rm = TRUE))
## 189 X, 4557 auto


# Summary counts ----------------------------------------------------------

# Total N genes in each comparison
head_avg %>%
  pivot_longer(cols = c(Female, Male), names_to = "Sex", values_to = "TPM") %>%
  group_by(ChrType, Sex) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(pct = round(n / sum(n) * 100, 1))

leg_avg %>%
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
    mutate(log2TPM_Female = log2(Female + 0.5)) %>% 
    mutate(log2TPM_Male = log2(Male + 0.5))
}

head_log2TPM <- calc_log2TPM(head_avg)
legs_log2TPM <- calc_log2TPM(legs_avg)
ov_test_log2TPM <- calc_log2TPM(ov_test_avg)
ov_acc_log2TPM <- calc_log2TPM(ov_acc_avg)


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


ov_acc_long <- ov_acc_log2TPM %>% 
  pivot_longer(cols = c(log2TPM_Female, log2TPM_Male),
               names_to = "sex",
               values_to = "log2TPM") %>% 
  mutate(sex = gsub("log2TPM_", "", sex),
         tissue = "Ovary_vs_Accessory",
         group = paste(sex, ChrType, sep = "_"))

ov_test_long <- ov_test_log2TPM %>% 
  pivot_longer(cols = c(log2TPM_Female, log2TPM_Male),
               names_to = "sex",
               values_to = "log2TPM") %>% 
  mutate(sex = gsub("log2TPM_", "", sex),
         tissue = "Ovary_vs_Testes",
         group = paste(sex, ChrType, sep = "_"))



# Filter df for tissue/sex combination

male_head_long <- head_long %>% filter(tissue == "Head", sex == "Male")
female_head_long <- head_long %>% filter(tissue == "Head", sex == "Female")
male_legs_long <- legs_long %>% filter(tissue == "Legs", sex == "Male")
female_legs_long <- legs_long %>% filter(tissue == "Legs", sex == "Female")


female_ov_acc <- ov_acc_long %>% filter(tissue == "Ovary_vs_Accessory", sex == "Female") #from ov vs access comparison
female_ov_test <- ov_test_long %>% filter(tissue == "Ovary_vs_Testes", sex == "Female") #from ov vs testes comparison

  ### combined df from both comparisons using outer_join:
female_ov_all <- full_join(female_ov_acc, female_ov_test,
                           by = "Geneid", suffix = c("_acc", "_test")) %>% 
  mutate(ChrType = ChrType_acc) %>% 
  pivot_longer(cols = c(log2TPM_acc, log2TPM_test),
    names_to = "tissue_comparison",
    values_to = "log2TPM") %>%
  mutate(
    tissue = ifelse(tissue_comparison == "log2TPM_acc", "Ovary_vs_Accessory", "Ovary_vs_Testes"),
    sex = coalesce(sex_acc, sex_test)) 

male_accessory <- ov_acc_long %>% filter(tissue == "Ovary_vs_Accessory", sex == "Male")
male_testes <- ov_test_long %>% filter(tissue == "Ovary_vs_Testes", sex == "Male")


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
ggsave("./intermediate_plots/log2TPM_male_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_per_tissue_sex(female_head_long, "log2TPM", title = "Female Head")
ggsave("./intermediate_plots/log2TPM_female_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_per_tissue_sex(male_legs_long, "log2TPM", title = "Male Legs")
ggsave("./intermediate_plots/log2TPM_male_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_per_tissue_sex(female_head_long, "log2TPM", title = "Female Legs")
ggsave("./intermediate_plots/log2TPM_female_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

### Ovaries (all genes from ov_test and ov_acc comparisons combined):
plot_log2TPM_per_tissue_sex(female_ov_all, "log2TPM", title = "Female Ovaries") 
ggsave("./intermediate_plots/log2TPM_female_ovaries.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

### Male repro:
plot_log2TPM_per_tissue_sex(male_accessory, "log2TPM", title = "Male Accessory glands")
ggsave("./intermediate_plots/log2TPM_male_accessory.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_per_tissue_sex(male_testes, "log2TPM", title = "Male Testes")
ggsave("./intermediate_plots/log2TPM_male_testes.pdf",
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
ggsave("./intermediate_plots/log2TPM_all_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_groups(legs_long, "log2TPM", title = "Legs")
ggsave("./intermediate_plots/log2TPM_all_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_groups(ov_acc_long, "log2TPM", title = "Ovary vs Accessory glands")
ggsave("./intermediate_plots/log2TPM_ov_vs_access.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_groups(ov_test_long, "log2TPM", title = "Ovary vs Testes")
ggsave("./intermediate_plots/log2TPM_ov_vs_testes.pdf",
       width = 8, height = 6, units = "in", dpi = 600)


# Calculate log2(M/F TPM) ------------------------------------------------------

# Function to calc log2(M/F TPM) (add 0.5 to avoid log(0) issues) 
calc_log2TPM_MvF <- function(df){
  df %>% 
    mutate(log2TPM_MvF = log2((Male + 0.5) / (Female + 0.5)))
}

head_log2TPM <- calc_log2TPM_MvF(head_avg) 
legs_log2TPM <- calc_log2TPM_MvF(legs_avg)
ov_test_log2TPM <- calc_log2TPM_MvF(ov_test_avg)
ov_acc_log2TPM <- calc_log2TPM_MvF(ov_acc_avg)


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
ov_test_DC <- get_wilcox_and_median(ov_test_log2TPM, comparison_name = "Ovary_vs_Testes")
ov_acc_DC <- get_wilcox_and_median(ov_acc_log2TPM, comparison_name = "Ovary_vs_Accessory_gland")

# Combine into one df
all_stats <- bind_rows(head_DC, legs_DC, ov_test_DC, ov_acc_DC)
all_stats

# Save
readr::write_tsv(all_stats, "./results_df/stats_log2MvF_cli_sexual.tsv")


# Plot log2(M/F TPM) ------------------------------------------------------

# Plot function per comparison

plot_log2MvF <- function(df, title) {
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
    results.subtitle = TRUE
  )+
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
}

plot_log2MvF(head_log2TPM, "Head")
ggsave("./results_plots/log2MvF_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2MvF(legs_log2TPM, "Legs")
ggsave("./results_plots/log2MvF_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2MvF(ov_test_log2TPM, "Ovary vs Testes")
ggsave("./results_plots/log2MvF_ovaryVStestes.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2MvF(ov_acc_log2TPM, "Ovary vs Accessory")
ggsave("./results_plots/log2MvF_ovaryVSaccessory.pdf",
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



















