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

# Annotate X vs autosomes ----------------------------------------------------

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


# Average across reps -----------------------------------------------------

# Head
head_avg <- head_df %>%
  mutate(
    Female = rowMeans(across(all_of(head_female)), na.rm = TRUE),
    Male   = rowMeans(across(all_of(head_male)), na.rm = TRUE)
  ) %>%
  select(Geneid, Chr, ChrType, Female, Male)

# Legs
legs_avg <- legs_df %>%
  mutate(
    Female = rowMeans(across(all_of(legs_female)), na.rm = TRUE),
    Male   = rowMeans(across(all_of(legs_male)), na.rm = TRUE)
  ) %>%
  select(Geneid, Chr, ChrType, Female, Male)

# Ovary vs testes
ov_test_avg <- ov_test_df %>%
  mutate(
    Female = rowMeans(across(all_of(ovary_female)), na.rm = TRUE),
    Male   = rowMeans(across(all_of(testes_male)), na.rm = TRUE)
  ) %>%
  select(Geneid, Chr, ChrType, Female, Male)


## Summary of how many genes with TPM=0

summary_TPM_table <- function(df) {
  total <- nrow(df)
  
  # Calculate stats per ChrType
  stats <- df %>%
    group_by(ChrType) %>%
    summarise(
      n          = n(),
      n_f_zero   = sum(Female == 0),
      n_f_gt0    = sum(Female > 0),
      n_f_gt1    = sum(Female > 1),
      n_m_zero   = sum(Male == 0),
      n_m_gt0    = sum(Male > 0),
      n_m_gt1    = sum(Male > 1),
      .groups = "drop"
    )
  
  # Extract values for Autosome and X
  auto <- stats %>% filter(ChrType == "Autosome")
  x    <- stats %>% filter(ChrType == "X")  # adjust label if needed
  
  # Build the wide table
  tibble(
    Metric = c(
      "Total N genes",    "",
      "N with TPM=0",    "% with TPM=0",    "",
      "N with TPM>0",    "% with TPM>0",    "",
      "N with TPM>1",    "% with TPM>1"
    ),
    Male_Auto = c(
      auto$n,            "",
      auto$n_m_zero,     round(auto$n_m_zero / auto$n * 100, 1), "",
      auto$n_m_gt0,      round(auto$n_m_gt0  / auto$n * 100, 1), "",
      auto$n_m_gt1,      round(auto$n_m_gt1  / auto$n * 100, 1)
    ),
    Male_X = c(
      x$n,               "",
      x$n_m_zero,        round(x$n_m_zero / x$n * 100, 1),       "",
      x$n_m_gt0,         round(x$n_m_gt0  / x$n * 100, 1),       "",
      x$n_m_gt1,         round(x$n_m_gt1  / x$n * 100, 1)
    ),
    Female_Auto = c(
      auto$n,            "",
      auto$n_f_zero,     round(auto$n_f_zero / auto$n * 100, 1), "",
      auto$n_f_gt0,      round(auto$n_f_gt0  / auto$n * 100, 1), "",
      auto$n_f_gt1,      round(auto$n_f_gt1  / auto$n * 100, 1)
    ),
    Female_X = c(
      x$n,               "",
      x$n_f_zero,        round(x$n_f_zero / x$n * 100, 1),       "",
      x$n_f_gt0,         round(x$n_f_gt0  / x$n * 100, 1),       "",
      x$n_f_gt1,         round(x$n_f_gt1  / x$n * 100, 1)
    )
  )
}


head_summary_0TPM <- summary_TPM(head_avg)
View(t(head_summary_0TPM))

legs_summary_0TPM <- summary_TPM(legs_avg)
View(t(legs_summary_0TPM))

ov_test_summary_0TPM <- summary_TPM(ov_test_avg)
View(t(ov_test_summary_0TPM))


## Mean and median TPM per sex/ChrType

head_avg %>%
  summarise(
    Male_Autosome_mean   = mean(Male[ChrType == "Autosome"], na.rm = TRUE),
    Male_X_mean          = mean(Male[ChrType == "X"], na.rm = TRUE),
    Female_Autosome_mean = mean(Female[ChrType == "Autosome"], na.rm = TRUE),
    Female_X_mean        = mean(Female[ChrType == "X"], na.rm = TRUE),
    
    Male_Autosome_median   = median(Male[ChrType == "Autosome"], na.rm = TRUE),
    Male_X_median          = median(Male[ChrType == "X"], na.rm = TRUE),
    Female_Autosome_median = median(Female[ChrType == "Autosome"], na.rm = TRUE),
    Female_X_median        = median(Female[ChrType == "X"], na.rm = TRUE)
  )

legs_avg %>%
  summarise(
    Male_Autosome_mean   = mean(Male[ChrType == "Autosome"], na.rm = TRUE),
    Male_X_mean          = mean(Male[ChrType == "X"], na.rm = TRUE),
    Female_Autosome_mean = mean(Female[ChrType == "Autosome"], na.rm = TRUE),
    Female_X_mean        = mean(Female[ChrType == "X"], na.rm = TRUE),
    
    Male_Autosome_median   = median(Male[ChrType == "Autosome"], na.rm = TRUE),
    Male_X_median          = median(Male[ChrType == "X"], na.rm = TRUE),
    Female_Autosome_median = median(Female[ChrType == "Autosome"], na.rm = TRUE),
    Female_X_median        = median(Female[ChrType == "X"], na.rm = TRUE)
  )


ov_test_avg %>%
  summarise(
    Male_Autosome_mean   = mean(Male[ChrType == "Autosome"], na.rm = TRUE),
    Male_X_mean          = mean(Male[ChrType == "X"], na.rm = TRUE),
    Female_Autosome_mean = mean(Female[ChrType == "Autosome"], na.rm = TRUE),
    Female_X_mean        = mean(Female[ChrType == "X"], na.rm = TRUE),
    
    Male_Autosome_median   = median(Male[ChrType == "Autosome"], na.rm = TRUE),
    Male_X_median          = median(Male[ChrType == "X"], na.rm = TRUE),
    Female_Autosome_median = median(Female[ChrType == "Autosome"], na.rm = TRUE),
    Female_X_median        = median(Female[ChrType == "X"], na.rm = TRUE)
  )


# Plot TPM ----------------------------------------------------------------

# combine all tissues into one long df
all_avg <- bind_rows(
  head_avg    %>% mutate(Tissue = "Head"),
  legs_avg    %>% mutate(Tissue = "Legs"),
  ov_test_avg %>% mutate(Tissue = "Ovary/Testes")
) %>%
  pivot_longer(cols = c(Female, Male),
               names_to = "Sex",
               values_to = "TPM") %>%
  mutate(
    Tissue_Sex = paste(Tissue, Sex, sep = " "),
    Tissue_Sex = factor(Tissue_Sex, levels = c(
      "Head Female", "Head Male",
      "Legs Female", "Legs Male",
      "Ovary/Testes Female", "Ovary/Testes Male"
    ))
  )

# plot
ggplot(all_avg, aes(x = Tissue_Sex, y = (TPM + 1), fill = ChrType)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3) +
  scale_fill_manual(values = c("Autosome" = "#4DBBD5", "X" = "#E64B35")) +
  labs(
    x = "",
    y = "TPM",
    fill = "Chromosome",
    title = "TPM distribution by tissue, sex and chromosome"
  ) +
  theme_bw() +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1),
    plot.title   = element_text(size = 14, face = "bold", hjust = 0.5),
    legend.position = "top"
  ) +
  coord_cartesian(ylim = c(0, 1000))


zero_tpm_table_v2 <- bind_rows(
  head_avg    %>% mutate(Tissue = "Head"),
  legs_avg    %>% mutate(Tissue = "Legs"),
  ov_test_avg %>% mutate(Tissue = "Ovary/Testes")
) %>%
  pivot_longer(cols = c(Female, Male),
               names_to = "Sex",
               values_to = "TPM") %>%
  group_by(Tissue, Sex, ChrType) %>%
  summarise(
    total    = n(),
    zero_TPM = sum(TPM == 0),
    expr_TPM = sum(TPM  > 0),
    .groups  = "drop"
  ) %>%
  group_by(Tissue, Sex) %>%          # regroup by tissue+sex only
  mutate(
    grand_total    = sum(total),      # total genes across X + autosome
    pct_zero_of_all = round(zero_TPM / grand_total * 100, 1),
    pct_expr_of_all = round(expr_TPM / grand_total * 100, 1)
  ) %>%
  arrange(Tissue, Sex, ChrType)

zero_tpm_table_v2 %>%
  select(Tissue, Sex, ChrType, total, zero_TPM, expr_TPM, 
         pct_zero_of_all, pct_expr_of_all)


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
         tissue = "Ovary_vs_Testes",
         group = paste(sex, ChrType, sep = "_"))



# Filter df for tissue/sex combination

male_head_long <- head_long %>% filter(tissue == "Head", sex == "Male")
female_head_long <- head_long %>% filter(tissue == "Head", sex == "Female")
male_legs_long <- legs_long %>% filter(tissue == "Legs", sex == "Male")
female_legs_long <- legs_long %>% filter(tissue == "Legs", sex == "Female")
female_ov_test <- ov_test_long %>% filter(tissue == "Ovary_vs_Testes", sex == "Female") #from ov vs testes comparison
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
ggsave("./intermediate_plots/log2TPM_noTPMfilt_male_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_per_tissue_sex(female_head_long, "log2TPM", title = "Female Head")
ggsave("./intermediate_plots/log2TPM_noTPMfilt_female_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_per_tissue_sex(male_legs_long, "log2TPM", title = "Male Legs")
ggsave("./intermediate_plots/log2TPM_noTPMfilt_male_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2TPM_per_tissue_sex(female_head_long, "log2TPM", title = "Female Legs")
ggsave("./intermediate_plots/log2TPM_noTPMfilt_female_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

### Ovaries (all genes from ov_test and ov_acc comparisons combined):
plot_log2TPM_per_tissue_sex(female_ov_test, "log2TPM", title = "Female Ovaries") 
ggsave("./intermediate_plots/log2TPM_noTPMfilt_female_ovaries.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

### Male repro:
plot_log2TPM_per_tissue_sex(male_testes, "log2TPM", title = "Male Testes")
ggsave("./intermediate_plots/log2TPM_noTPMfilt_male_testes.pdf",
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
ggsave("./results_plots/log2MvF_noTPMfilt_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2MvF(legs_log2TPM, "Legs")
ggsave("./results_plots/log2MvF_noTPMfilt_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_log2MvF(ov_test_log2TPM, "Ovary vs Testes")
ggsave("./results_plots/log2MvF_noTPMfilt_ovaryVStestes.pdf",
       width = 8, height = 6, units = "in", dpi = 600)



# Plot TPM(Male/Female) ---------------------------------------------------


# Add linear ratio column to your avg dataframes
head_avg <- head_avg %>% mutate(TPM_MvF = Male / (Female + 0.01))  # +0.01 avoids div by zero
legs_avg <- legs_avg %>% mutate(TPM_MvF = Male / (Female + 0.01))
ov_test_avg <- ov_test_avg %>% mutate(TPM_MvF = Male / (Female + 0.01))


# Plot function
plot_MvF_linear <- function(df, title) {
  ggbetweenstats(
    data = df,
    x = ChrType,
    y = TPM_MvF,
    type = "np",
    plot.type = "box",
    pairwise.display = "all",
    p.adjust.method = "BH",
    conf.level = 0.99,
    title = title,
    xlab = "",
    ylab = "M/F TPM ratio",
    package = "ggsci",
    palette = "nrc_npg",
    results.subtitle = TRUE
  ) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
}


plot_MvF_linear(head_avg, "Head")
ggsave("./results_plots/TPM_MvF_noTPMfilt_head.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_MvF_linear(legs_avg, "Legs")
ggsave("./results_plots/TPM_MvF_noTPMfilt_legs.pdf",
       width = 8, height = 6, units = "in", dpi = 600)

plot_MvF_linear(ov_test_avg, "Ovary vs Testes")
ggsave("./results_plots/TPM_MvF_noTPMfilt_ovaryVStestes.pdf",
       width = 8, height = 6, units = "in", dpi = 600)













