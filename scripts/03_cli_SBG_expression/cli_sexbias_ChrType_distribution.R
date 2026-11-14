library(tidyverse)
setwd("/nesi/nobackup/ga02470/mcscan")

# 1. Setup ------------------------------------------------------------------

RNASEQ_DIR     <- "/nesi/nobackup/ga02470/sex_chromosome/cli_sbg_expression/results_df"
ORTHO_DIR      <- "/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups"
HAP_DIR        <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs"
OUT_DIR        <- "/nesi/nobackup/ga02470/sex_chromosome/cli_sbg_expression/ChrType_distribution"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)


## Cli scaffolds for labelling XL/XR on neo-X
xl_scaffold  <- "scaffold_2"
xr_scaffolds <- c("scaffold_11", "scaffold_13", "scaffold_17")


# 2. Cli sex-bias classification -------------------------------------------
# from cli_sexbiasedgenes.R outputs

z_legs   <- read_tsv(file.path(RNASEQ_DIR, "DEG_MvF_legs_cli_sexual.tsv"))
z_gonads <- read_tsv(file.path(RNASEQ_DIR, "DEG_MvF_gonads_cli_sexual.tsv"))

sbg_lookup <- bind_rows(
  z_legs   %>% mutate(tissue = "Legs"),
  z_gonads %>% mutate(tissue = "Gonads")) %>%
  select(gene_id, sex_bias, tissue)


# 3. Cli gene bed ---------------------------------------------------------------

# Read bed file that connects transcript IDs and Chromosome
cli_scaffolds <- read_tsv(
  "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/cli/cli_superscf_AGcombined.cds.bed",
  col_names = c("Chr", "start", "end", "Geneid", "score", "strand")
) %>%
  mutate(Geneid = str_remove(Geneid, "\\.t\\d+$")) %>%
  select(Geneid, Chr) %>%
  distinct()

cli_scaffolds
cli_scaffolds$Chr %>% unique()

# 4. Haplotype gene bed ----------------------------------------------------------

# Function to load gene bed files per haplotype
load_hap_chr <- function(bed_file) {
  read_tsv(bed_file, col_names = c("Chr", "start", "end", "Geneid", "score", "strand")) %>%
    mutate(Geneid = str_remove(Geneid, "\\.t\\d+$")) %>%
    select(Geneid, Chr) %>%
    distinct()
}

# Run once for each A and B hap per lineage
axg_A1_chr <- load_hap_chr(file.path(HAP_DIR, "axg_A1_AGcombined_NoUnloc.cds.bed"))
axg_B_chr  <- load_hap_chr(file.path(HAP_DIR, "axg_B_AGcombined_NoUnloc.cds.bed"))
axp_A1_chr <- load_hap_chr(file.path(HAP_DIR, "axp_A1_AGcombined_NoUnloc.cds.bed"))
axp_B_chr  <- load_hap_chr(file.path(HAP_DIR, "axp_B_AGcombined_NoUnloc.cds.bed"))
axi_A_chr  <- load_hap_chr(file.path(HAP_DIR, "axi_A_AGcombined_NoUnloc.cds.bed"))
axi_B1_chr <- load_hap_chr(file.path(HAP_DIR, "axi_B1_AGcombined_NoUnloc.cds.bed"))
axx_A1_chr <- load_hap_chr(file.path(HAP_DIR, "axx_A1_AGcombined_NoUnloc.cds.bed"))

head(axg_A1_chr)
axg_A1_chr$Chr %>% unique()


# 5. Single-copy orthologs ----------------------------------------------------------

# Rename headers in the sco table to just lineage_hap
clean_names <- function(df) {
  names(df) <- names(df) %>%
    str_replace("_AGcombined_wUnloc\\.proteins\\.min50aa$", "") %>%
    str_replace("_superscf_AGcombined\\.proteins\\.min50aa$", "")  # cli
  df
}

# Read Orthogroup gene count table
counts <- read_tsv(file.path(ORTHO_DIR, "Orthogroups.GeneCount.tsv"), show_col_types = FALSE) %>% clean_names()
counts %>% dim #30771 x 15
counts %>% head

# Read table with OG id and gene id per lineage and hap
ogs <- read_tsv(file.path(ORTHO_DIR, "Orthogroups.tsv"), show_col_types = FALSE) %>% clean_names()
ogs %>% dim #30771 x 14
ogs %>% head

# Function to extract SCO across haps 
## Input: haplotypes to require single-copy in (all at once), counts table, og to geneID table
build_sco <- function(target_cols, counts, ogs) {
  stopifnot(all(target_cols %in% names(counts)))
  # filter to single-copy counts in ALL of the haps specified
  single_copy_ids <- counts %>%
    filter(if_all(all_of(target_cols), ~ .x == 1)) %>%
    pull(Orthogroup)
  ogs %>%
    filter(Orthogroup %in% single_copy_ids) %>%
    select(Orthogroup, all_of(target_cols)) %>%
    mutate(across(-Orthogroup, ~ str_remove(.x, "\\.t\\d+$")))
}

## Shared single-copy ortholog set
ortho_clean <- build_sco(
  c("axg_A1", "axg_A3_B", "axp_A1", "axp_B", "axi_A", "axi_B1", "axx_A1", "cli"),
  counts, ogs
) %>%
  rename(axg_B = axg_A3_B)

cat("Shared SCO across cli + axg + axp + axi + axx:", nrow(ortho_clean), "OGs\n") #8922

nrow(ortho_clean)
head(ortho_clean)


# 6. Label ChrType for each lineage and hap --------------------------------------

ortho_labelled <- ortho_clean %>%
  # join to BED files connecting geneID to chromosome
  left_join(cli_scaffolds, by = c("cli" = "Geneid")) %>%
  # adds chromosome to each hap using geneIDs
  left_join(axg_A1_chr %>% rename(axg_A1_Chr = Chr), by = c("axg_A1" = "Geneid")) %>%
  left_join(axg_B_chr  %>% rename(axg_B_Chr  = Chr), by = c("axg_B"  = "Geneid")) %>%
  left_join(axp_A1_chr %>% rename(axp_A1_Chr = Chr), by = c("axp_A1" = "Geneid")) %>%
  left_join(axp_B_chr  %>% rename(axp_B_Chr  = Chr), by = c("axp_B"  = "Geneid")) %>%
  left_join(axi_A_chr  %>% rename(axi_A_Chr  = Chr), by = c("axi_A"  = "Geneid")) %>%
  left_join(axi_B1_chr %>% rename(axi_B1_Chr = Chr), by = c("axi_B1" = "Geneid")) %>%
  left_join(axx_A1_chr %>% rename(axx_A1_Chr = Chr), by = c("axx_A1" = "Geneid")) %>%
  mutate(
    axg_ChrType_A = case_when(
      is.na(axg_A1_Chr)                                        ~ NA_character_,
      str_detect(axg_A1_Chr, "^chr02") & Chr == xl_scaffold     ~ "XL",
      str_detect(axg_A1_Chr, "^chr02") & Chr %in% xr_scaffolds  ~ "XR",
      TRUE                                                       ~ "Autosome"
    ),
    axp_ChrType_A = case_when(
      is.na(axp_A1_Chr)                                        ~ NA_character_,
      str_detect(axp_A1_Chr, "^chr02") & Chr == xl_scaffold     ~ "XL",
      str_detect(axp_A1_Chr, "^chr02") & Chr %in% xr_scaffolds  ~ "XR",
      TRUE                                                       ~ "Autosome"
    ),
    axi_ChrType_A = case_when(
      is.na(axi_A_Chr)                                         ~ NA_character_,
      str_detect(axi_A_Chr, "^chr02") & Chr == xl_scaffold      ~ "XL",
      str_detect(axi_A_Chr, "^chr02") & Chr %in% xr_scaffolds   ~ "XR",
      TRUE                                                       ~ "Autosome"
    ),
    axx_ChrType_A = case_when(
      is.na(axx_A1_Chr)                                         ~ NA_character_,
      str_detect(axx_A1_Chr, "^chr02") & Chr == xl_scaffold      ~ "XL",
      str_detect(axx_A1_Chr, "^chr02") & Chr %in% xr_scaffolds   ~ "XR",
      TRUE                                                       ~ "Autosome"
    ),
    axg_ChrType_B = case_when(
      is.na(axg_B_Chr)                ~ NA_character_,
      str_detect(axg_B_Chr, "^chr02") ~ "X",
      Chr %in% xr_scaffolds           ~ "XR_homologs",
      TRUE                             ~ "Autosome"
    ),
    axp_ChrType_B = case_when(
      is.na(axp_B_Chr)                ~ NA_character_,
      str_detect(axp_B_Chr, "^chr02") ~ "X",
      Chr %in% xr_scaffolds           ~ "XR_homologs",
      TRUE                             ~ "Autosome"
    ),
    axi_ChrType_B = case_when(
      is.na(axi_B1_Chr)                ~ NA_character_,
      str_detect(axi_B1_Chr, "^chr02") ~ "X",
      Chr %in% xr_scaffolds            ~ "XR_homologs",
      TRUE                              ~ "Autosome"
    )
  )

head(ortho_labelled)
colnames(ortho_labelled)

# Report counts per ChrType
# Note: the NAs may be orthologs that were not detected as single-copy for that lineage, ignore them because they'll be filtered out downstream
cat("axg A1/B unmatched:", sum(is.na(ortho_labelled$axg_A1_Chr)), "/", sum(is.na(ortho_labelled$axg_B_Chr)), "\n")
cat("axp A1/B unmatched:", sum(is.na(ortho_labelled$axp_A1_Chr)), "/", sum(is.na(ortho_labelled$axp_B_Chr)), "\n")
cat("axi A/B1 unmatched:", sum(is.na(ortho_labelled$axi_A_Chr)),  "/", sum(is.na(ortho_labelled$axi_B1_Chr)), "\n")
cat("axx A1 unmatched:", sum(is.na(ortho_labelled$axx_A1_Chr)))

cat("AXG A/B ChrType:\n"); print(count(ortho_labelled, axg_ChrType_A)); print(count(ortho_labelled, axg_ChrType_B))
cat("AXP A/B ChrType:\n"); print(count(ortho_labelled, axp_ChrType_A)); print(count(ortho_labelled, axp_ChrType_B))
cat("AXI A/B ChrType:\n"); print(count(ortho_labelled, axi_ChrType_A)); print(count(ortho_labelled, axi_ChrType_B))
cat("AXX A1 ChrType:\n"); print(count(ortho_labelled, axx_ChrType_A))

cat("AXG neo-X_unclassified:\n")
print(ortho_labelled %>% filter(str_detect(axg_A1_Chr, "^chr02")) %>% count(axg_ChrType_A))


# 7. Reshape to one row per (lineage, hap, Orthogroup) -----------------------

lineage_hap_map <- tribble(
  ~lineage, ~hap, ~gene_col, ~ChrType_col,
  "AXG",    "A",  "axg_A1",  "axg_ChrType_A",
  "AXG",    "B",  "axg_B",   "axg_ChrType_B",
  "AXP",    "A",  "axp_A1",  "axp_ChrType_A",
  "AXP",    "B",  "axp_B",   "axp_ChrType_B",
  "AXI",    "A",  "axi_A",   "axi_ChrType_A",
  "AXI",    "B",  "axi_B1",  "axi_ChrType_B",
  "AXX",    "A",  "axx_A1",  "axx_ChrType_A"
)

# Long format table with OG, cli gene ID, lineage, hap, ChrType
build_lineage_hap_df <- function(lineage, hap, gene_col, ChrType_col) {
  ortho_labelled %>%
    filter(!is.na(.data[[gene_col]]), .data[[gene_col]] != "",
           !is.na(.data[[ChrType_col]])) %>%
    transmute(
      Orthogroup,
      cli,
      lineage = lineage,
      hap     = hap,
      ChrType = .data[[ChrType_col]]
    )
}

lineage_hap_df <- pmap_dfr(lineage_hap_map, build_lineage_hap_df)

lineage_hap_df %>% count(lineage, hap, ChrType) %>% print(n = Inf)


# 8. Attach Cli sex-bias (per tissue) and build the combined ChrType label -------------

chrtype_sb <- lineage_hap_df %>%
  inner_join(sbg_lookup, by = c("cli" = "gene_id"), relationship = "many-to-many") %>%
  mutate(
    ChrType_label = paste0(ChrType, "_hap", hap),
    ChrType_label = factor(ChrType_label,
                           levels = c("XL_hapA", "XR_hapA", "neo-X_unclassified_hapA", "Autosome_hapA",
                                      "X_hapB", "XR_homologs_hapB", "Autosome_hapB")),
    sex_bias = recode(sex_bias,
                      "male-biased"   = "MBG",
                      "female-biased" = "FBG",
                      "unbiased"      = "UBG"),
    sex_bias = factor(sex_bias, levels = c("MBG", "UBG", "FBG")),
    lineage  = factor(lineage, levels = c("AXG", "AXP", "AXI", "AXX")),
    tissue   = factor(tissue,  levels = c("Gonads", "Legs"))
  )

# n per lineage x tissue x ChrType x sex_bias - check cell sizes before trusting plot
summary_chrtype_sb <- chrtype_sb %>% dplyr::count(lineage, tissue, ChrType_label, sex_bias) %>% print(n = Inf)

write_tsv(summary_chrtype_sb, file.path(OUT_DIR, "SBG_distribution_Acanthoxyla.tsv"))


# 9. Proportions per lineage x tissue x ChrType ------------------------------
prop_df <- chrtype_sb %>%
  group_by(lineage, tissue, ChrType_label, sex_bias) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(lineage, tissue, ChrType_label) %>%
  mutate(prop = n / sum(n))

write_tsv(prop_df, file.path(OUT_DIR, "cli_sexbias_ChrType_proportions.tsv"))

# 10. SBG proportion across lineages x ChrType --------------

# ChrType categories
category_levels <- c("auto_cli", "auto_B", "auto_A",
                     "X_cli", "X_B", "XL_A",
                     "ch11+13+17_cli", "ch11+13+17_B", "XR_A")

# SBG categories
gonad_sexbias_cols <- c("MBG" = "#2166AC", "FBG" = "#B2182B")

# Function to extract stats out of CLI results
build_cli_baseline <- function(z_df) {
  z_df %>%
    filter(gene_id %in% ortho_clean$cli) %>%
    left_join(cli_scaffolds, by = c("gene_id" = "Geneid")) %>%
    mutate(
      ChrType = case_when(
        is.na(Chr)             ~ NA_character_,
        Chr == xl_scaffold     ~ "X_cli",
        Chr %in% xr_scaffolds  ~ "ch11+13+17_cli",
        TRUE                    ~ "auto_cli"
      ),
      sex_bias_cat = recode(sex_bias,
                            "male-biased"   = "MBG",
                            "female-biased" = "FBG",
                            "unbiased"      = "UBG")
    ) %>%
    filter(!is.na(ChrType))
}

summarise_baseline <- function(cli_own_df) {
  cli_own_df %>%
    group_by(ChrType) %>%
    mutate(total_n = n()) %>%
    ungroup() %>%
    filter(sex_bias_cat %in% c("MBG", "FBG")) %>%
    group_by(ChrType, sex_bias_cat) %>%
    summarise(prop = n() / first(total_n), n = n(), .groups = "drop") %>%
    rename(category = ChrType, sex_bias = sex_bias_cat)
}

# Function to relabel the ChrType of Acanthoxyla 
build_hap_sb <- function(tissue_name) {
  chrtype_sb %>%
    filter(tissue == tissue_name, ChrType_label != "neo-X_unclassified_hapA") %>%
    mutate(
      category = case_when(
        ChrType_label == "XL_hapA"          ~ "XL_A",
        ChrType_label == "XR_hapA"          ~ "XR_A",
        ChrType_label == "Autosome_hapA"    ~ "auto_A",
        ChrType_label == "X_hapB"           ~ "X_B",
        ChrType_label == "XR_homologs_hapB" ~ "ch11+13+17_B",
        ChrType_label == "Autosome_hapB"    ~ "auto_B"
      )
    ) %>%
    distinct(Orthogroup, category, sex_bias)   # one row per ortholog per category, not one per lineage
}

# Extract proportions of MBG and FBG for Acanthoxyla haps
summarise_pooled <- function(hap_sb_df) {
  hap_sb_df %>%
    group_by(category) %>%
    mutate(total_n = n()) %>%
    ungroup() %>%
    filter(sex_bias %in% c("MBG", "FBG")) %>%
    group_by(category, sex_bias) %>%
    summarise(prop = n() / first(total_n), n = n(), .groups = "drop")
}

# Build labels for n orthologs per category
build_x_labels <- function(cli_own_df, hap_sb_df) {
  total_n_cli <- cli_own_df %>% count(ChrType, name = "total_n") %>% rename(category = ChrType)
  total_n_lineages <- hap_sb_df %>% count(category, name = "total_n")
  bind_rows(total_n_cli, total_n_lineages) %>%
    mutate(label = paste0(category, "\n(n=", total_n, ")")) %>%
    select(category, label) %>%
    deframe()
}

## Gonadal SBG -----------------------------------------------------------------

cli_own_gonads <- build_cli_baseline(z_gonads)
cli_baseline_gonads <- summarise_baseline(cli_own_gonads)

hap_sb_gonads <- build_hap_sb("Gonads")
pooled_props_gonads <- summarise_pooled(hap_sb_gonads)

x_labels_gonads <- build_x_labels(cli_own_gonads, hap_sb_gonads)

gonad_sexbias_df <- bind_rows(cli_baseline_gonads, pooled_props_gonads) %>%
  mutate(
    category = factor(category, levels = category_levels),
    sex_bias = factor(sex_bias, levels = c("MBG", "FBG"))
  )

# Inspect before plotting
cli_baseline_gonads
pooled_props_gonads
gonad_sexbias_df

p_gonad_sexbias <- ggplot(gonad_sexbias_df, aes(x = category, y = prop, fill = sex_bias)) +
  geom_col(position = "stack", color = "black", linewidth = 0.3, width = 0.7) +
  geom_text(aes(label = paste0(n, " (", scales::percent(prop, accuracy = 1), ")")),
            position = position_stack(vjust = 0.5),
            color = "white", fontface = "bold", size = 3) +
  scale_fill_manual(values = gonad_sexbias_cols, name = "") +
  scale_x_discrete(drop = FALSE, labels = x_labels_gonads[category_levels]) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0),
                     labels = scales::percent_format(accuracy = 1)) +
  labs(x = "", y = "Proportion of total genes",
       title = "Gonadal sex-bias gene distribution across Acanthoxyla haps") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x  = element_text(face = "bold", angle = 45, hjust = 1),
    axis.text.y  = element_text(face = "bold"),
    axis.title.y = element_text(face = "bold"),
    legend.position = "right",
    legend.text     = element_text(size = 10, face = "bold"),
    plot.title   = element_text(face = "bold", hjust = 0.5, size = 13)
  )

p_gonad_sexbias


## Leg SBG ------------------------------------------------------------------

cli_own_legs <- build_cli_baseline(z_legs)
cli_baseline_legs <- summarise_baseline(cli_own_legs)

hap_sb_legs <- build_hap_sb("Legs")
pooled_props_legs <- summarise_pooled(hap_sb_legs)

x_labels_legs <- build_x_labels(cli_own_legs, hap_sb_legs)

legs_sexbias_df <- bind_rows(cli_baseline_legs, pooled_props_legs) %>%
  mutate(
    category = factor(category, levels = category_levels),
    sex_bias = factor(sex_bias, levels = c("MBG", "FBG"))
  )

cli_baseline_legs
pooled_props_legs
legs_sexbias_df

p_legs_sexbias <- ggplot(legs_sexbias_df, aes(x = category, y = prop, fill = sex_bias)) +
  geom_col(position = "stack", color = "black", linewidth = 0.3, width = 0.7) +
  geom_text(aes(label = paste0(n, " (", scales::percent(prop, accuracy = 1), ")")),
            position = position_stack(vjust = 0.5),
            color = "white", fontface = "bold", size = 3) +
  scale_fill_manual(values = gonad_sexbias_cols, name = "") +
  scale_x_discrete(drop = FALSE, labels = x_labels_legs[category_levels]) +
  scale_y_continuous(limits = c(0, 0.1), expand = c(0, 0),
                     labels = scales::percent_format(accuracy = 1)) +
  labs(x = "", y = "Proportion of total genes",
       title = "Leg sex-bias gene distribution across Acanthoxyla haps") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x  = element_text(face = "bold", angle = 45, hjust = 1),
    axis.text.y  = element_text(face = "bold"),
    axis.title.y = element_text(face = "bold"),
    legend.position = "right",
    legend.text     = element_text(size = 10, face = "bold"),
    plot.title   = element_text(face = "bold", hjust = 0.5, size = 13)
  )

p_legs_sexbias


# Cli sex-bias summary table (legs + gonads) ------------------------------

## 1. Total annotated genes per chromosome type (from Cli bed) ----
# chrtype_cli: gene_id + ChrType (X = scaffold_2), built from cli_superscf_AGcombined.cds.bed
total_genes <- chrtype_cli %>%
  dplyr::count(ChrType, name = "Total genes")


## 2. Combine legs and gonads DESeq2 results, add ChrType ----
z_both <- bind_rows(
  z_legs   %>% mutate(Tissue = "Legs"),
  z_gonads %>% mutate(Tissue = "Gonads")
) %>%
  mutate(gene_id = str_remove(gene_id, "\\.t\\d+$")) %>%
  left_join(chrtype_cli, by = "gene_id")

# genes in results with no bed match (excluded from table)
z_both %>% filter(is.na(ChrType)) %>% dplyr::count(Tissue)

z_both <- z_both %>% filter(!is.na(ChrType))

## 3. Count sex-bias categories per tissue x chromosome ----
sb_counts <- z_both %>%
  dplyr::count(Tissue, ChrType, sex_bias) %>%
  group_by(Tissue, ChrType) %>%
  mutate(`Expressed genes` = sum(n)) %>%
  ungroup() %>%
  pivot_wider(names_from = sex_bias, values_from = n, values_fill = 0)

## 4. Format as "n (%)" of expressed genes ----
sb_summary <- sb_counts %>%
  left_join(total_genes, by = "ChrType") %>%
  mutate(
    `Male-biased (%)`   = sprintf("%d (%.1f%%)", `male-biased`,   100 * `male-biased`   / `Expressed genes`),
    `Female-biased (%)` = sprintf("%d (%.1f%%)", `female-biased`, 100 * `female-biased` / `Expressed genes`),
    `Unbiased (%)`      = sprintf("%d (%.1f%%)", unbiased,        100 * unbiased        / `Expressed genes`)
  ) %>%
  select(Tissue, Chromosome = ChrType, `Total genes`, `Expressed genes`,
         `Male-biased (%)`, `Female-biased (%)`, `Unbiased (%)`) %>%
  arrange(Tissue, Chromosome)

sb_summary

## 5. Save for Excel ----
write_csv(sb_summary, "/nesi/nobackup/ga02470/sex_chromosome/cli_sbg_expression/results_df/cli_sexbias_summary.csv")










