library(dplyr)
library(tidyverse)
library(DESeq2)
library(purrr)
library(ggstatsplot)
library(rstatix)
library(DESeq2)

setwd("~/00_nesi_projects/ga02470_nobackup/rnaseq_map/RNAseq_DC")


# Read parthenogen log2TPM df -------------------------------------------------

in_dir <- "/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/clean_counts"

axg_A1_log2    <- read_delim(file.path(in_dir, "axg_A1_log2.tsv"),    delim = "\t") %>% as.data.frame()
axg_B_log2     <- read_delim(file.path(in_dir, "axg_B_log2.tsv"),     delim = "\t") %>% as.data.frame()
axp_A1_WB_log2 <- read_delim(file.path(in_dir, "axp_A1_WB_log2.tsv"), delim = "\t") %>% as.data.frame()
axp_B_WB_log2  <- read_delim(file.path(in_dir, "axp_B_WB_log2.tsv"),  delim = "\t") %>% as.data.frame()
axi_WB_A_log2  <- read_delim(file.path(in_dir, "axi_WB_A_log2.tsv"),  delim = "\t") %>% as.data.frame()
axi_WB_B1_log2 <- read_delim(file.path(in_dir, "axi_WB_B1_log2.tsv"), delim = "\t") %>% as.data.frame()
axi_PG_A_log2  <- read_delim(file.path(in_dir, "axi_PG_A_log2.tsv"),  delim = "\t") %>% as.data.frame()
axi_PG_B1_log2 <- read_delim(file.path(in_dir, "axi_PG_B1_log2.tsv"), delim = "\t") %>% as.data.frame()

cli_TP_log2 <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts_eagleNGI/cleaned/cli_TP_eagle_gene_counts_cleaned_log2TPM.tsv", delim = "\t") %>% as.data.frame()


# Read list of Clitarchus sex-biased genes --------------------------------

z_legs <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/results_df/DEG_MvF_legs_cli_sexual.tsv")
z_gonads <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/results_df/DEG_MvF_gonads_cli_sexual.tsv")

head(z_legs)
head(z_gonads)

dim(z_legs) #15599    
dim(z_gonads) #17195


# Read one-to-one orthologs across all haps and clitarchus ----------------

# Read single copy orthologs 
raw_ortho_df <- read_delim("/nesi/nobackup/ga02470/collinearity/orthofinder/results/Results_Apr08/Orthogroups/single_copy_orthologs_comparison1.tsv",
                           delim = "\t") %>% as.data.frame()

# Clean ortholog table by removing .t1 suffix and matching column names with count/log2TPM table
ortho_clean <- raw_ortho_df %>%
  dplyr::rename(axg_B = axg_A3_B) %>%
  mutate(across(-Orthogroup, ~stringr::str_remove(.x, "\\.t\\d+$")))

dim(ortho_clean) #8201

# Subset log2TPM table to one-to-one orthologs in SBG categories ----------

# Function to left-join log2TPM df to ortholog IDs
# renaming log2_L/log2_O to <prefix>_log2_L/<prefix>_log2_O.
join_log2 <- function(ortho, log2_df, by_col, prefix) {
  stopifnot(by_col %in% names(ortho))
  
  dups <- log2_df$Geneid[duplicated(log2_df$Geneid)]
  if (length(dups) > 0) {
    stop(prefix, ": duplicate Geneid(s) in log2 table: ",
         paste(unique(dups), collapse = ", "))
  }
  
  n_before <- nrow(ortho)
  join_spec <- setNames("Geneid", by_col)
  
  out <- left_join(
    ortho,
    log2_df[, c("Geneid", "log2_L", "log2_O")],
    by = join_spec
  ) %>%
    rename(
      !!paste0(prefix, "_log2_L") := log2_L,
      !!paste0(prefix, "_log2_O") := log2_O
    )
  
  if (nrow(out) != n_before) {
    stop(prefix, ": row count changed after join (", n_before, " -> ", nrow(out), ")")
  }
  out
}

# Join all log2TPM tables onto the ortholog table
ortho <- ortho_clean

ortho <- join_log2(ortho, axg_A1_log2,    "axg_A1", "axg_A1")
ortho <- join_log2(ortho, axg_B_log2,     "axg_B",  "axg_B")
ortho <- join_log2(ortho, axp_A1_WB_log2, "axp_A1", "axp_A1")
ortho <- join_log2(ortho, axp_B_WB_log2,  "axp_B",  "axp_B")
ortho <- join_log2(ortho, axi_WB_A_log2,  "axi_A",  "axi_WB_A")
ortho <- join_log2(ortho, axi_WB_B1_log2, "axi_B1", "axi_WB_B1")
ortho <- join_log2(ortho, axi_PG_A_log2,  "axi_A",  "axi_PG_A")
ortho <- join_log2(ortho, axi_PG_B1_log2, "axi_B1", "axi_PG_B1")
ortho <- join_log2(ortho, cli_TP_log2,    "cli",    "cli_TP")

dim(ortho) #8201
head(ortho)

#write_tsv(ortho, "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/__sex_bias_partheno/ortholog_log2TPM.tsv")
#ortho <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/sex_bias_partheno/ortholog_log2TPM.tsv", delim = "\t")


# Lineage-specific ortholog log2TPM column groups
lineage_cols <- list(
  axg    = c("axg_A1_log2_L","axg_A1_log2_O","axg_B_log2_L","axg_B_log2_O"),
  axp    = c("axp_A1_log2_L","axp_A1_log2_O","axp_B_log2_L","axp_B_log2_O"),
  axi_WB = c("axi_WB_A_log2_L","axi_WB_A_log2_O","axi_WB_B1_log2_L","axi_WB_B1_log2_O"),
  axi_PG = c("axi_PG_A_log2_L","axi_PG_A_log2_O","axi_PG_B1_log2_L","axi_PG_B1_log2_O")
)

# Build a lineage-specific long df (legs or gonads) with sex_bias attached
# tissue: "L" (legs) or "O" (gonads/ovary)
make_lineage_long <- function(cols, tissue = c("L", "O")) {
  tissue <- match.arg(tissue)
  sbg_df <- if (tissue == "L") z_legs else z_gonads
  suffix <- if (tissue == "L") "_log2_L" else "_log2_O"
  
  # keep only rows complete for THIS lineage's 4 columns (not all 9 populations)
  ortho_lineage <- ortho[complete.cases(ortho[, cols]), ]
  
  ortho_lineage %>%
    left_join(sbg_df[, c("gene_id", "sex_bias")], by = c("cli" = "gene_id")) %>%
    filter(!is.na(sex_bias)) %>%
    select(Orthogroup, sex_bias, all_of(cols[grepl(paste0(suffix, "$"), cols)])) %>%
    pivot_longer(cols = ends_with(suffix), names_to = "genome", values_to = "log2TPM") %>%
    mutate(genome = sub(paste0(suffix, "$"), "", genome),
           sex_bias = factor(sex_bias, levels = c("unbiased", "female-biased", "male-biased")))
}

# Sanity check retention per lineage/tissue before plotting
for (nm in names(lineage_cols)) {
  for (t in c("L", "O")) {
    df <- make_lineage_long(lineage_cols[[nm]], t)
    cat(nm, t, ": n rows =", nrow(df), 
        "| n orthogroups =", n_distinct(df$Orthogroup), "\n")
  }
}


# Head check for each lineage x tissue
lin_tissue_dfs <- list()
for (nm in names(lineage_cols)) {
  for (t in c("L", "O")) {
    key <- paste0(nm, "_", t)
    lin_tissue_dfs[[key]] <- make_lineage_long(lineage_cols[[nm]], t)
  }
}

lapply(lin_tissue_dfs, head)

# and category balance per lineage/tissue
lapply(lin_tissue_dfs, function(df) table(df$sex_bias, df$genome))

# Add cli to the lineage set (uses its own log2TPM, and defines its own sex_bias directly)
lineage_cols$cli <- c("cli_TP_log2_L","cli_TP_log2_O")

# Update factor order: unbiased, male-biased, female-biased
sex_bias_levels <- c("unbiased", "male-biased", "female-biased")

# Combine ALL lineages into one long df per tissue
combine_all_lineages <- function(tissue) {
  bind_rows(lapply(lineage_cols, make_lineage_long, tissue = tissue))
}

legs_all   <- combine_all_lineages("L")
gonads_all <- combine_all_lineages("O")

# lock in genome order so lineages appear in a sensible sequence on the x-axis
genome_order <- c("axg_A1","axg_B","axp_A1","axp_B",
                  "axi_WB_A","axi_WB_B1","axi_PG_A","axi_PG_B1","cli_TP")

legs_all   <- legs_all   %>% mutate(genome = factor(genome, levels = genome_order))
gonads_all <- gonads_all %>% mutate(genome = factor(genome, levels = genome_order))

# One ggbetweenstats plot per sex_bias category: x = genome (lineage), y = log2TPM
plot_bias_across_lineages <- function(df, bias_cat, title) {
  ggbetweenstats(
    data = df %>% filter(sex_bias == bias_cat),
    x = genome, y = log2TPM,
    type = "nonparametric",
    p.adjust.method = "BH",
    title = title,
    pairwise.display = "none"
  )
}

# 6 plots: 3 sex_bias categories x 2 tissues
p_unbiased_legs   <- plot_bias_across_lineages(legs_all,   "unbiased",      "Unbiased genes - Legs")
p_male_legs       <- plot_bias_across_lineages(legs_all,   "male-biased",   "Male-biased genes - Legs")
p_female_legs     <- plot_bias_across_lineages(legs_all,   "female-biased", "Female-biased genes - Legs")

p_unbiased_gonads <- plot_bias_across_lineages(gonads_all, "unbiased",      "Unbiased genes - Gonads")
p_male_gonads     <- plot_bias_across_lineages(gonads_all, "male-biased",   "Male-biased genes - Gonads")
p_female_gonads   <- plot_bias_across_lineages(gonads_all, "female-biased", "Female-biased genes - Gonads")


sex_bias_levels <- c("unbiased", "male-biased", "female-biased")
genome_order <- c("axg_A1","axg_B","axp_A1","axp_B",
                  "axi_WB_A","axi_WB_B1","axi_PG_A","axi_PG_B1","cli_TP")



# OLD STUFF BELOW ---------------------------------------------------------------------

# Subset to orthogroups with TPM in all haps & clitarchus
ortho_complete <- ortho[
  complete.cases(ortho[, c(
    "axg_A1_log2_L",    "axg_A1_log2_O",
    "axg_B_log2_L",     "axg_B_log2_O",
    "axp_A1_log2_L",    "axp_A1_log2_O",
    "axp_B_log2_L",     "axp_B_log2_O",
    "axi_WB_A_log2_L",  "axi_WB_A_log2_O",
    "axi_WB_B1_log2_L", "axi_WB_B1_log2_O",
    "axi_PG_A_log2_L",  "axi_PG_A_log2_O",
    "axi_PG_B1_log2_L", "axi_PG_B1_log2_O",
    "cli_TP_log2_L",    "cli_TP_log2_O",
    "cli_CK_log2_L",    "cli_CK_log2_O"
  )]),
]

dim(ortho_complete) #2,535 orthologs retained with log2TPM values

ortho_axg <- ortho[complete.cases(ortho[, c("axg_A1_log2_L","axg_A1_log2_O",
                                            "axg_B_log2_L","axg_B_log2_O")]), ]
ortho_axp <- ortho[complete.cases(ortho[, c("axp_A1_log2_L","axp_A1_log2_O",
                                            "axp_B_log2_L","axp_B_log2_O")]), ]
ortho_axi_WB <- ortho[complete.cases(ortho[, c("axi_WB_A_log2_L","axi_WB_A_log2_O",
                                               "axi_WB_B1_log2_L","axi_WB_B1_log2_O")]), ]
ortho_axi_PG <- ortho[complete.cases(ortho[, c("axi_PG_A_log2_L","axi_PG_A_log2_O",
                                               "axi_PG_B1_log2_L","axi_PG_B1_log2_O")]), ]


# Subset by SBG

ortho_legs <- left_join(ortho_complete,
                        z_legs[, c("gene_id", "sex_bias")],
                        by = c("cli" = "gene_id")) %>%
  select(Orthogroup, sex_bias,
         axg_A1_log2_L, axg_B_log2_L,
         axp_A1_log2_L, axp_B_log2_L,
         axi_WB_A_log2_L, axi_WB_B1_log2_L,
         axi_PG_A_log2_L, axi_PG_B1_log2_L,
         cli_TP_log2_L, cli_CK_log2_L)

ortho_legs <- ortho_legs[!is.na(ortho_legs$sex_bias), ]

dim(ortho_legs) #2,535
table(ortho_legs$sex_bias)
table(ortho_legs$sex_bias)
#female-biased   male-biased      unbiased 
#9            17          2509



ortho_gonads <- left_join(ortho_complete,
                          z_gonads[, c("gene_id", "sex_bias")],
                          by = c("cli" = "gene_id")) %>%
  select(Orthogroup, sex_bias,
         axg_A1_log2_O, axg_B_log2_O,
         axp_A1_log2_O, axp_B_log2_O,
         axi_WB_A_log2_O, axi_WB_B1_log2_O,
         axi_PG_A_log2_O, axi_PG_B1_log2_O,
         cli_TP_log2_O, cli_CK_log2_O)

ortho_gonads <- ortho_gonads[!is.na(ortho_gonads$sex_bias), ]


dim(ortho_gonads) #2,524
table(ortho_gonads$sex_bias)
#female-biased   male-biased      unbiased 
#401            84          2039 


# Plot global log2TPM per SBG category -------------------------------------------

# Make a long df
legs_long <- ortho_legs %>%
  pivot_longer(cols = ends_with("_log2_L"),
               names_to  = "genome",
               values_to = "log2TPM") %>%
  mutate(genome = sub("_log2_L$", "", genome),
         sex_bias = factor(sex_bias, levels = c("unbiased", "female-biased", "male-biased")))

legs_long$genome <- factor(legs_long$genome)


gonads_long <- ortho_gonads  %>%
  pivot_longer(cols = ends_with("_log2_O"),
               names_to  = "genome",
               values_to = "log2TPM") %>%
  mutate(genome = sub("_log2_O$", "", genome),
         sex_bias = factor(sex_bias, levels = c("unbiased", "female-biased", "male-biased")))

gonads_long$genome <- factor(gonads_long$genome)


# Calculate Median log2TPM
median_legs_log2TPM <- legs_long %>% 
  group_by(sex_bias, genome) %>% 
  summarise(median_log2TPM = median(log2TPM, na.rm = TRUE), .groups = "drop")

median_gonads_log2TPM <- gonads_long %>% 
  group_by(sex_bias, genome) %>% 
  summarise(median_log2TPM = median(log2TPM, na.rm = TRUE), .groups = "drop")


# Plot per tissue

genome_cols <- c(
  "axg_A1"    = "#4C78A8",
  "axg_B"     = "#A6BDD7",
  "axp_A1"    = "#F58518",
  "axp_B"     = "#FFBF79",
  "axi_WB_A"  = "#54A24B",
  "axi_WB_B1" = "#88D27A",
  "axi_PG_A"  = "#2E7D32",
  "axi_PG_B1" = "#66BB6A",
  "cli_TP"    = "#7F7F7F",
  "cli_CK"    = "#B0B0B0"
)


panel_labels <- c(
  "unbiased" = "Unbiased",
  "female-biased" = "Female-biased",
  "male-biased" = "Male-biased"
)

panel_labels <- c(
  "unbiased" = "Unbiased",
  "female-biased" = "Female-biased",
  "male-biased" = "Male-biased"
)

p1 <- ggplot(legs_long, aes(x = genome, y = log2TPM, fill = genome)) +
  geom_boxplot(outlier.size = 0.5, show.legend = FALSE) +
  scale_fill_manual(values = genome_cols, guide = "none") +
  facet_wrap(~ sex_bias, ncol = 3, labeller = as_labeller(panel_labels)) +
  labs(title = "Legs log2TPM by sex-bias category",
       x = NULL, y = "log2(TPM + 0.5)") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.background = element_rect(fill = "grey90")) +
  scale_y_continuous(breaks = seq(0, ceiling(max(legs_long$log2TPM, na.rm = TRUE)), 2))

p1

p2 <- ggplot(gonads_long, aes(x = genome, y = log2TPM, fill = genome)) +
  geom_boxplot(outlier.size = 0.5, show.legend = FALSE) +
  scale_fill_manual(values = genome_cols, guide = "none") +
  facet_wrap(~ sex_bias, ncol = 3, labeller = as_labeller(panel_labels)) +
  labs(title = "Gonads log2TPM by sex-bias category",
       x = NULL, y = "log2(TPM + 0.5)") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.background = element_rect(fill = "grey90")) +
  scale_y_continuous(breaks = seq(0, ceiling(max(gonads_long$log2TPM, na.rm = TRUE)), 2))

p2

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/__sex_bias_partheno/log2TPM_sbg_legs.pdf", plot = p1, width = 10, height = 6)
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/__sex_bias_partheno/log2TPM_sbg_gonads.pdf", plot = p2, width = 10, height = 6)


# Annotate ChrType (X, neo-X, autosome) ---------------------------------------------------------------------

# Annotate Cli and B haps: X, auto
# Annotate A haps: neo-X, auto
# NOTE: ChrType is a property of the haplotype assembly (chromosome ID), not of
# the population, so axi_WB_A and axi_PG_A share the same axi_A_ChrType value,
# and axi_WB_B1 / axi_PG_B1 share axi_B1_ChrType.

ortho_ann <- ortho_complete %>%
  left_join(cli_female_sexual_counts %>% select(Geneid, cli_scaffold = Chr),
            by = c("cli" = "Geneid")) %>%
  mutate(
    # cli & B haps: X or auto
    cli_ChrType    = ifelse(cli_scaffold == "scaffold_2", "X", "Autosomes"),
    axg_B_ChrType  = ifelse(grepl("^chr02_", axg_B),  "X", "Autosomes"),
    axp_B_ChrType  = ifelse(grepl("^chr02_", axp_B),  "X", "Autosomes"),
    axi_B1_ChrType = ifelse(grepl("^chr02_", axi_B1), "X", "Autosomes"),
    
    # A haps: neo-X or auto
    axg_A1_ChrType = ifelse(grepl("^chr02_", axg_A1), "Neo-X", "Autosomes"),
    axp_A1_ChrType = ifelse(grepl("^chr02_", axp_A1), "Neo-X", "Autosomes"),
    axi_A_ChrType  = ifelse(grepl("^chr02_", axi_A),  "Neo-X", "Autosomes")
  )


# Associate ChrType per Orthogroup
chrtype_lookup <- ortho_ann %>%
  select(Orthogroup, ends_with("_ChrType")) %>%
  pivot_longer(-Orthogroup, names_to = "genome_prefix", values_to = "ChrType") %>%
  mutate(genome_prefix = sub("_ChrType$", "", genome_prefix))

# Annotate long log2TPM df with ChrType
# genome_prefix maps axi_WB_A/axi_PG_A -> axi_A and axi_WB_B1/axi_PG_B1 -> axi_B1
# (so both populations pick up the same haplotype-level ChrType), and strips
# the cli_TP/cli_CK suffixes as before.
legs_long_ann <- legs_long %>%
  mutate(genome_prefix = case_when(
    genome %in% c("axi_WB_A", "axi_PG_A")   ~ "axi_A",
    genome %in% c("axi_WB_B1", "axi_PG_B1") ~ "axi_B1",
    TRUE ~ sub("_(TP|CK)$", "", genome)
  )) %>%
  left_join(chrtype_lookup, by = c("Orthogroup", "genome_prefix")) %>%
  select(-genome_prefix) %>%
  mutate(ChrType = factor(ChrType, levels = c("X", "Neo-X", "Autosomes")))

gonads_long_ann <- gonads_long %>%
  mutate(genome_prefix = case_when(
    genome %in% c("axi_WB_A", "axi_PG_A")   ~ "axi_A",
    genome %in% c("axi_WB_B1", "axi_PG_B1") ~ "axi_B1",
    TRUE ~ sub("_(TP|CK)$", "", genome)
  )) %>%
  left_join(chrtype_lookup, by = c("Orthogroup", "genome_prefix")) %>%
  select(-genome_prefix) %>%
  mutate(ChrType = factor(ChrType, levels = c("X", "Neo-X", "Autosomes")))

# Summarize sex-bias per ChrType
legs_summary <- legs_long_ann %>%
  distinct(Orthogroup, sex_bias, genome, ChrType) %>%
  dplyr::count(sex_bias, genome, ChrType) %>%
  arrange(genome, sex_bias, ChrType) %>%
  pivot_wider(names_from  = genome, 
              values_from = n, 
              values_fill = 0) %>%
  arrange(sex_bias, ChrType)

gonads_summary <- gonads_long_ann %>%
  distinct(Orthogroup, sex_bias, genome, ChrType) %>%
  dplyr::count(sex_bias, genome, ChrType) %>%
  arrange(genome, sex_bias, ChrType)%>%
  pivot_wider(names_from  = genome, 
              values_from = n, 
              values_fill = 0) %>%
  arrange(sex_bias, ChrType)

legs_summary
gonads_summary


# Plot log2TPM for SBG by ChrType (X, neoX, autosome) -------------------------------------------------

# Set genome order for plotting: A haps first, then B haps, then cli
genome_order <- c("axg_A1", "axp_A1", "axi_WB_A", "axi_PG_A",
                  "axg_B",  "axp_B",  "axi_WB_B1", "axi_PG_B1",
                  "cli_CK", "cli_TP")

legs_long_ann   <- legs_long_ann   %>% mutate(genome = factor(genome, levels = genome_order))
gonads_long_ann <- gonads_long_ann %>% mutate(genome = factor(genome, levels = genome_order))


chrtype_colours <- c("X"         = "#7B2D8B",
                     "Neo-X"    = "#F4A442",
                     "Autosomes" = "#AAAAAA")
panel_labels <- c(
  "unbiased" = "Unbiased",
  "female-biased" = "Female-biased",
  "male-biased" = "Male-biased"
)



# Plot
plot_chrtype <- function(df, title) {
  ggplot(df, aes(x = genome, y = log2TPM, fill = ChrType)) +
    geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.2, alpha = 0.7) +
    facet_wrap(~ sex_bias, nrow = 1, labeller = as_labeller(panel_labels)) +
    scale_fill_manual(values = chrtype_colours) +
    labs(title = title, x = NULL, y = "log2 TPM") +
    theme_bw() +
    theme(axis.text.x     = element_text(angle = 45, hjust = 1),
          strip.background = element_rect(fill = "grey90"),
          strip.text       = element_text(face = "bold"),
          legend.position  = "right") +
    scale_y_continuous(breaks = seq(0, ceiling(max(df$log2TPM, na.rm = TRUE)), 2))
}

p3 <- plot_chrtype(legs_long_ann, "Legs")
p3

p4 <- plot_chrtype(gonads_long_ann, "Gonads")
p4

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/__sex_bias_partheno/log2TPM_sbg_legs_byChrType.pdf", plot = p3, width = 10, height = 6)
ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/__sex_bias_partheno/log2TPM_sbg_gonads_byChrType.pdf", plot = p4, width = 10, height = 6)



# Annotate ChrType (X, XL, XR, autosome) ---------------------------------------------------------------------

# Annotate Cli and B haps: X, auto
# Annotate A haps: XL, XR, auto

ortho_ann2 <- ortho_complete %>%
  left_join(cli_female_sexual_counts %>% select(Geneid, cli_scaffold = Chr),
            by = c("cli" = "Geneid")) %>%
  mutate(
    # cli & B haps: X or auto
    cli_ChrType    = ifelse(cli_scaffold == "scaffold_2", "X", "Autosomes"),
    axg_B_ChrType  = ifelse(grepl("^chr02_", axg_B),  "X", "Autosomes"),
    axp_B_ChrType  = ifelse(grepl("^chr02_", axp_B),  "X", "Autosomes"),
    axi_B1_ChrType = ifelse(grepl("^chr02_", axi_B1), "X", "Autosomes"),
    
    # A haps: XL, XR, or auto
    across(c(axg_A1, axp_A1, axi_A),
           ~ case_when(
             grepl("^chr02_", .x) & cli_scaffold == "scaffold_2" ~ "XL",
             grepl("^chr02_", .x) & cli_scaffold %in% c("scaffold_11", "scaffold_13", "scaffold_17") ~ "XR",
             TRUE ~ "Autosomes"),
           .names = "{.col}_ChrType")
  ) %>%
  # duplicate the shared ChrType onto every population-specific genome label
  # actually used in legs_long/gonads_long$genome — no translation step needed downstream
  mutate(
    axi_WB_A_ChrType  = axi_A_ChrType,
    axi_PG_A_ChrType  = axi_A_ChrType,
    axi_WB_B1_ChrType = axi_B1_ChrType,
    axi_PG_B1_ChrType = axi_B1_ChrType,
    cli_TP_ChrType    = cli_ChrType,
    cli_CK_ChrType    = cli_ChrType
  ) %>%
  select(-axi_A_ChrType, -axi_B1_ChrType, -cli_ChrType)  # drop the now-redundant shared names

# Annotate long log2TPM df with ChrType
legs_long_ann2 <- legs_long %>%
  mutate(genome_prefix = case_when(
    genome %in% c("axi_WB_A", "axi_PG_A")   ~ "axi_A",
    genome %in% c("axi_WB_B1", "axi_PG_B1") ~ "axi_B1",
    TRUE ~ sub("_(TP|CK)$", "", genome)
  )) %>%
  left_join(chrtype_lookup2, by = c("Orthogroup", "genome_prefix")) %>%
  select(-genome_prefix) %>%
  mutate(ChrType = factor(ChrType, levels = c("X", "XL", "XR", "Autosomes")))

gonads_long_ann2 <- gonads_long %>%
  mutate(genome_prefix = case_when(
    genome %in% c("axi_WB_A", "axi_PG_A")   ~ "axi_A",
    genome %in% c("axi_WB_B1", "axi_PG_B1") ~ "axi_B1",
    TRUE ~ sub("_(TP|CK)$", "", genome)
  )) %>%
  left_join(chrtype_lookup2, by = c("Orthogroup", "genome_prefix")) %>%
  select(-genome_prefix) %>%
  mutate(ChrType = factor(ChrType, levels = c("X", "XL", "XR", "Autosomes")))

# Summarize sex-bias per ChrType
legs_summary2 <- legs_long_ann2 %>%
  distinct(Orthogroup, sex_bias, genome, ChrType) %>%
  dplyr::count(sex_bias, genome, ChrType) %>%
  arrange(genome, sex_bias, ChrType) %>%
  pivot_wider(names_from  = genome,
              values_from = n,
              values_fill = 0) %>%
  arrange(sex_bias, ChrType)

gonads_summary2 <- gonads_long_ann2 %>%
  distinct(Orthogroup, sex_bias, genome, ChrType) %>%
  dplyr::count(sex_bias, genome, ChrType) %>%
  arrange(genome, sex_bias, ChrType) %>%
  pivot_wider(names_from  = genome,
              values_from = n,
              values_fill = 0) %>%
  arrange(sex_bias, ChrType)


# Plot log2TPM for SBG by ChrType (X, XL, XR, autosome) -------------------------------------------------

genome_order <- c("axg_A1", "axp_A1", "axi_WB_A", "axi_PG_A",
                  "axg_B",  "axp_B",  "axi_WB_B1", "axi_PG_B1",
                  "cli_CK", "cli_TP")

legs_long_ann2   <- legs_long_ann2   %>% mutate(genome = factor(genome, levels = genome_order))
gonads_long_ann2 <- gonads_long_ann2 %>% mutate(genome = factor(genome, levels = genome_order))


chrtype_colours <- c("X"         = "#7B2D8B",
                     "XL"        = "#1a78c2",
                     "XR"        = "#e03a2f",
                     "Autosomes" = "#AAAAAA")
panel_labels <- c(
  "unbiased" = "Unbiased",
  "female-biased" = "Female-biased",
  "male-biased" = "Male-biased"
)


# Plot
plot_chrtype2 <- function(df, title) {
  ggplot(df, aes(x = genome, y = log2TPM, fill = ChrType)) +
    geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.2, alpha = 0.7) +
    facet_wrap(~ sex_bias, nrow = 1, labeller = as_labeller(panel_labels)) +
    scale_fill_manual(values = chrtype_colours) +
    labs(title = title, x = NULL, y = "log2 TPM") +
    theme_bw() +
    theme(axis.text.x     = element_text(angle = 45, hjust = 1),
          strip.background = element_rect(fill = "grey90"),
          strip.text       = element_text(face = "bold"),
          legend.position  = "right") +
    scale_y_continuous(breaks = seq(0, ceiling(max(df$log2TPM, na.rm = TRUE)), 2))
}

p5 <- plot_chrtype2(legs_long_ann2, "Legs")
p5

p6 <- plot_chrtype2(gonads_long_ann2, "Gonads")
p6

ggsave("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/sex_bias_partheno/log2TPM_sbg_gonads_byChrType_2.pdf", plot = p6, width = 12, height = 8)


# Subset count df to orthologs ---------------------------------------------------

# Subset count matrix to single population
colnames(axi_A_counts) #WB pop
colnames(axg_A1_counts) #AB pop
colnames(axp_A1_counts) 
colnames(axx_A1_counts) 

# Subset axp to MK population
mk_cols_A1 <- grep("AXP.*MK", colnames(axp_A1_counts), value = TRUE)
mk_cols_B <- grep("AXP.*MK", colnames(axp_B_counts), value = TRUE)

axp_A1_counts <- axp_A1_counts %>%
  select(Geneid, Chr, Start, End, Strand, Length, all_of(mk_cols_A1))

axp_B_counts <- axp_B_counts %>%
  select(Geneid, Chr, Start, End, Strand, Length, all_of(mk_cols_B))

colnames(axp_A1_counts)
colnames(axp_B_counts)

# Subset axx to TA population
ta_cols_A1 <- grep("AXX.*TA", colnames(axx_A1_counts), value = TRUE)
ta_cols_A3 <- grep("AXX.*TA", colnames(axx_A3_counts), value = TRUE)

axx_A1_counts <- axx_A1_counts %>%
  select(Geneid, Chr, Start, End, Strand, Length, all_of(ta_cols_A1))

axx_A3_counts <- axx_A3_counts %>%
  select(Geneid, Chr, Start, End, Strand, Length, all_of(ta_cols_A3))

colnames(axx_A1_counts)
colnames(axx_A3_counts)


# Subset each counts df to orthologs

axg_A1_counts_ortho <- axg_A1_counts %>% 
  inner_join(ortho_clean %>% select(Orthogroup, Geneid = axg_A1), by = "Geneid") %>% 
  select(-Geneid, -Chr, -Start, -End, -Strand, -Length) %>% 
  column_to_rownames("Orthogroup")

axg_B_counts_ortho <- axg_B_counts %>%
  inner_join(ortho_clean %>% select(Orthogroup, Geneid = axg_B), by = "Geneid") %>%
  select(-Geneid, -Chr, -Start, -End, -Strand, -Length) %>%
  column_to_rownames("Orthogroup")

axp_A1_counts_ortho <- axp_A1_counts %>%
  inner_join(ortho_clean %>% select(Orthogroup, Geneid = axp_A1), by = "Geneid") %>%
  select(-Geneid, -Chr, -Start, -End, -Strand, -Length) %>%
  column_to_rownames("Orthogroup")

axp_B_counts_ortho <- axp_B_counts %>%
  inner_join(ortho_clean %>% select(Orthogroup, Geneid = axp_B), by = "Geneid") %>%
  select(-Geneid, -Chr, -Start, -End, -Strand, -Length) %>%
  column_to_rownames("Orthogroup")

axi_A_counts_ortho <- axi_A_counts %>%
  inner_join(ortho_clean %>% select(Orthogroup, Geneid = axi_A), by = "Geneid") %>%
  select(-Geneid, -Chr, -Start, -End, -Strand, -Length) %>%
  column_to_rownames("Orthogroup")

axi_B1_counts_ortho <- axi_B1_counts %>%
  inner_join(ortho_clean %>% select(Orthogroup, Geneid = axi_B1), by = "Geneid") %>%
  select(-Geneid, -Chr, -Start, -End, -Strand, -Length) %>%
  column_to_rownames("Orthogroup")

axx_A1_counts_ortho <- axx_A1_counts %>%
  inner_join(ortho_clean %>% select(Orthogroup, Geneid = axx_A1), by = "Geneid") %>%
  select(-Geneid, -Chr, -Start, -End, -Strand, -Length) %>%
  column_to_rownames("Orthogroup")

axx_A3_counts_ortho <- axx_A3_counts %>%
  inner_join(ortho_clean %>% select(Orthogroup, Geneid = axx_A3), by = "Geneid") %>%
  select(-Geneid, -Chr, -Start, -End, -Strand, -Length) %>%
  column_to_rownames("Orthogroup")

cli_partheno_counts_ortho <- cli_partheno_counts %>%
  inner_join(ortho_clean %>% select(Orthogroup, Geneid = cli), by = "Geneid") %>%
  select(-Geneid, -Chr, -Start, -End, -Strand, -Length) %>%
  column_to_rownames("Orthogroup")

cli_sexual_counts_ortho <- cli_female_sexual_counts %>%
  inner_join(ortho_clean %>% select(Orthogroup, Geneid = cli), by = "Geneid") %>%
  select(-Geneid, -Chr, -Start, -End, -Strand, -Length) %>%
  column_to_rownames("Orthogroup")

# Keep orthologs present in all count matrices
shared_ogs <- Reduce(intersect, list(
  rownames(axg_A1_counts_ortho),
  rownames(axg_B_counts_ortho),
  rownames(axp_A1_counts_ortho),
  rownames(axp_B_counts_ortho),
  rownames(axi_A_counts_ortho),
  rownames(axi_B1_counts_ortho),
  rownames(axx_A1_counts_ortho),
  rownames(axx_A3_counts_ortho),
  rownames(cli_partheno_counts_ortho),
  rownames(cli_sexual_counts_ortho)
))

cat("Orthogroups retained after inner join:", length(shared_ogs), "\n") # 7,041

axg_A1_counts_ortho <- axg_A1_counts_ortho[shared_ogs, ]
axg_B_counts_ortho <- axg_B_counts_ortho[shared_ogs, ]
axp_A1_counts_ortho <- axp_A1_counts_ortho[shared_ogs, ]
axp_B_counts_ortho <- axp_B_counts_ortho[shared_ogs, ]
axi_A_counts_ortho <- axi_A_counts_ortho[shared_ogs, ]
axi_B1_counts_ortho <- axi_B1_counts_ortho[shared_ogs, ]
axx_A1_counts_ortho <- axx_A1_counts_ortho[shared_ogs, ]
axx_A3_counts_ortho <- axx_A3_counts_ortho[shared_ogs, ]
cli_partheno_counts_ortho <- cli_partheno_counts_ortho[shared_ogs, ]
cli_sexual_counts_ortho <- cli_sexual_counts_ortho[shared_ogs, ]

# Map orthologs to SBG dfs
z_legs_og <- z_legs %>%
  inner_join(ortho_clean %>% select(Orthogroup, gene_id = cli), by = "gene_id") %>%
  filter(Orthogroup %in% shared_ogs)

z_gonads_og <- z_gonads %>%
  inner_join(ortho_clean %>% select(Orthogroup, gene_id = cli), by = "gene_id") %>%
  filter(Orthogroup %in% shared_ogs)

cat("z_legs OGs after mapping:", nrow(z_legs_og), "\n") #5320
cat("z_gonads OGs after mapping:", nrow(z_gonads_og), "\n") #5435

# Get orthologs shared across counts and SBG dfs
shared_final_ogs <- Reduce(intersect, list(
  shared_ogs,
  z_legs_og$Orthogroup,
  z_gonads_og$Orthogroup
))

length(shared_final_ogs) # 4,821 orthologs shared with SBG classification

axg_A1_counts_ortho <- axg_A1_counts_ortho[shared_final_ogs, ]
axg_B_counts_ortho <- axg_B_counts_ortho[shared_final_ogs, ]
axp_A1_counts_ortho <- axp_A1_counts_ortho[shared_final_ogs, ]
axp_B_counts_ortho <- axp_B_counts_ortho[shared_final_ogs, ]
axi_A_counts_ortho <- axi_A_counts_ortho[shared_final_ogs, ]
axi_B1_counts_ortho <- axi_B1_counts_ortho[shared_final_ogs, ]
axx_A1_counts_ortho  <- axx_A1_counts_ortho[shared_final_ogs, ]
axx_A3_counts_ortho <- axx_A3_counts_ortho[shared_final_ogs, ]
cli_partheno_counts_ortho <- cli_partheno_counts_ortho[shared_final_ogs, ]
cli_sexual_counts_ortho <- cli_sexual_counts_ortho[shared_final_ogs, ]


# Sanity check

table(z_gonads_og$sex_bias)
##female-biased   male-biased      unbiased 
##798           457          3566

table(z_legs_og$sex_bias)
##female-biased   male-biased      unbiased 
##33           119          4669


# DESeq2 ------------------------------------------------------------------

# Make colData
make_coldata <- function(counts_ortho, repro_mode){
  data.frame(
    sample = colnames(counts_ortho),
    tissue = ifelse(grepl("-L-", colnames(counts_ortho)), "legs", "ovaries"),
    repro_mode = repro_mode
  ) %>% column_to_rownames("sample")
}

coldata_axg_A1  <- make_coldata(axg_A1_counts_ortho,  "obligate_partheno")
coldata_axg_B   <- make_coldata(axg_B_counts_ortho,   "obligate_partheno")
coldata_axp_A1  <- make_coldata(axp_A1_counts_ortho,  "obligate_partheno")
coldata_axp_B   <- make_coldata(axp_B_counts_ortho,   "obligate_partheno")
coldata_axi_A   <- make_coldata(axi_A_counts_ortho,   "obligate_partheno")
coldata_axi_B1  <- make_coldata(axi_B1_counts_ortho,  "obligate_partheno")
coldata_axx_A1  <- make_coldata(axx_A1_counts_ortho,  "obligate_partheno")
coldata_axx_A3  <- make_coldata(axx_A3_counts_ortho,  "obligate_partheno")
coldata_cli_par <- make_coldata(cli_partheno_counts_ortho, "geographic_partheno")
coldata_cli_sex <- make_coldata(cli_sexual_counts_ortho,   "sexual")


# Function to filter genes present in majority of the reps per tissue/lineage
## (i.e., at least three libraries for four replicates, and two libraries for three replicates)

filter_genes_majority <- function(counts, par_cols, sex_cols) {
  
  min_reps <- function(n) ifelse(n >= 4, 3, 2)
  
  keep <- rowSums(counts[, par_cols] > 1) >= min_reps(length(par_cols)) &
    rowSums(counts[, sex_cols] > 1) >= min_reps(length(sex_cols))
  
  counts[keep, ]
}

# axg_B vs cli_sex 



#TO DOOOOOO------------------

## combine counts and colData
combined_cts <- cbind(axg_B_counts_ortho, cli_sexual_counts_ortho) 
combined_cd <- bind_rows(coldata_axg_B, coldata_cli_sex)
combined_cd <- combined_cd[colnames(combined_cts), ]

## define groups
par_cols <- rownames(combined_cd)[combined_cd$repro_mode == "obligate_partheno"]
sex_cols <- rownames(combined_cd)[combined_cd$repro_mode == "sexual"]

# filter genes present in majority of reps
filtered_cts <- filter_genes_majority(combined_cts, par_cols, sex_cols)

cat("Before:", nrow(combined_cts), "\n") #4821
cat("After:", nrow(filtered_cts), "\n") #4585

dds <- DESeqDataSetFromMatrix(countData = filtered_cts,
                                     colData = combined_cd,
                                     design = ~ repro_mode)

# Set reference as sexual
dds$repro_mode <- relevel(dds$repro_mode, ref = "sexual")

dds <- DESeq(dds)

# QC: PCA
vsd <- vst(dds, blind = FALSE)
plotPCA(vsd, intgroup = "repro_mode")


# Get base mean expression of male and female samples
bm <- sapply(levels(dds$repro_mode), function(lvl) {
  rowMeans(counts(dds, normalized = TRUE)[, dds$repro_mode == lvl])
})

colnames(bm) <- levels(dds$repro_mode)

# Results with log2FC threshold (padj<0.05)
res_axg_B <- results(dds, alpha = 0.05, contrast = c("repro_mode", "obligate_partheno", "sexual")) %>%
  as.data.frame() %>%
  rownames_to_column("Orthogroup")

summary(res_axg_B)

# Combine results with bm 
res_axg_B <- cbind(res_axg_B, bm)

# Adjust for pvalue==1 (zero variance) to ensure genes are not treated as false-positives
res_axg_B$padj[!is.na(res_axg_B$pvalue) & res_axg_B$pvalue == 1] <- 1

summary(res_axg_B)
























