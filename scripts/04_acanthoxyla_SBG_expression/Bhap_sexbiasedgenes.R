library(tidyverse)
library(DESeq2)
library(ggstatsplot)


# B haplotypes vs CLI -- sex-biased gene expression --------------------------

# Compares each partheno B haplotype (axg_B, axp_B, axi_WB_B1, axi_PG_B1) to
# CLI (sexual outgroup), run three times over progressively more conservative
# ortholog sets:
#   ogset1_pairwise      - OGs shared between THAT lineage's B hap and CLI only
#   ogset2_common_B_cli  - OGs common across ALL B haps + CLI
#   ogset3_common_AB_cli - OGs common across ALL A haps + ALL B haps + CLI
# Ortholog table is built directly from raw OrthoFinder output (no
# pre-made SCO file needed).

OUT_DIR <- "/nesi/nobackup/ga02470/sex_chromosome/partheno_sbg_expression/B_vs_Cli"
dir.create(file.path(OUT_DIR, "ortho_tables"), showWarnings = FALSE, recursive = TRUE)

# 1. Load count matrices -----------------------------------------------------

# Sexual Clitarchus hookeri females (outgroup)
cli_female_sexual_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts_eagleNGI/cleaned/cleaned_counts/cli_female_sexual_gene_counts_cleaned.tsv",
                                       delim = "\t") %>% as.data.frame()

# Cli male-vs-female sex-bias classification (produced by DEG_MvF_cli_sexual.R)
z_legs   <- read_tsv("/nesi/nobackup/ga02470/sex_chromosome/cli_sbg_expression/results_df/DEG_MvF_legs_cli_sexual.tsv")
z_gonads <- read_tsv("/nesi/nobackup/ga02470/sex_chromosome/cli_sbg_expression/results_df/DEG_MvF_gonads_cli_sexual.tsv")

# Folder to load EAGLE-VCF counts
COUNT_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts"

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

# B haplotype counts (the comparison group)
axg_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axg_B_eagleVCF_gene_counts.txt"))
axp_B_vcf_counts     <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_B_eagleVCF_gene_counts.txt"))
axi_WB_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_WB_B1_eagleVCF_gene_counts.txt"))
axi_PG_B1_vcf_counts <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_PG_B1_eagleVCF_gene_counts.txt"))

# A haplotype counts -- needed ONLY to compute the ogset3 common-OG list,
# not used in any DESeq2 comparison here
axg_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axg_A1_eagleVCF_gene_counts.txt"))
axp_A1_vcf_counts    <- clean_one_file_vcf(file.path(COUNT_DIR, "axp_A1_eagleVCF_gene_counts.txt"))
axi_WB_A_vcf_counts  <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_WB_A_eagleVCF_gene_counts.txt"))
axi_PG_A_vcf_counts  <- clean_one_file_vcf(file.path(COUNT_DIR, "axi_PG_A_eagleVCF_gene_counts.txt"))

# Restrict AXP to WB population only
axp_B_vcf_counts  <- axp_B_vcf_counts  %>% select(Geneid, Chr, Start, End, Strand, Length, matches("^AXP-WB-"))
axp_A1_vcf_counts <- axp_A1_vcf_counts %>% select(Geneid, Chr, Start, End, Strand, Length, matches("^AXP-WB-"))


# 2. Load OG counts ---------------------------------------------------------------

# OG directory
ORTHO_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups"

# Gene counts per hap from Orthofinder
gene_counts <- read_delim(file.path(ORTHO_DIR, "Orthogroups.GeneCount.tsv"),
                          delim = "\t", col_types = cols()) %>% as.data.frame()

colnames(gene_counts) <- str_remove(colnames(gene_counts), "_AGcombined.*$")
gene_counts <- gene_counts %>%
  dplyr::rename(cli = cli_superscf, axg_B = axg_A3_B)

## ogset1: pairwise single copy in just that B hap + Cli (per lineage) ----
ogset1_axg_B  <- gene_counts %>% filter(axg_B  == 1, cli == 1) %>% pull(Orthogroup)
ogset1_axp_B  <- gene_counts %>% filter(axp_B  == 1, cli == 1) %>% pull(Orthogroup)
ogset1_axi_B1 <- gene_counts %>% filter(axi_B1 == 1, cli == 1) %>% pull(Orthogroup)

cat("ogset1 pairwise OGs - axg_B x cli:",  length(ogset1_axg_B),  "\n") #14,992
cat("ogset1 pairwise OGs - axp_B x cli:",  length(ogset1_axp_B),  "\n") #15,151
cat("ogset1 pairwise OGs - axi_B1 x cli:", length(ogset1_axi_B1), "\n") #15,220

## ogset2: single copy across all 3 B haps + Cli ----
ogset2_common_B_cli <- gene_counts %>%
  filter(axg_B == 1, axp_B == 1, axi_B1 == 1, cli == 1) %>%
  pull(Orthogroup)
cat("ogset2 common B haps + cli OGs:", length(ogset2_common_B_cli), "\n") #12690

## ogset3: single copy across all A haps + all B haps + Cli ----
ogset3_common_AB_cli <- gene_counts %>%
  filter(axg_A1 == 1, axg_B == 1,
         axp_A1 == 1, axp_B == 1,
         axi_A  == 1, axi_B1 == 1,
         cli    == 1) %>%
  pull(Orthogroup)
cat("ogset3 common A+B haps + cli OGs:", length(ogset3_common_AB_cli), "\n") #9935


# 3. Pull gene IDs for the three OG sets from the full Orthogroups table -------

# Read table linking OGs with geneIDs per hap
orthogroups_full <- read_delim(file.path(ORTHO_DIR, "Orthogroups.tsv"),
                               delim = "\t", col_types = cols()) %>% as.data.frame()

colnames(orthogroups_full) <- str_remove(colnames(orthogroups_full), "_AGcombined.*$")

# cleaning the table (removing .t1 suffix from gene IDs and renaming axg column)
orthogroups_full <- orthogroups_full %>%
  dplyr::rename(cli = cli_superscf, axg_B = axg_A3_B) %>%
  mutate(across(-Orthogroup, ~stringr::str_remove(.x, "\\.t\\d+$")))

# extracting geneIDs per hap
ortho_ogset1_axg_B  <- orthogroups_full %>% filter(Orthogroup %in% ogset1_axg_B)
ortho_ogset1_axp_B  <- orthogroups_full %>% filter(Orthogroup %in% ogset1_axp_B)
ortho_ogset1_axi_B1 <- orthogroups_full %>% filter(Orthogroup %in% ogset1_axi_B1)

ortho_ogset2 <- orthogroups_full %>% filter(Orthogroup %in% ogset2_common_B_cli)
ortho_ogset3 <- orthogroups_full %>% filter(Orthogroup %in% ogset3_common_AB_cli)

cat("ortho_ogset1_axg_B:",  nrow(ortho_ogset1_axg_B),  "rows\n")
cat("ortho_ogset1_axp_B:",  nrow(ortho_ogset1_axp_B),  "rows\n")
cat("ortho_ogset1_axi_B1:", nrow(ortho_ogset1_axi_B1), "rows\n")
cat("ortho_ogset2:", nrow(ortho_ogset2), "rows\n")
cat("ortho_ogset3:", nrow(ortho_ogset3), "rows\n")

# Save ogset2 orthogroup table ----
# list columns (if any) are collapsed to "g1, g2" so the file is plain text
ortho_ogset2_out <- ortho_ogset2 %>%
  mutate(across(where(is.list), ~ sapply(.x, paste, collapse = ", ")))

write_tsv(ortho_ogset2_out,
          "/nesi/nobackup/ga02470/sex_chromosome/partheno_sbg_expression/B_vs_Cli/ogset2_common_B_cli/ortho_ogset2.tsv")


# DISCONTINUED 4. Remove the non-reciprocal monophyly gene set in all five ortholog tables --------------------

og_remove <- readLines("/nesi/nobackup/ga02470/gene_trees/rephasing_HEB_OGgenes/OGs_to_remove_from_DESeq2.txt")
og_remove <- og_remove[og_remove != ""]
cat("OGs flagged non-monophyletic:", length(og_remove), "\n") #998

ortho_ogset1_axg_B  <- ortho_ogset1_axg_B  %>% filter(!Orthogroup %in% og_remove)
ortho_ogset1_axp_B  <- ortho_ogset1_axp_B  %>% filter(!Orthogroup %in% og_remove)
ortho_ogset1_axi_B1 <- ortho_ogset1_axi_B1 %>% filter(!Orthogroup %in% og_remove)
ortho_ogset2        <- ortho_ogset2        %>% filter(!Orthogroup %in% og_remove)
ortho_ogset3        <- ortho_ogset3        %>% filter(!Orthogroup %in% og_remove)

cat("ortho_ogset1_axg_B (post filter):",  nrow(ortho_ogset1_axg_B),  "\n") #14007
cat("ortho_ogset1_axp_B (post filter):",  nrow(ortho_ogset1_axp_B),  "\n") #14166
cat("ortho_ogset1_axi_B1 (post filter):", nrow(ortho_ogset1_axi_B1), "\n") #14235
cat("ortho_ogset2 (post filter):", nrow(ortho_ogset2), "\n") #11705
cat("ortho_ogset3 (post filter):", nrow(ortho_ogset3), "\n") #8950


# 5. Subset raw counts to orthologs, enforcing common OGs actually present -----

subset_to_ortho <- function(counts_df, ortho_df, ortho_col) {
  meta_cols   <- intersect(c("Chr","Start","End","Strand","Length"), colnames(counts_df))
  sample_cols <- setdiff(colnames(counts_df), c("Geneid", meta_cols))
  counts_df %>%
    inner_join(ortho_df %>% select(Orthogroup, Geneid = all_of(ortho_col)), by = "Geneid") %>%
    select(Orthogroup, all_of(sample_cols)) %>%
    column_to_rownames("Orthogroup")
}

# Subsets a list of raw count data frames against their matching ortho columns,
# then intersects the resulting rownames across ALL of them and trims every
# table down to that common set -- an inner_join per file can drop different
# rows per table even when they came from the same ortho table (annotation
# mismatches, unlocalized scaffolds), so this guarantees the final tables
# actually share the same OGs, not just started from the same ortho table.
build_common_ortho_set <- function(counts_list, ortho_df, ortho_cols) {
  subsetted <- map2(counts_list, ortho_cols, ~subset_to_ortho(.x, ortho_df, .y))
  shared_ogs <- Reduce(intersect, map(subsetted, rownames))
  map(subsetted, ~.x[shared_ogs, , drop = FALSE])
}

## ogset1: pairwise -- each B hap intersected with cli separately ----
ogset1_axg_B_tabs <- build_common_ortho_set(
  list(axg_B = axg_B_vcf_counts, cli = cli_female_sexual_counts),
  ortho_ogset1_axg_B, c(axg_B = "axg_B", cli = "cli")
)
axg_B_counts_ogset1     <- ogset1_axg_B_tabs$axg_B
cli_counts_ogset1_axg_B <- ogset1_axg_B_tabs$cli

ogset1_axp_B_tabs <- build_common_ortho_set(
  list(axp_B = axp_B_vcf_counts, cli = cli_female_sexual_counts),
  ortho_ogset1_axp_B, c(axp_B = "axp_B", cli = "cli")
)
axp_B_counts_ogset1     <- ogset1_axp_B_tabs$axp_B
cli_counts_ogset1_axp_B <- ogset1_axp_B_tabs$cli

ogset1_axi_B1_tabs <- build_common_ortho_set(
  list(axi_WB_B1 = axi_WB_B1_vcf_counts, axi_PG_B1 = axi_PG_B1_vcf_counts, cli = cli_female_sexual_counts),
  ortho_ogset1_axi_B1, c(axi_WB_B1 = "axi_B1", axi_PG_B1 = "axi_B1", cli = "cli")
)
axi_WB_B1_counts_ogset1  <- ogset1_axi_B1_tabs$axi_WB_B1
axi_PG_B1_counts_ogset1  <- ogset1_axi_B1_tabs$axi_PG_B1
cli_counts_ogset1_axi_B1 <- ogset1_axi_B1_tabs$cli

cat("ogset1 shared OGs - axg_B:",  nrow(axg_B_counts_ogset1),     "\n") #12693
cat("ogset1 shared OGs - axp_B:",  nrow(axp_B_counts_ogset1),     "\n") #14155 
cat("ogset1 shared OGs - axi_B1:", nrow(axi_WB_B1_counts_ogset1), "\n") #14167 


## ogset2: common across all 3 B haps + cli ----
ogset2_tabs <- build_common_ortho_set(
  list(axg_B = axg_B_vcf_counts, axp_B = axp_B_vcf_counts,
       axi_WB_B1 = axi_WB_B1_vcf_counts, axi_PG_B1 = axi_PG_B1_vcf_counts,
       cli = cli_female_sexual_counts),
  ortho_ogset2,
  c(axg_B = "axg_B", axp_B = "axp_B", axi_WB_B1 = "axi_B1", axi_PG_B1 = "axi_B1", cli = "cli")
)
axg_B_counts_ogset2     <- ogset2_tabs$axg_B
axp_B_counts_ogset2     <- ogset2_tabs$axp_B
axi_WB_B1_counts_ogset2 <- ogset2_tabs$axi_WB_B1
axi_PG_B1_counts_ogset2 <- ogset2_tabs$axi_PG_B1
cli_counts_ogset2       <- ogset2_tabs$cli
cat("ogset2 shared OGs:", nrow(axg_B_counts_ogset2), "\n") #10752 

## ogset3: common across all 3 B haps + cli (ortho table already required A haps too) ----
ogset3_tabs <- build_common_ortho_set(
  list(axg_B = axg_B_vcf_counts, axp_B = axp_B_vcf_counts,
       axi_WB_B1 = axi_WB_B1_vcf_counts, axi_PG_B1 = axi_PG_B1_vcf_counts,
       cli = cli_female_sexual_counts),
  ortho_ogset3,
  c(axg_B = "axg_B", axp_B = "axp_B", axi_WB_B1 = "axi_B1", axi_PG_B1 = "axi_B1", cli = "cli")
)
axg_B_counts_ogset3     <- ogset3_tabs$axg_B
axp_B_counts_ogset3     <- ogset3_tabs$axp_B
axi_WB_B1_counts_ogset3 <- ogset3_tabs$axi_WB_B1
axi_PG_B1_counts_ogset3 <- ogset3_tabs$axi_PG_B1
cli_counts_ogset3       <- ogset3_tabs$cli
cat("ogset3 shared OGs:", nrow(axg_B_counts_ogset3), "\n") #8638 


## Save the ortho-subsetted count tables so they can be reloaded later ----
saveRDS(ogset1_axg_B_tabs,  file.path(OUT_DIR, "ortho_tables", "ogset1_axg_B_counts.rds"))
saveRDS(ogset1_axp_B_tabs,  file.path(OUT_DIR, "ortho_tables", "ogset1_axp_B_counts.rds"))
saveRDS(ogset1_axi_B1_tabs, file.path(OUT_DIR, "ortho_tables", "ogset1_axi_B1_counts.rds"))
saveRDS(ogset2_tabs,        file.path(OUT_DIR, "ortho_tables", "ogset2_counts.rds"))
saveRDS(ogset3_tabs,        file.path(OUT_DIR, "ortho_tables", "ogset3_counts.rds"))


# 6. colData -------------------------------------------------------------------

make_coldata <- function(counts_ortho, repro_mode) {
  data.frame(
    sample     = colnames(counts_ortho),
    tissue     = ifelse(grepl("-L-", colnames(counts_ortho)), "legs", "ovaries"),
    repro_mode = repro_mode
  ) %>% column_to_rownames("sample")
}

## ogset1: pairwise -- colData per lineage x its own cli table ----
coldata_axg_B_ogset1     <- make_coldata(axg_B_counts_ogset1,     "obligate_partheno")
coldata_cli_ogset1_axg_B <- make_coldata(cli_counts_ogset1_axg_B, "sexual")

coldata_axp_B_ogset1     <- make_coldata(axp_B_counts_ogset1,     "obligate_partheno")
coldata_cli_ogset1_axp_B <- make_coldata(cli_counts_ogset1_axp_B, "sexual")

coldata_axi_WB_B1_ogset1 <- make_coldata(axi_WB_B1_counts_ogset1, "obligate_partheno")
coldata_axi_PG_B1_ogset1 <- make_coldata(axi_PG_B1_counts_ogset1, "obligate_partheno")
coldata_cli_ogset1_axi_B1 <- make_coldata(cli_counts_ogset1_axi_B1, "sexual")

## ogset2: shared cli table across all lineages ----
coldata_axg_B_ogset2     <- make_coldata(axg_B_counts_ogset2,     "obligate_partheno")
coldata_axp_B_ogset2     <- make_coldata(axp_B_counts_ogset2,     "obligate_partheno")
coldata_axi_WB_B1_ogset2 <- make_coldata(axi_WB_B1_counts_ogset2, "obligate_partheno")
coldata_axi_PG_B1_ogset2 <- make_coldata(axi_PG_B1_counts_ogset2, "obligate_partheno")
coldata_cli_ogset2       <- make_coldata(cli_counts_ogset2,       "sexual")

## ogset3: shared cli table across all lineages ----
coldata_axg_B_ogset3     <- make_coldata(axg_B_counts_ogset3,     "obligate_partheno")
coldata_axp_B_ogset3     <- make_coldata(axp_B_counts_ogset3,     "obligate_partheno")
coldata_axi_WB_B1_ogset3 <- make_coldata(axi_WB_B1_counts_ogset3, "obligate_partheno")
coldata_axi_PG_B1_ogset3 <- make_coldata(axi_PG_B1_counts_ogset3, "obligate_partheno")
coldata_cli_ogset3       <- make_coldata(cli_counts_ogset3,       "sexual")


## Save the colData tables alongside the count tables ----
saveRDS(
  list(axg_B = coldata_axg_B_ogset1, cli_axg_B = coldata_cli_ogset1_axg_B,
       axp_B = coldata_axp_B_ogset1, cli_axp_B = coldata_cli_ogset1_axp_B,
       axi_WB_B1 = coldata_axi_WB_B1_ogset1, axi_PG_B1 = coldata_axi_PG_B1_ogset1,
       cli_axi_B1 = coldata_cli_ogset1_axi_B1),
  file.path(OUT_DIR, "ortho_tables", "ogset1_coldata.rds")
)
saveRDS(
  list(axg_B = coldata_axg_B_ogset2, axp_B = coldata_axp_B_ogset2,
       axi_WB_B1 = coldata_axi_WB_B1_ogset2, axi_PG_B1 = coldata_axi_PG_B1_ogset2,
       cli = coldata_cli_ogset2),
  file.path(OUT_DIR, "ortho_tables", "ogset2_coldata.rds")
)
saveRDS(
  list(axg_B = coldata_axg_B_ogset3, axp_B = coldata_axp_B_ogset3,
       axi_WB_B1 = coldata_axi_WB_B1_ogset3, axi_PG_B1 = coldata_axi_PG_B1_ogset3,
       cli = coldata_cli_ogset3),
  file.path(OUT_DIR, "ortho_tables", "ogset3_coldata.rds")
)


# 7. Output folders --------------------------------------------------------------

OUT_DIR <- "/nesi/nobackup/ga02470/sex_chromosome/partheno_sbg_expression/B_vs_Cli/"
og_set_names <- c("ogset1_pairwise", "ogset2_common_B_cli", "ogset3_common_AB_cli")

for (og in og_set_names) {
  dir.create(file.path(OUT_DIR, og, "results"), showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(OUT_DIR, og, "plots"),   showWarnings = FALSE, recursive = TRUE)
}


# 8. Attach Cli sex-bias category ------------------------------------------------

attach_sex_bias <- function(res_df, ortho_df) {
  sbg_lookup <- bind_rows(
    z_legs   %>% mutate(tissue = "legs"),
    z_gonads %>% mutate(tissue = "ovaries")
  ) %>% select(gene_id, sex_bias, tissue)
  
  res_df %>%
    left_join(ortho_df %>% select(Orthogroup, cli), by = "Orthogroup") %>%
    left_join(sbg_lookup, by = c("cli" = "gene_id", "tissue")) %>%
    filter(!is.na(sex_bias), !is.na(log2FoldChange)) %>%
    mutate(sex_bias = factor(sex_bias, levels = c("unbiased","male-biased","female-biased")))
}


# 9. ChrType annotation (X vs Autosomes) ----------------------------------------

# Cli's X is scaffold_2; partheno lineages use a "chr02_" gene-ID prefix.
# Builds a long (Orthogroup, lineage, ChrType) lookup from whichever B-hap
# columns are present in the ortho table passed in -- handles ogset1's
# per-lineage tables (only one B column) as well as ogset2/3's shared table
# (all three B columns).
build_chrtype_lookup <- function(ortho_df) {
  
  ann <- ortho_df %>%
    left_join(cli_female_sexual_counts %>% select(Geneid, cli_scaffold = Chr), by = c("cli" = "Geneid")) %>%
    mutate(cli_ChrType = ifelse(cli_scaffold == "scaffold_2", "X", "Autosomes"))
  
  b_cols <- intersect(c("axg_B", "axp_B", "axi_B1"), colnames(ortho_df))
  
  for (col in b_cols) {
    ann[[paste0(col, "_ChrType")]] <- ifelse(grepl("^chr02_", ann[[col]]), "X", "Autosomes")
  }
  
  if ("axi_B1_ChrType" %in% colnames(ann)) {
    ann$axi_WB_B1_ChrType <- ann$axi_B1_ChrType
    ann$axi_PG_B1_ChrType <- ann$axi_B1_ChrType
  }
  
  ann %>%
    select(Orthogroup, ends_with("_ChrType"), -any_of("cli_ChrType")) %>%
    pivot_longer(-Orthogroup, names_to = "lineage", values_to = "ChrType") %>%
    mutate(lineage = sub("_ChrType$", "", lineage)) %>%
    filter(lineage != "axi_B1")   # keep only the WB/PG-labelled duplicates, drop the raw axi_B1 column
}

chrtype_lookup_ogset1_axg_B  <- build_chrtype_lookup(ortho_ogset1_axg_B)
chrtype_lookup_ogset1_axp_B  <- build_chrtype_lookup(ortho_ogset1_axp_B)
chrtype_lookup_ogset1_axi_B1 <- build_chrtype_lookup(ortho_ogset1_axi_B1)
chrtype_lookup_ogset2        <- build_chrtype_lookup(ortho_ogset2)
chrtype_lookup_ogset3        <- build_chrtype_lookup(ortho_ogset3)


# 10. ChrType annotation (X vs Autosomes) -- via bed files, not gene-ID prefix ---

# Some gene IDs are homology-named (e.g. "bacillus_rna-...") with no
# scaffold/chr prefix at all, so chromosome type must come from a proper
# gene ID -> chromosome mapping (the .cds.bed files), not parsed from the
# gene ID string itself.

BED_DIR_CLI  <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/cli"
BED_DIR_HAPS <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs"

build_chrtype_from_bed <- function(bed_path, x_pattern) {
  bed <- read_delim(bed_path, delim = "\t",
                    col_names = c("chrom","start","end","gene_id","score","strand"),
                    col_types = cols())
  bed %>%
    mutate(gene_id = str_remove(gene_id, "\\.t\\d+$"),
           ChrType = ifelse(grepl(x_pattern, chrom), "X", "Autosomes")) %>%
    distinct(gene_id, .keep_all = TRUE) %>%
    select(gene_id, ChrType)
}

chrtype_cli    <- build_chrtype_from_bed(file.path(BED_DIR_CLI,  "cli_superscf_AGcombined.cds.bed"),  "^scaffold_2$")
chrtype_axg_B  <- build_chrtype_from_bed(file.path(BED_DIR_HAPS, "axg_B_AGcombined_NoUnloc.cds.bed"), "^chr02_")
chrtype_axp_B  <- build_chrtype_from_bed(file.path(BED_DIR_HAPS, "axp_B_AGcombined_NoUnloc.cds.bed"), "^chr02_")
chrtype_axi_B1 <- build_chrtype_from_bed(file.path(BED_DIR_HAPS, "axi_B1_AGcombined_NoUnloc.cds.bed"), "^chr02_")

# Function to lookup chromosomes associated with gene IDs
build_chrtype_lookup <- function(ortho_df) {
  
  lineage_map <- list(axg_B = chrtype_axg_B, axp_B = chrtype_axp_B, axi_B1 = chrtype_axi_B1)
  b_cols <- intersect(names(lineage_map), colnames(ortho_df))
  
  long_list <- map(b_cols, function(col) {
    ortho_df %>%
      select(Orthogroup, gene_id = all_of(col)) %>%
      left_join(lineage_map[[col]], by = "gene_id") %>%
      transmute(Orthogroup, lineage = col, ChrType)
  })
  
  out <- bind_rows(long_list)
  
  if ("axi_B1" %in% b_cols) {
    axi_dup <- out %>% filter(lineage == "axi_B1")
    out <- bind_rows(
      out %>% filter(lineage != "axi_B1"),
      axi_dup %>% mutate(lineage = "axi_WB_B1"),
      axi_dup %>% mutate(lineage = "axi_PG_B1")
    )
  }
  
  out %>% filter(!is.na(ChrType))
}

chrtype_lookup_ogset1_axg_B  <- build_chrtype_lookup(ortho_ogset1_axg_B)
chrtype_lookup_ogset1_axp_B  <- build_chrtype_lookup(ortho_ogset1_axp_B)
chrtype_lookup_ogset1_axi_B1 <- build_chrtype_lookup(ortho_ogset1_axi_B1)
chrtype_lookup_ogset2        <- build_chrtype_lookup(ortho_ogset2)
chrtype_lookup_ogset3        <- build_chrtype_lookup(ortho_ogset3)


# 10. DESeq2: B vs Cli per lineage x tissue -------------------------------------

# Filtering DESeq2 inputs for min 10 counts in min samples per group
filter_genes_majority <- function(counts, par_cols, cli_cols) {
  smallestGroupSize <- min(length(par_cols), length(cli_cols))
  keep <- rowSums(counts[, c(par_cols, cli_cols)] >= 10) >= smallestGroupSize
  counts[keep, ]
}

# partheno_counts/coldata and cli_counts/coldata must already share the same
# rownames (OGs) -- guaranteed by build_common_ortho_set() in Step 5

# NOTE: to run the filter above, put filter = TRUE or FALSE
run_deseq_vs_cli <- function(partheno_counts, partheno_coldata, cli_counts, cli_coldata,
                             tissue_name, lineage_label, filter_counts = TRUE) {
  
  par_samples <- rownames(partheno_coldata)[partheno_coldata$tissue == tissue_name]
  cli_samples <- rownames(cli_coldata)[cli_coldata$tissue == tissue_name]
  
  combined_cts <- cbind(
    partheno_counts[, par_samples, drop = FALSE],
    cli_counts[, cli_samples, drop = FALSE]
  )
  combined_cd <- bind_rows(
    partheno_coldata[par_samples, , drop = FALSE],
    cli_coldata[cli_samples, , drop = FALSE]
  )
  combined_cd <- combined_cd[colnames(combined_cts), ]
  
  if (filter_counts) {
    filtered_cts <- filter_genes_majority(combined_cts, par_samples, cli_samples)
  } else {
    filtered_cts <- combined_cts
  }
  cat(lineage_label, tissue_name, "- genes before/after filter:",
      nrow(combined_cts), "->", nrow(filtered_cts), "\n")
  
  filtered_cts <- as.matrix(filtered_cts)
  storage.mode(filtered_cts) <- "integer"
  
  dds <- DESeqDataSetFromMatrix(countData = filtered_cts, colData = combined_cd, design = ~ repro_mode)
  dds$repro_mode <- relevel(dds$repro_mode, ref = "sexual")
  dds <- DESeq(dds)
  
  bmab <- sapply(levels(dds$repro_mode), function(lvl)
    rowMeans(counts(dds, normalized = TRUE)[, dds$repro_mode == lvl]))
  bmab <- bmab[rownames(dds), ]
  colnames(bmab) <- paste0("mean_norm_", colnames(bmab))
  
  res <- results(dds, alpha = 0.05, contrast = c("repro_mode", "obligate_partheno", "sexual")) %>%
    as.data.frame() %>%
    cbind(bmab, .) %>%
    rownames_to_column("Orthogroup") %>%
    mutate(lineage = lineage_label, tissue = tissue_name)
  
  res$padj[!is.na(res$pvalue) & res$pvalue == 1] <- 1
  res
}



# 11. DESeq2 on ogset1 (pairwise) -----------------------------------------------------

out_results_1 <- file.path(OUT_DIR, "ogset1_pairwise", "results")

res_ogset1_list <- list(
  run_deseq_vs_cli(axg_B_counts_ogset1, coldata_axg_B_ogset1, cli_counts_ogset1_axg_B, coldata_cli_ogset1_axg_B, "legs",    "axg_B"),
  run_deseq_vs_cli(axg_B_counts_ogset1, coldata_axg_B_ogset1, cli_counts_ogset1_axg_B, coldata_cli_ogset1_axg_B, "ovaries", "axg_B"),
  run_deseq_vs_cli(axp_B_counts_ogset1, coldata_axp_B_ogset1, cli_counts_ogset1_axp_B, coldata_cli_ogset1_axp_B, "legs",    "axp_B"),
  run_deseq_vs_cli(axp_B_counts_ogset1, coldata_axp_B_ogset1, cli_counts_ogset1_axp_B, coldata_cli_ogset1_axp_B, "ovaries", "axp_B"),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset1, coldata_axi_WB_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "legs",    "axi_WB_B1"),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset1, coldata_axi_WB_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "ovaries", "axi_WB_B1"),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset1, coldata_axi_PG_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "legs",    "axi_PG_B1"),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset1, coldata_axi_PG_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "ovaries", "axi_PG_B1")
)


# each lineage came from a different ortho table (ortho_ogset1_axg_B etc.), so
# sex-bias/ChrType must be attached per lineage before combining, not after
res_ogset1_sb <- list(
  attach_sex_bias(bind_rows(res_ogset1_list[1:2]), ortho_ogset1_axg_B)  %>% left_join(chrtype_lookup_ogset1_axg_B,  by = c("Orthogroup","lineage")),
  attach_sex_bias(bind_rows(res_ogset1_list[3:4]), ortho_ogset1_axp_B)  %>% left_join(chrtype_lookup_ogset1_axp_B,  by = c("Orthogroup","lineage")),
  attach_sex_bias(bind_rows(res_ogset1_list[5:8]), ortho_ogset1_axi_B1) %>% left_join(chrtype_lookup_ogset1_axi_B1, by = c("Orthogroup","lineage"))
) %>% bind_rows() %>% filter(!is.na(ChrType))

saveRDS(res_ogset1_sb, file.path(out_results_1, "res_ogset1_sb_chr.rds"))
write.csv(res_ogset1_sb, file.path(out_results_1, "res_ogset1_sb_chr.csv"), row.names = FALSE)

res_ogset1_sb %>% dplyr::count(lineage, tissue, sex_bias, ChrType)


# 11b. DESeq2 on ogset1 (pairwise) -- no min10 count filter --------------------

# NOTE: same as Step 11 but with filter_counts = FALSE, to test whether the min10 count filter changes the result

out_results_1_nf <- file.path(OUT_DIR, "ogset1_pairwise", "results_nofilter")
dir.create(out_results_1_nf, showWarnings = FALSE, recursive = TRUE)

res_ogset1_list_nf <- list(
  run_deseq_vs_cli(axg_B_counts_ogset1, coldata_axg_B_ogset1, cli_counts_ogset1_axg_B, coldata_cli_ogset1_axg_B, "legs",    "axg_B", filter_counts = FALSE),
  run_deseq_vs_cli(axg_B_counts_ogset1, coldata_axg_B_ogset1, cli_counts_ogset1_axg_B, coldata_cli_ogset1_axg_B, "ovaries", "axg_B", filter_counts = FALSE),
  run_deseq_vs_cli(axp_B_counts_ogset1, coldata_axp_B_ogset1, cli_counts_ogset1_axp_B, coldata_cli_ogset1_axp_B, "legs",    "axp_B", filter_counts = FALSE),
  run_deseq_vs_cli(axp_B_counts_ogset1, coldata_axp_B_ogset1, cli_counts_ogset1_axp_B, coldata_cli_ogset1_axp_B, "ovaries", "axp_B", filter_counts = FALSE),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset1, coldata_axi_WB_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "legs",    "axi_WB_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset1, coldata_axi_WB_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "ovaries", "axi_WB_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset1, coldata_axi_PG_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "legs",    "axi_PG_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset1, coldata_axi_PG_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "ovaries", "axi_PG_B1", filter_counts = FALSE)
)

# attach sex-bias/ChrType per lineage (different ortho table per lineage)
res_ogset1_sb_nf <- list(
  attach_sex_bias(bind_rows(res_ogset1_list_nf[1:2]), ortho_ogset1_axg_B)  %>% left_join(chrtype_lookup_ogset1_axg_B,  by = c("Orthogroup","lineage")),
  attach_sex_bias(bind_rows(res_ogset1_list_nf[3:4]), ortho_ogset1_axp_B)  %>% left_join(chrtype_lookup_ogset1_axp_B,  by = c("Orthogroup","lineage")),
  attach_sex_bias(bind_rows(res_ogset1_list_nf[5:8]), ortho_ogset1_axi_B1) %>% left_join(chrtype_lookup_ogset1_axi_B1, by = c("Orthogroup","lineage"))
) %>% bind_rows() %>% filter(!is.na(ChrType))

saveRDS(res_ogset1_sb_nf, file.path(out_results_1_nf, "res_ogset1_sb_chr_nofilter.rds"))
write.csv(res_ogset1_sb_nf, file.path(out_results_1_nf, "res_ogset1_sb_chr_nofilter.csv"), row.names = FALSE)

res_ogset1_sb_nf %>% dplyr::count(lineage, tissue, sex_bias, ChrType)


# 12. Run ogset2 (common B haps + Cli) -------------------------------------------

out_results_2 <- file.path(OUT_DIR, "ogset2_common_B_cli", "results")

res_ogset2_list <- list(
  run_deseq_vs_cli(axg_B_counts_ogset2,     coldata_axg_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axg_B"),
  run_deseq_vs_cli(axg_B_counts_ogset2,     coldata_axg_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axg_B"),
  run_deseq_vs_cli(axp_B_counts_ogset2,     coldata_axp_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axp_B"),
  run_deseq_vs_cli(axp_B_counts_ogset2,     coldata_axp_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axp_B"),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset2, coldata_axi_WB_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axi_WB_B1"),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset2, coldata_axi_WB_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axi_WB_B1"),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset2, coldata_axi_PG_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axi_PG_B1"),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset2, coldata_axi_PG_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axi_PG_B1")
)
res_ogset2_all <- bind_rows(res_ogset2_list)

# all lineages share one ortho table here, so sex-bias/ChrType attach once
res_ogset2_sb <- attach_sex_bias(res_ogset2_all, ortho_ogset2) %>%
  left_join(chrtype_lookup_ogset2, by = c("Orthogroup", "lineage")) %>%
  filter(!is.na(ChrType))

saveRDS(res_ogset2_sb, file.path(out_results_2, "res_ogset2_sb_chr.rds"))
write.csv(res_ogset2_sb, file.path(out_results_2, "res_ogset2_sb_chr.csv"), row.names = FALSE)

res_ogset2_sb %>% dplyr::count(lineage, tissue, sex_bias, ChrType)


# 12b. DESeq2 on ogset2 (common B haps + Cli) -- no min10 count filter ---------

out_results_2_nf <- file.path(OUT_DIR, "ogset2_common_B_cli", "results_nofilter")
dir.create(out_results_2_nf, showWarnings = FALSE, recursive = TRUE)

res_ogset2_list_nf <- list(
  run_deseq_vs_cli(axg_B_counts_ogset2,     coldata_axg_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axg_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axg_B_counts_ogset2,     coldata_axg_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axg_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axp_B_counts_ogset2,     coldata_axp_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axp_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axp_B_counts_ogset2,     coldata_axp_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axp_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset2, coldata_axi_WB_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axi_WB_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset2, coldata_axi_WB_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axi_WB_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset2, coldata_axi_PG_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axi_PG_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset2, coldata_axi_PG_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axi_PG_B1", filter_counts = FALSE)
)

res_ogset2_all_nf <- bind_rows(res_ogset2_list_nf)

# one shared ortho table, so attach once
res_ogset2_sb_nf <- attach_sex_bias(res_ogset2_all_nf, ortho_ogset2) %>%
  left_join(chrtype_lookup_ogset2, by = c("Orthogroup", "lineage")) %>%
  filter(!is.na(ChrType))

saveRDS(res_ogset2_sb_nf, file.path(out_results_2_nf, "res_ogset2_sb_chr_nofilter.rds"))
write.csv(res_ogset2_sb_nf, file.path(out_results_2_nf, "res_ogset2_sb_chr_nofilter.csv"), row.names = FALSE)

res_ogset2_sb_nf %>% dplyr::count(lineage, tissue, sex_bias, ChrType)


# 12c. Compare filtered vs unfiltered gene numbers, with Cli baseline --------

## Cli baseline: genes per tissue x sex-bias x ChrType (from Cli MvF results) ----
cli_baseline <- bind_rows(
  z_legs   %>% mutate(tissue = "legs"),
  z_gonads %>% mutate(tissue = "ovaries")
) %>%
  mutate(gene_id = str_remove(gene_id, "\\.t\\d+$")) %>%
  left_join(chrtype_cli, by = "gene_id") %>%
  filter(!is.na(ChrType)) %>%
  dplyr::count(tissue, sex_bias, ChrType, name = "n_cli_results")

cli_baseline

## ogset1 ----
ogset1_compare <- full_join(
  res_ogset1_sb    %>% dplyr::count(lineage, tissue, sex_bias, ChrType, name = "n_filtered"),
  res_ogset1_sb_nf %>% dplyr::count(lineage, tissue, sex_bias, ChrType, name = "n_nofilter"),
  by = c("lineage", "tissue", "sex_bias", "ChrType")
) %>%
  mutate(sex_bias = as.character(sex_bias)) %>%
  left_join(cli_baseline, by = c("tissue", "sex_bias", "ChrType")) %>%
  mutate(n_gained         = n_nofilter - n_filtered,
         pct_cli_filtered = round(100 * n_filtered / n_cli_results, 1),
         pct_cli_nofilter = round(100 * n_nofilter / n_cli_results, 1)) %>%
  arrange(lineage, tissue, ChrType, sex_bias)
ogset1_compare

## ogset2 ----
ogset2_compare <- full_join(
  res_ogset2_sb    %>% dplyr::count(lineage, tissue, sex_bias, ChrType, name = "n_filtered"),
  res_ogset2_sb_nf %>% dplyr::count(lineage, tissue, sex_bias, ChrType, name = "n_nofilter"),
  by = c("lineage", "tissue", "sex_bias", "ChrType")
) %>%
  mutate(sex_bias = as.character(sex_bias)) %>%
  left_join(cli_baseline, by = c("tissue", "sex_bias", "ChrType")) %>%
  mutate(n_gained         = n_nofilter - n_filtered,
         pct_cli_filtered = round(100 * n_filtered / n_cli_results, 1),
         pct_cli_nofilter = round(100 * n_nofilter / n_cli_results, 1)) %>%
  arrange(lineage, tissue, ChrType, sex_bias)
ogset2_compare

## Save ----
write.csv(cli_baseline,   file.path(OUT_DIR, "cli_baseline_sexbias_counts.csv"), row.names = FALSE)
write.csv(ogset1_compare, file.path(out_results_1_nf, "ogset1_filter_vs_nofilter_counts.csv"), row.names = FALSE)
write.csv(ogset2_compare, file.path(out_results_2_nf, "ogset2_filter_vs_nofilter_counts.csv"), row.names = FALSE)



# Cli X-linked MBG: presence in B hap annotation and counts ----------------

## 1. Cli male-biased genes on X (gonads only) ----
cli_mbg_X <- z_gonads %>%
  mutate(tissue = "gonads") %>%
  filter(sex_bias == "male-biased") %>%
  mutate(cli_gene = str_remove(gene_id, "\\.t\\d+$")) %>%
  inner_join(chrtype_cli, by = c("cli_gene" = "gene_id")) %>%
  filter(ChrType == "X") %>%
  select(tissue, cli_gene) %>%
  mutate(cli_in_counts = cli_gene %in% cli_female_sexual_counts$Geneid)

nrow(cli_mbg_X)


## 2. Long OG table: one row per OG x hap x gene (multi-copy cells split) ----
og_long <- read_delim(file.path(ORTHO_DIR, "Orthogroups.tsv"), delim = "\t", col_types = cols()) %>% as.data.frame()
colnames(og_long) <- str_remove(colnames(og_long), "_AGcombined.*$")

og_long <- og_long %>%
  dplyr::rename(cli = cli_superscf, axg_B = axg_A3_B) %>%
  select(Orthogroup, cli, axg_B, axp_B, axi_B1) %>%
  pivot_longer(-Orthogroup, names_to = "hap", values_to = "gene_id") %>%
  filter(!is.na(gene_id)) %>%
  separate_rows(gene_id, sep = ",\\s*") %>%
  mutate(gene_id = str_remove(gene_id, "\\.t\\d+$"))


## 3. Assign OGs to Cli MBG_X ----
mbg_X_og <- cli_mbg_X %>%
  left_join(og_long %>% filter(hap == "cli") %>% select(Orthogroup, cli_gene = gene_id),
            by = "cli_gene")

# Cli MBG_X not in any OG
mbg_X_og %>% filter(is.na(Orthogroup))


## 4. Pull B hap gene IDs for those OGs ----
mbg_X_B <- mbg_X_og %>%
  filter(!is.na(Orthogroup)) %>%
  left_join(og_long %>% filter(hap != "cli") %>% dplyr::rename(B_gene = gene_id),
            by = "Orthogroup", relationship = "many-to-many")


## 5. Annotation lookup (NoUnloc bed) per B hap ----
chrtype_B_all <- bind_rows(
  chrtype_axg_B  %>% mutate(hap = "axg_B"),
  chrtype_axp_B  %>% mutate(hap = "axp_B"),
  chrtype_axi_B1 %>% mutate(hap = "axi_B1")
) %>%
  dplyr::rename(B_gene = gene_id, B_ChrType = ChrType)


## 6. Counts lookup per lineage (axi_B1 split into WB/PG) ----
hap_to_lineage <- tibble(
  hap     = c("axg_B", "axp_B", "axi_B1",    "axi_B1"),
  lineage = c("axg_B", "axp_B", "axi_WB_B1", "axi_PG_B1")
)

counts_ids <- bind_rows(
  tibble(lineage = "axg_B",     B_gene = axg_B_vcf_counts$Geneid),
  tibble(lineage = "axp_B",     B_gene = axp_B_vcf_counts$Geneid),
  tibble(lineage = "axi_WB_B1", B_gene = axi_WB_B1_vcf_counts$Geneid),
  tibble(lineage = "axi_PG_B1", B_gene = axi_PG_B1_vcf_counts$Geneid)
) %>%
  mutate(in_counts = TRUE)

## 7. Combine checks (long table) ----
mbg_X_check <- mbg_X_B %>%
  left_join(chrtype_B_all, by = c("hap", "B_gene")) %>%
  left_join(hap_to_lineage, by = "hap", relationship = "many-to-many") %>%
  left_join(counts_ids, by = c("lineage", "B_gene")) %>%
  mutate(
    in_annotation = !is.na(B_ChrType),
    in_counts     = !is.na(in_counts),
    status = case_when(
      !in_annotation ~ "not_annotated",
      !in_counts     ~ "annotated_no_counts",
      TRUE           ~ paste0("OK_", B_ChrType)
    )
  )

## 8. Wide summary: one row per Cli gene x OG, columns per lineage ----
mbg_X_summary <- mbg_X_check %>%
  group_by(tissue, cli_gene, cli_in_counts, Orthogroup, lineage) %>%
  summarise(B_genes = paste(B_gene, collapse = ", "),
            status  = paste(unique(status), collapse = ", "),
            .groups = "drop") %>%
  pivot_wider(names_from = lineage, values_from = c(B_genes, status))

mbg_X_summary

# Quick tally per lineage
mbg_X_check %>% dplyr::count(tissue, lineage, status)

## 9. Save ----
write.csv(mbg_X_summary, file.path(OUT_DIR, "cli_MBG_X_B_hap_presence.csv"), row.names = FALSE)




# 13. Run ogset3 (common A+B haps + Cli) -----------------------------------------

out_results_3 <- file.path(OUT_DIR, "ogset3_common_AB_cli", "results")

res_ogset3_list <- list(
  run_deseq_vs_cli(axg_B_counts_ogset3,     coldata_axg_B_ogset3,     cli_counts_ogset3, coldata_cli_ogset3, "legs",    "axg_B"),
  run_deseq_vs_cli(axg_B_counts_ogset3,     coldata_axg_B_ogset3,     cli_counts_ogset3, coldata_cli_ogset3, "ovaries", "axg_B"),
  run_deseq_vs_cli(axp_B_counts_ogset3,     coldata_axp_B_ogset3,     cli_counts_ogset3, coldata_cli_ogset3, "legs",    "axp_B"),
  run_deseq_vs_cli(axp_B_counts_ogset3,     coldata_axp_B_ogset3,     cli_counts_ogset3, coldata_cli_ogset3, "ovaries", "axp_B"),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset3, coldata_axi_WB_B1_ogset3, cli_counts_ogset3, coldata_cli_ogset3, "legs",    "axi_WB_B1"),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset3, coldata_axi_WB_B1_ogset3, cli_counts_ogset3, coldata_cli_ogset3, "ovaries", "axi_WB_B1"),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset3, coldata_axi_PG_B1_ogset3, cli_counts_ogset3, coldata_cli_ogset3, "legs",    "axi_PG_B1"),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset3, coldata_axi_PG_B1_ogset3, cli_counts_ogset3, coldata_cli_ogset3, "ovaries", "axi_PG_B1")
)
res_ogset3_all <- bind_rows(res_ogset3_list)

res_ogset3_sb <- attach_sex_bias(res_ogset3_all, ortho_ogset3) %>%
  left_join(chrtype_lookup_ogset3, by = c("Orthogroup", "lineage")) %>%
  filter(!is.na(ChrType))

saveRDS(res_ogset3_sb, file.path(out_results_3, "res_ogset3_sb_chr.rds"))
write.csv(res_ogset3_sb, file.path(out_results_3, "res_ogset3_sb_chr.csv"), row.names = FALSE)

res_ogset3_sb %>% dplyr::count(lineage, tissue, sex_bias, ChrType)



# 14. Plots: log2FC by sex-bias category per ortholog set -----------------------

sex_bias_order <- c("unbiased", "male-biased", "female-biased")
lineage_order  <- c("axg_B", "axp_B", "axi_WB_B1", "axi_PG_B1")

plot_lineage_sexbias <- function(df, lineage_name, tissue_name, title, ylab = "log2FC (parthenogen_B vs Cli)") {
  ggbetweenstats(
    data = df %>% filter(lineage == lineage_name, tissue == tissue_name),
    x = sex_bias, y = log2FoldChange, type = "nonparametric", p.adjust.method = "BH",
    title = title, ylab = ylab
  )
}

plot_bias_across_lineages <- function(df, bias_cat, tissue_name, title, ylab = "log2FC (parthenogen_B vs Cli)") {
  ggbetweenstats(
    data = df %>% filter(sex_bias == bias_cat, tissue == tissue_name),
    x = lineage, y = log2FoldChange, type = "nonparametric", p.adjust.method = "BH",
    title = title, ylab = ylab
  )
}

# Generates and saves both plot types (per lineage x tissue, and across
# lineages per sex-bias x tissue) for one ortholog-set result table
make_ogset_plots <- function(df, out_plots_dir, og_set_label) {
  
  df <- df %>% mutate(lineage = factor(lineage, levels = intersect(lineage_order, unique(lineage))),
                      sex_bias = factor(sex_bias, levels = sex_bias_order))
  
  ## per lineage x tissue ----
  for (lin in levels(df$lineage)) for (tis in c("legs", "ovaries")) {
    p <- plot_lineage_sexbias(df, lin, tis, paste(og_set_label, lin, tis))
    ggsave(file.path(out_plots_dir, paste0("sexbias_", lin, "_", tis, ".pdf")), p, width = 10, height = 7, dpi = 300)
  }
  
  ## across lineages, per sex-bias x tissue (only if >1 lineage present) ----
  if (nlevels(df$lineage) > 1) {
    for (bias in sex_bias_order) for (tis in c("legs", "ovaries")) {
      p <- plot_bias_across_lineages(df, bias, tis, paste0(og_set_label, " - ", str_to_title(bias), " - ", tis))
      ggsave(file.path(out_plots_dir, paste0("acrossLineages_", gsub("-", "", bias), "_", tis, ".pdf")),
             p, width = 10, height = 7, dpi = 300)
    }
  }
}

make_ogset_plots(res_ogset1_sb, file.path(OUT_DIR, "ogset1_pairwise", "plots"),      "ogset1")
make_ogset_plots(res_ogset2_sb, file.path(OUT_DIR, "ogset2_common_B_cli", "plots"),  "ogset2")
make_ogset_plots(res_ogset3_sb, file.path(OUT_DIR, "ogset3_common_AB_cli", "plots"), "ogset3")


# 11b-13b. Rerun ogset1/2/3 with filter_counts = FALSE ---------------------------

# NOTE: Trying it below without the min10 count filter to see if it makes a difference to the result

## ogset1 (pairwise) ----
res_ogset1_list_nf <- list(
  run_deseq_vs_cli(axg_B_counts_ogset1, coldata_axg_B_ogset1, cli_counts_ogset1_axg_B, coldata_cli_ogset1_axg_B, "legs",    "axg_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axg_B_counts_ogset1, coldata_axg_B_ogset1, cli_counts_ogset1_axg_B, coldata_cli_ogset1_axg_B, "ovaries", "axg_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axp_B_counts_ogset1, coldata_axp_B_ogset1, cli_counts_ogset1_axp_B, coldata_cli_ogset1_axp_B, "legs",    "axp_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axp_B_counts_ogset1, coldata_axp_B_ogset1, cli_counts_ogset1_axp_B, coldata_cli_ogset1_axp_B, "ovaries", "axp_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset1, coldata_axi_WB_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "legs",    "axi_WB_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset1, coldata_axi_WB_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "ovaries", "axi_WB_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset1, coldata_axi_PG_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "legs",    "axi_PG_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset1, coldata_axi_PG_B1_ogset1, cli_counts_ogset1_axi_B1, coldata_cli_ogset1_axi_B1, "ovaries", "axi_PG_B1", filter_counts = FALSE)
)
res_ogset1_sb_nf <- list(
  attach_sex_bias(bind_rows(res_ogset1_list_nf[1:2]), ortho_ogset1_axg_B)  %>% left_join(chrtype_lookup_ogset1_axg_B,  by = c("Orthogroup","lineage")),
  attach_sex_bias(bind_rows(res_ogset1_list_nf[3:4]), ortho_ogset1_axp_B)  %>% left_join(chrtype_lookup_ogset1_axp_B,  by = c("Orthogroup","lineage")),
  attach_sex_bias(bind_rows(res_ogset1_list_nf[5:8]), ortho_ogset1_axi_B1) %>% left_join(chrtype_lookup_ogset1_axi_B1, by = c("Orthogroup","lineage"))
) %>% bind_rows() %>% filter(!is.na(ChrType))

## ogset2 (common B haps + Cli) ----
res_ogset2_list_nf <- list(
  run_deseq_vs_cli(axg_B_counts_ogset2,     coldata_axg_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axg_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axg_B_counts_ogset2,     coldata_axg_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axg_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axp_B_counts_ogset2,     coldata_axp_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axp_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axp_B_counts_ogset2,     coldata_axp_B_ogset2,     cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axp_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset2, coldata_axi_WB_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axi_WB_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset2, coldata_axi_WB_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axi_WB_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset2, coldata_axi_PG_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "legs",    "axi_PG_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset2, coldata_axi_PG_B1_ogset2, cli_counts_ogset2, coldata_cli_ogset2, "ovaries", "axi_PG_B1", filter_counts = FALSE)
)
res_ogset2_sb_nf <- attach_sex_bias(bind_rows(res_ogset2_list_nf), ortho_ogset2) %>%
  left_join(chrtype_lookup_ogset2, by = c("Orthogroup", "lineage")) %>%
  filter(!is.na(ChrType))

## ogset3 (common A+B haps + Cli) ----
res_ogset3_list_nf <- list(
  run_deseq_vs_cli(axg_B_counts_ogset3,     coldata_axg_B_ogset3,     cli_counts_ogset3, coldata_cli_ogset3, "legs",    "axg_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axg_B_counts_ogset3,     coldata_axg_B_ogset3,     cli_counts_ogset3, coldata_cli_ogset3, "ovaries", "axg_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axp_B_counts_ogset3,     coldata_axp_B_ogset3,     cli_counts_ogset3, coldata_cli_ogset3, "legs",    "axp_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axp_B_counts_ogset3,     coldata_axp_B_ogset3,     cli_counts_ogset3, coldata_cli_ogset3, "ovaries", "axp_B",     filter_counts = FALSE),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset3, coldata_axi_WB_B1_ogset3, cli_counts_ogset3, coldata_cli_ogset3, "legs",    "axi_WB_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_WB_B1_counts_ogset3, coldata_axi_WB_B1_ogset3, cli_counts_ogset3, coldata_cli_ogset3, "ovaries", "axi_WB_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset3, coldata_axi_PG_B1_ogset3, cli_counts_ogset3, coldata_cli_ogset3, "legs",    "axi_PG_B1", filter_counts = FALSE),
  run_deseq_vs_cli(axi_PG_B1_counts_ogset3, coldata_axi_PG_B1_ogset3, cli_counts_ogset3, coldata_cli_ogset3, "ovaries", "axi_PG_B1", filter_counts = FALSE)
)
res_ogset3_sb_nf <- attach_sex_bias(bind_rows(res_ogset3_list_nf), ortho_ogset3) %>%
  left_join(chrtype_lookup_ogset3, by = c("Orthogroup", "lineage")) %>%
  filter(!is.na(ChrType))


# 14b. Plots: log2FC by sex-bias category, per ortholog set (unfiltered) ---------

for (og in c("ogset1_pairwise", "ogset2_common_B_cli", "ogset3_common_AB_cli")) {
  dir.create(file.path(OUT_DIR, og, "plots_nofilter"), showWarnings = FALSE, recursive = TRUE)
}

make_ogset_plots(res_ogset1_sb_nf, file.path(OUT_DIR, "ogset1_pairwise", "plots_nofilter"),      "ogset1_nofilter")
make_ogset_plots(res_ogset2_sb_nf, file.path(OUT_DIR, "ogset2_common_B_cli", "plots_nofilter"),  "ogset2_nofilter")
make_ogset_plots(res_ogset3_sb_nf, file.path(OUT_DIR, "ogset3_common_AB_cli", "plots_nofilter"), "ogset3_nofilter")



# Investigating MBG expression in parthenogen B haps ----------------------------


# log2 CPM plot: Cli gonad MBG -- Cli male vs Cli female vs B hap (gonads) --------

CHR_TYPE      <- "X"  #"X"   # or "Autosomes"
lineage_order <- c("axg_B", "axp_B", "axi_WB_B1", "axi_PG_B1")
meta_cols     <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")

## 1. Cli gonad MBG on chosen chromosome type ----
mbg_ids <- z_gonads %>%
  filter(sex_bias == "male-biased") %>%
  mutate(gene_id = str_remove(gene_id, "\\.t\\d+$")) %>%
  inner_join(chrtype_cli, by = "gene_id") %>%
  filter(ChrType == CHR_TYPE) %>%
  pull(gene_id)
length(mbg_ids)

## 2. Cli male testis counts ----
cli_all_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts_eagleNGI/cleaned/cleaned_counts/cli_sexual_alltissues_gene_counts_cleaned.tsv",
                             delim = "\t") %>% as.data.frame()

male_gonad_cols <- grep("^CLM-.*-T-", colnames(cli_all_counts), value = TRUE)
male_gonad_cols

cli_male_sexual_counts <- cli_all_counts %>% select(Geneid, all_of(male_gonad_cols))

## 3. Library sizes (all genes in each full count file) ----
lib_sizes <- c(
  colSums(cli_female_sexual_counts[, setdiff(colnames(cli_female_sexual_counts), meta_cols)]),
  colSums(axg_B_vcf_counts[,     setdiff(colnames(axg_B_vcf_counts),     meta_cols)]),
  colSums(axp_B_vcf_counts[,     setdiff(colnames(axp_B_vcf_counts),     meta_cols)]),
  colSums(axi_WB_B1_vcf_counts[, setdiff(colnames(axi_WB_B1_vcf_counts), meta_cols)]),
  colSums(axi_PG_B1_vcf_counts[, setdiff(colnames(axi_PG_B1_vcf_counts), meta_cols)])
)
lib_male <- colSums(cli_male_sexual_counts[, male_gonad_cols])

## 4. Ortholog count tables per lineage (ogset1 pairwise) ----
pairs <- list(
  axg_B     = list(par = axg_B_counts_ogset1,     cli = cli_counts_ogset1_axg_B,  ortho = ortho_ogset1_axg_B),
  axp_B     = list(par = axp_B_counts_ogset1,     cli = cli_counts_ogset1_axp_B,  ortho = ortho_ogset1_axp_B),
  axi_WB_B1 = list(par = axi_WB_B1_counts_ogset1, cli = cli_counts_ogset1_axi_B1, ortho = ortho_ogset1_axi_B1),
  axi_PG_B1 = list(par = axi_PG_B1_counts_ogset1, cli = cli_counts_ogset1_axi_B1, ortho = ortho_ogset1_axi_B1)
)

## 5. CPM per OG x sample ----
mbg_expr <- list()
for (lin in names(pairs)) {
  og_map <- pairs[[lin]]$ortho %>%
    filter(cli %in% mbg_ids, Orthogroup %in% rownames(pairs[[lin]]$par)) %>%
    select(Orthogroup, cli)
  ogs <- og_map$Orthogroup
  
  # Cli female + B hap (ovaries)
  cts <- cbind(pairs[[lin]]$par[ogs, , drop = FALSE], pairs[[lin]]$cli[ogs, , drop = FALSE])
  cts <- cts[, !grepl("-L-", colnames(cts)), drop = FALSE]
  cpm <- sweep(as.matrix(cts), 2, lib_sizes[colnames(cts)], "/") * 1e6
  fem_long <- as.data.frame(cpm) %>%
    rownames_to_column("Orthogroup") %>%
    pivot_longer(-Orthogroup, names_to = "sample", values_to = "cpm") %>%
    mutate(group = ifelse(sample %in% colnames(pairs[[lin]]$cli), "Cli female", "Parthenogen B"))
  
  # Cli male (testes)
  male_cts <- cli_male_sexual_counts %>%
    inner_join(og_map, by = c("Geneid" = "cli")) %>%
    select(-Geneid) %>%
    column_to_rownames("Orthogroup")
  male_cpm <- sweep(as.matrix(male_cts), 2, lib_male[colnames(male_cts)], "/") * 1e6
  male_long <- as.data.frame(male_cpm) %>%
    rownames_to_column("Orthogroup") %>%
    pivot_longer(-Orthogroup, names_to = "sample", values_to = "cpm") %>%
    mutate(group = "Cli male")
  
  mbg_expr[[lin]] <- bind_rows(fem_long, male_long) %>% mutate(lineage = lin)
}
mbg_expr <- bind_rows(mbg_expr)

## 6. Mean log2 CPM per gene, complete genes only ----
mbg_gene <- mbg_expr %>%
  group_by(lineage, Orthogroup, group) %>%
  summarise(log2cpm = log2(mean(cpm) + 1), .groups = "drop") %>%
  mutate(lineage = factor(lineage, levels = lineage_order),
         group   = factor(group, levels = c("Cli male", "Cli female", "Parthenogen B")))

complete_ogs <- mbg_gene %>%
  dplyr::count(lineage, Orthogroup) %>%
  filter(n == 3)

mbg_plot_df <- mbg_gene %>%
  semi_join(complete_ogs, by = c("lineage", "Orthogroup"))

mbg_plot_df %>% distinct(lineage, Orthogroup) %>% dplyr::count(lineage)   # n genes per lineage

#saveRDS(mbg_plot_df, file.path(OUT_DIR, paste0("MBG_", CHR_TYPE, "_gonads_log2CPM_df.rds")))

## 7. Plot ----
p_mbg_cpm <- grouped_ggwithinstats(
  data            = mbg_plot_df,
  x               = group,
  y               = log2cpm,
  subject.id      = Orthogroup,
  grouping.var    = lineage,
  type            = "nonparametric",
  p.adjust.method = "BH",
  point.path      = (CHR_TYPE == "X"),
  centrality.path = FALSE,
  centrality.label.args = list(
    size               = 3,
    nudge_x            = 0.45,
    direction          = "y",
    segment.linetype   = 4,
    min.segment.length = 0,
    label.size         = 0.2,
    fill               = "white"
  ),
  ylab            = "log2(mean CPM + 1)",
  xlab            = NULL,
  ggplot.component = list(scale_x_discrete(expand = expansion(add = c(0.6, 1)))),
  plotgrid.args   = list(nrow = 1),
  annotation.args = list(title = paste0("Cli gonad male-biased genes on ", CHR_TYPE, " - gonad expression"))
)

p_mbg_cpm
ggsave(file.path(OUT_DIR, paste0("MBG_", CHR_TYPE, "_gonads_log2CPM_CliM_CliF_Bhap.pdf")), 
       p_mbg_cpm, width = 18, height = 6)















