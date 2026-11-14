library(tidyverse)
library(clusterProfiler)
library(ontologyIndex)

# 1. Setup ---------------------------------------------------------------------

## Paths -----------------------------------------------------------------------

EGGNOG_DIR      <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes"
go_obo          <- "/nesi/nobackup/ga02470/annotation/go.obo"
orthofinder_dir <- "/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups"

outdir_A <- "/nesi/nobackup/ga02470/sex_chromosome/neoX/GO_enrichment_allhaps_orthologs"
outdir_B <- "/nesi/nobackup/ga02470/sex_chromosome/neoX/GO_enrichment_axpA_only"
dir.create(outdir_A, showWarnings = FALSE, recursive = TRUE)
dir.create(outdir_B, showWarnings = FALSE, recursive = TRUE)

## cli scaffolds defining XL and XR ---------------------------------------------
xl_scaffolds <- c("scaffold_2")
xr_scaffolds <- c("scaffold_11", "scaffold_13", "scaffold_17")

## A-hap genome columns ----------------------------------------------------------
a_hap_cols <- c("axg_A1", "axg_A2", "axp_A1", "axp_A2",
                "axi_A", "axx_A1", "axx_A2", "axx_A3")


# 2. Functions -------------------------------------------------------------------

## ChrType_A labelling -----------------------------------------------------------
# cli gene ID encodes its scaffold directly. Read scaffold from gene ID.
label_ChrType_A <- function(df) {
  df %>%
    mutate(
      cli_scaffold = str_remove(cli, "-g\\d+$"),  # extract scaffold from cli gene ID
      ChrType_A = case_when(                       # assign XL, XR, or Autosome
        cli_scaffold %in% xl_scaffolds ~ "XL",
        cli_scaffold %in% xr_scaffolds ~ "XR",
        TRUE ~ "Autosome"
      )
    ) %>%
    select(-cli_scaffold)  # drop helper column
}

## eggNOG descriptive annotation --------------------------------------------------
read_eggnog_annotations <- function(emapper_file) {
  read_tsv(emapper_file, comment = "##", show_col_types = FALSE) %>%
    rename(query = `#query`) %>%                         # fix query column name
    mutate(gene = str_remove(query, "\\.t\\d+$")) %>%     # strip transcript suffix
    select(gene, Preferred_name, Description, COG_category, GOs, KEGG_ko, PFAMs) %>%
    mutate(across(-gene, ~ na_if(.x, "-"))) %>%           # treat "-" as missing
    distinct(gene, .keep_all = TRUE)                      # one row per gene
}

first_non_na <- function(x) {
  x <- na.omit(x)
  if (length(x) == 0) NA_character_ else x[1]  # first known value or NA
}

## Pool eggNOG annotation to one row per Orthogroup -------------------------------
build_og_annotation <- function(ortho_tbl, gene_cols, eggnog_all) {
  ortho_tbl %>%
    select(Orthogroup, all_of(gene_cols)) %>%
    pivot_longer(-Orthogroup, names_to = "genome", values_to = "gene") %>%  # one row per gene copy
    left_join(eggnog_all, by = "gene") %>%                                  # attach annotation
    group_by(Orthogroup) %>%
    summarise(
      Preferred_name = first_non_na(Preferred_name),  # first known gene name
      Description    = first_non_na(Description),     # first known description
      COG_category   = first_non_na(COG_category),
      GOs = {
        go_list <- na.omit(GOs)
        if (length(go_list) == 0) NA_character_
        else paste(sort(unique(unlist(str_split(go_list, ",")))), collapse = ",")  # union GO terms
      },
      KEGG_ko = first_non_na(KEGG_ko),
      PFAMs   = first_non_na(PFAMs),
      .groups = "drop"
    )
}

## GO term tables from eggNOG, gene level, lineage prefixed -----------------------
# Gene ID prefixed with lineage. Avoids ID collisions across lineages.
build_go_tables_prefixed <- function(emapper_file, prefix, ontology) {
  eggnog <- read_tsv(emapper_file, comment = "##", show_col_types = FALSE) %>%
    rename(query = `#query`) %>%
    select(query, GOs) %>%
    filter(GOs != "-") %>%
    separate_rows(GOs, sep = ",") %>%                                       # one row per GO term
    mutate(gene = paste0(prefix, "|", str_remove(query, "\\.t\\d+$"))) %>%  # prefix gene ID
    select(term = GOs, gene) %>%
    distinct() %>%
    drop_na()
  
  term2name <- eggnog %>%
    mutate(name = ontology$name[term]) %>%     # look up term name
    select(term, name) %>%
    distinct() %>%
    drop_na() %>%
    filter(!str_detect(name, "obsolete"))      # drop obsolete terms
  
  term2gene <- eggnog %>% filter(term %in% term2name$term)  # keep valid terms only
  
  list(term2gene = term2gene, term2name = term2name)
}

## KEGG term tables from eggNOG, gene level, lineage prefixed ---------------------
build_kegg_table_prefixed <- function(emapper_file, prefix) {
  read_tsv(emapper_file, comment = "##", show_col_types = FALSE) %>%
    rename(query = `#query`) %>%
    select(query, KEGG_ko) %>%
    filter(KEGG_ko != "-", !is.na(KEGG_ko)) %>%
    separate_rows(KEGG_ko, sep = ",") %>%                          # one row per KO term
    mutate(
      gene = paste0(prefix, "|", str_remove(query, "\\.t\\d+$")),  # prefix gene ID
      term = str_remove(KEGG_ko, "^ko:")                           # strip ko prefix
    ) %>%
    select(term, gene) %>%
    filter(str_detect(term, "^K[0-9]{5}$")) %>%  # keep valid KEGG terms only
    distinct() %>%
    drop_na()
}

## Roll gene level term table up to Orthogroup level ------------------------------
map_to_og <- function(term2gene_px, ortho_tbl, gene_cols) {
  tg <- term2gene_px %>% mutate(geneID = str_remove(gene, "^[a-z]+\\|"))  # strip lineage prefix
  gene_to_og <- do.call(c, lapply(gene_cols, function(col) setNames(ortho_tbl$Orthogroup, ortho_tbl[[col]])))  # gene to OG lookup
  tg %>%
    mutate(Orthogroup = gene_to_og[geneID]) %>%  # map gene to its Orthogroup
    filter(!is.na(Orthogroup)) %>%
    select(term, Orthogroup) %>%
    distinct()
}

## GO enrichment --------------------------------------------
run_go_ora <- function(chrtype, foreground, background, term2gene, term2name, outdir) {
  
  message(glue::glue("[GO] {chrtype}: {length(foreground)} foreground, {length(background)} background (vs Autosome)"))
  
  if (length(foreground) < 5) {
    message("Skipping - too few genes")
    return(NULL)
  }
  
  enrich <- enricher(                # GO over representation test
    gene          = foreground,
    universe      = background,
    TERM2GENE     = term2gene,
    TERM2NAME     = term2name,
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    pAdjustMethod = "BH",
    minGSSize     = 5,     # drop terms with too few background genes
    maxGSSize     = 200    # drop overly broad terms
  )
  
  if (is.null(enrich) || nrow(enrich@result) == 0) {
    message("No enrichment results")
    return(NULL)
  }
  
  write_tsv(enrich@result, file.path(outdir, paste0(chrtype, "_GO.tsv")))  # save full result table
  
  n_sig <- sum(enrich@result$p.adjust <= 0.05)
  message(glue::glue("[GO] {chrtype}: {n_sig} significant terms (BH p<=0.05)"))
  
  if (n_sig > 0) {
    enrich_filt <- enrich
    enrich_filt@result <- enrich_filt@result %>% filter(p.adjust <= 0.05, Count >= 5)  # keep well supported hits
    
    if (nrow(enrich_filt@result) > 0) {
      p <- dotplot(enrich_filt,
                   x = "GeneRatio", color = "p.adjust", orderBy = "x",
                   showCategory = 30, font.size = 9) +
        ggtitle(paste0(chrtype, " vs Autosome - GO enrichment")) +
        theme(axis.text.y = element_text(size = 8),
              plot.title  = element_text(size = 11),
              plot.margin = margin(10, 20, 10, 10))
      ggsave(file.path(outdir, paste0(chrtype, "_GO_dotplot.pdf")), p, width = 10, height = 8)  # save dotplot
    }
  }
  
  enrich
}

## KEGG enrichment -------------------------------------------
# enrichKEGG runs on KO terms directly. Convert Orthogroups to KO terms first.
run_kegg_ora <- function(chrtype, foreground, background, kegg_term2gene, outdir) {
  
  message(glue::glue("[KEGG] {chrtype}: {length(foreground)} foreground, {length(background)} background (vs Autosome)"))
  
  if (length(foreground) < 5) {
    message("Skipping - too few genes")
    return(NULL)
  }
  
  interesting_ko <- kegg_term2gene %>% filter(gene %in% foreground) %>% pull(term) %>% unique()  # foreground KO terms
  background_ko  <- kegg_term2gene %>% filter(gene %in% background) %>% pull(term) %>% unique()  # background KO terms
  
  message(glue::glue("[KEGG] {chrtype}: {length(interesting_ko)} KO terms in foreground, {length(background_ko)} in background"))
  
  enrich <- enrichKEGG(              # KEGG pathway over representation test
    gene          = interesting_ko,
    organism      = "ko",
    keyType       = "kegg",
    pvalueCutoff  = 0.05,
    pAdjustMethod = "BH",
    universe      = background_ko,
    minGSSize     = 5,
    maxGSSize     = 500,
    qvalueCutoff  = 0.2,
    use_internal_data = FALSE   # fetch pathway data from KEGG online
  )
  
  if (is.null(enrich) || nrow(enrich@result) == 0) {
    message("No enrichment results")
    return(NULL)
  }
  
  write_tsv(enrich@result, file.path(outdir, paste0(chrtype, "_KEGG.tsv")))
  
  n_sig <- sum(enrich@result$p.adjust <= 0.05)
  message(glue::glue("[KEGG] {chrtype}: {n_sig} significant pathways (BH p<=0.05)"))
  
  if (n_sig > 0) {
    p <- dotplot(enrich, x = "GeneRatio", color = "p.adjust",
                 orderBy = "x", showCategory = 30, font.size = 9) +
      ggtitle(paste0(chrtype, " vs Autosome - KEGG enrichment"))
    ggsave(file.path(outdir, paste0(chrtype, "_KEGG_dotplot.pdf")), p, width = 10, height = 8)  # save dotplot
  }
  
  enrich
}

## Add gene name and representative ID to result table --------------------------
annotate_result <- function(enrich, og_annotation, ortho_tbl, representative_col) {
  enrich@result %>%
    as_tibble() %>%
    separate_rows(geneID, sep = "/") %>%    # one row per Orthogroup
    rename(Orthogroup = geneID) %>%
    left_join(og_annotation %>% select(Orthogroup, Preferred_name, gene_description = Description),
              by = "Orthogroup") %>%        # attach gene name and description
    left_join(ortho_tbl %>% select(Orthogroup, gene_id = all_of(representative_col)),
              by = "Orthogroup") %>%        # attach representative gene ID
    relocate(Preferred_name, gene_description, gene_id, .after = Orthogroup)
}



# 3. Load tables -------------------------------------------------------------

## Load GO ontology ----------------------------------------------------------------
if (!file.exists(go_obo)) download.file("https://purl.obolibrary.org/obo/go.obo", go_obo)
ontology <- get_ontology(
  file = go_obo, propagate_relationships = "is_a",
  extract_tags = "everything", merge_equivalent_terms = TRUE
)
message(glue::glue("Ontology loaded: {length(ontology$id)} terms")) #48332 


## Load eggNOG tables per lineage ---------------------------------------------------
eggnog_axg <- read_eggnog_annotations(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"))
eggnog_axp <- read_eggnog_annotations(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"))
eggnog_axi <- read_eggnog_annotations(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"))
eggnog_axx <- read_eggnog_annotations(file.path(EGGNOG_DIR, "axx_annevo_gemoma_combined.emapper.annotations"))
eggnog_all <- bind_rows(eggnog_axg, eggnog_axp, eggnog_axi, eggnog_axx)

go_axg <- build_go_tables_prefixed(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"), "axg", ontology)
go_axp <- build_go_tables_prefixed(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"), "axp", ontology)
go_axi <- build_go_tables_prefixed(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"), "axi", ontology)
go_axx <- build_go_tables_prefixed(file.path(EGGNOG_DIR, "axx_annevo_gemoma_combined.emapper.annotations"), "axx", ontology)
gene_term2name <- bind_rows(go_axg$term2name, go_axp$term2name, go_axi$term2name, go_axx$term2name) %>% distinct()

#kegg_axg <- build_kegg_table_prefixed(file.path(EGGNOG_DIR, "axg_annevo_gemoma_combined.emapper.annotations"), "axg")
#kegg_axp <- build_kegg_table_prefixed(file.path(EGGNOG_DIR, "axp_annevo_gemoma_combined.emapper.annotations"), "axp")
#kegg_axi <- build_kegg_table_prefixed(file.path(EGGNOG_DIR, "axi_annevo_gemoma_combined.emapper.annotations"), "axi")
#kegg_axx <- build_kegg_table_prefixed(file.path(EGGNOG_DIR, "axx_annevo_gemoma_combined.emapper.annotations"), "axx")


## Load OrthoFinder tables ----------------------------------------------------------
clean_names <- function(df) {
  names(df) <- names(df) %>%
    str_remove("_AGcombined_wUnloc\\.proteins(\\.min50aa)?$") %>%
    str_remove("_superscf_AGcombined\\.proteins(\\.min50aa)?$")
  df
}

counts <- read_tsv(file.path(orthofinder_dir, "Orthogroups.GeneCount.tsv"), show_col_types = FALSE) %>% clean_names()
ogs    <- read_tsv(file.path(orthofinder_dir, "Orthogroups.tsv"),          show_col_types = FALSE) %>% clean_names()


## Build a single copy ortholog table for a given genome set ------------------------
build_sco <- function(target_cols, counts, ogs) {
  stopifnot(all(target_cols %in% names(counts)))
  single_copy_ids <- counts %>%
    filter(if_all(all_of(target_cols), ~ .x == 1)) %>%  # keep OGs single copy in all target genomes
    pull(Orthogroup)
  
  ogs %>%
    filter(Orthogroup %in% single_copy_ids) %>%
    select(Orthogroup, all_of(target_cols)) %>%
    mutate(across(-Orthogroup, ~ str_remove(.x, "\\.t\\d+$")))  # strip transcript suffix
}


# 4. Orthologs across all A-haps and cli ----------------------------------
# B genome copies not required to be single copy.

## SCO table -------------------------------------------------------------------
sco_A <- build_sco(c(a_hap_cols, "cli"), counts, ogs)
message(glue::glue("[Part A] {nrow(sco_A)} orthogroups single-copy across all 8 A-haps + cli"))
# [Part A] 7688 orthogroups single-copy across all 8 A-haps + cli

sco_A_labelled <- label_ChrType_A(sco_A)
print(dplyr::count(sco_A_labelled, ChrType_A)) # Auto = 6410, XL = 566, XR = 712
write_tsv(sco_A_labelled, file.path(outdir_A, "sco_labelled_Ahaps.tsv"))

ortho_A <- sco_A_labelled
write_tsv(ortho_A, file.path(outdir_A, "ortho_A_labelled.tsv"))

## eggNOG annotation ---------------------------------------------------------------
og_annotation_A <- build_og_annotation(ortho_A, a_hap_cols, eggnog_all)
ortho_A_annotated <- ortho_A %>% left_join(og_annotation_A, by = "Orthogroup")
write_tsv(ortho_A_annotated, file.path(outdir_A, "ortho_A_labelled_annotated.tsv"))

for (ct in unique(ortho_A_annotated$ChrType_A)) {
  ortho_A_annotated %>% filter(ChrType_A == ct) %>%
    write_tsv(file.path(outdir_A, paste0(ct, "_gene_list.tsv")))
}

## GO enrichment --------------------------------------------------------------------
og_term2gene_A <- bind_rows(
  map_to_og(go_axg$term2gene, ortho_A, c("axg_A1", "axg_A2")),
  map_to_og(go_axp$term2gene, ortho_A, c("axp_A1", "axp_A2")),
  map_to_og(go_axi$term2gene, ortho_A, "axi_A"),
  map_to_og(go_axx$term2gene, ortho_A, c("axx_A1", "axx_A2", "axx_A3"))
) %>% distinct() %>% rename(gene = Orthogroup)

message(glue::glue("[Part A] GO OG-level table: {nrow(og_term2gene_A)} term-OG pairs, {n_distinct(og_term2gene_A$gene)} orthogroups annotated"))

go_XL_A <- run_go_ora("XL",
                      foreground = ortho_A$Orthogroup[ortho_A$ChrType_A == "XL"],
                      background = ortho_A$Orthogroup[ortho_A$ChrType_A %in% c("XL", "Autosome")],
                      term2gene = og_term2gene_A, term2name = gene_term2name, outdir = outdir_A) #193 sig

go_XR_A <- run_go_ora("XR",
                      foreground = ortho_A$Orthogroup[ortho_A$ChrType_A == "XR"],
                      background = ortho_A$Orthogroup[ortho_A$ChrType_A %in% c("XR", "Autosome")],
                      term2gene = og_term2gene_A, term2name = gene_term2name, outdir = outdir_A) #17 sig

if (!is.null(go_XL_A)) write_tsv(annotate_result(go_XL_A, og_annotation_A, ortho_A, "axg_A1"), file.path(outdir_A, "XL_vs_autosome_GO_annotated.tsv"))
if (!is.null(go_XR_A)) write_tsv(annotate_result(go_XR_A, og_annotation_A, ortho_A, "axg_A1"), file.path(outdir_A, "XR_vs_autosome_GO_annotated.tsv"))

## KEGG enrichment ------------------------------------------------------------------
kegg_term2gene_A <- bind_rows(
  map_to_og(kegg_axg, ortho_A, c("axg_A1", "axg_A2")),
  map_to_og(kegg_axp, ortho_A, c("axp_A1", "axp_A2")),
  map_to_og(kegg_axi, ortho_A, "axi_A"),
  map_to_og(kegg_axx, ortho_A, c("axx_A1", "axx_A2", "axx_A3"))
) %>% distinct() %>% rename(gene = Orthogroup)

message(glue::glue("[Part A] KEGG OG-level table: {nrow(kegg_term2gene_A)} term-OG pairs, {n_distinct(kegg_term2gene_A$gene)} orthogroups annotated"))

kegg_XL_A <- run_kegg_ora("XL",
                          foreground = ortho_A$Orthogroup[ortho_A$ChrType_A == "XL"],
                          background = ortho_A$Orthogroup[ortho_A$ChrType_A %in% c("XL", "Autosome")],
                          kegg_term2gene = kegg_term2gene_A, outdir = outdir_A)

kegg_XR_A <- run_kegg_ora("XR",
                          foreground = ortho_A$Orthogroup[ortho_A$ChrType_A == "XR"],
                          background = ortho_A$Orthogroup[ortho_A$ChrType_A %in% c("XR", "Autosome")],
                          kegg_term2gene = kegg_term2gene_A, outdir = outdir_A)


# 5. axp_A only ------------------------------------------------------------
# Single copy in axp_A1 and cli only. Maximises gene count for this lineage.

## SCO table -------------------------------------------------------------------
sco_B <- build_sco(c("axp_A1", "cli"), counts, ogs)
message(glue::glue("[Part B] {nrow(sco_B)} orthogroups single-copy in axp_A1 + cli only"))

sco_B_labelled <- label_ChrType_A(sco_B)
print(count(sco_B_labelled, ChrType_A))
write_tsv(sco_B_labelled, file.path(outdir_B, "axpA_labelled.tsv"))

axp_gene_cols <- "axp_A1"

## eggNOG annotation ---------------------------------------------------------------
og_annotation_B <- build_og_annotation(sco_B_labelled, axp_gene_cols, eggnog_axp)
axpA_annotated <- sco_B_labelled %>% left_join(og_annotation_B, by = "Orthogroup")
write_tsv(axpA_annotated, file.path(outdir_B, "axpA_labelled_annotated.tsv"))

for (ct in unique(axpA_annotated$ChrType_A)) {
  axpA_annotated %>% filter(ChrType_A == ct) %>%
    write_tsv(file.path(outdir_B, paste0(ct, "_gene_list.tsv")))
}

## GO enrichment --------------------------------------------------------------------
og_term2gene_B <- map_to_og(go_axp$term2gene, sco_B_labelled, axp_gene_cols) %>%
  distinct() %>% rename(gene = Orthogroup)

message(glue::glue("[Part B] GO OG-level table: {nrow(og_term2gene_B)} term-OG pairs, {n_distinct(og_term2gene_B$gene)} orthogroups annotated"))

go_XL_B <- run_go_ora("XL",
                      foreground = sco_B_labelled$Orthogroup[sco_B_labelled$ChrType_A == "XL"],
                      background = sco_B_labelled$Orthogroup[sco_B_labelled$ChrType_A %in% c("XL", "Autosome")],
                      term2gene = og_term2gene_B, term2name = go_axp$term2name, outdir = outdir_B) #436 sig

go_XR_B <- run_go_ora("XR",
                      foreground = sco_B_labelled$Orthogroup[sco_B_labelled$ChrType_A == "XR"],
                      background = sco_B_labelled$Orthogroup[sco_B_labelled$ChrType_A %in% c("XR", "Autosome")],
                      term2gene = og_term2gene_B, term2name = go_axp$term2name, outdir = outdir_B) #22 sig

if (!is.null(go_XL_B)) write_tsv(annotate_result(go_XL_B, og_annotation_B, sco_B_labelled, "axp_A1"), file.path(outdir_B, "XL_vs_autosome_GO_annotated.tsv"))
if (!is.null(go_XR_B)) write_tsv(annotate_result(go_XR_B, og_annotation_B, sco_B_labelled, "axp_A1"), file.path(outdir_B, "XR_vs_autosome_GO_annotated.tsv"))

## KEGG enrichment ------------------------------------------------------------------
kegg_term2gene_B <- map_to_og(kegg_axp, sco_B_labelled, axp_gene_cols) %>%
  distinct() %>% rename(gene = Orthogroup)

message(glue::glue("[Part B] KEGG OG-level table: {nrow(kegg_term2gene_B)} term-OG pairs, {n_distinct(kegg_term2gene_B$gene)} orthogroups annotated"))

kegg_XL_B <- run_kegg_ora("XL",
                          foreground = sco_B_labelled$Orthogroup[sco_B_labelled$ChrType_A == "XL"],
                          background = sco_B_labelled$Orthogroup[sco_B_labelled$ChrType_A %in% c("XL", "Autosome")],
                          kegg_term2gene = kegg_term2gene_B, outdir = outdir_B)

kegg_XR_B <- run_kegg_ora("XR",
                          foreground = sco_B_labelled$Orthogroup[sco_B_labelled$ChrType_A == "XR"],
                          background = sco_B_labelled$Orthogroup[sco_B_labelled$ChrType_A %in% c("XR", "Autosome")],
                          kegg_term2gene = kegg_term2gene_B, outdir = outdir_B)


# 6. Visualise XL/XR regions on chr02 of AXG A1 ----------------------------------------

library(ggrepel)

## Load gene positions on chr02_A1 ----
genes_bed <- read_tsv(
  "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axg_A1_AGcombined_NoUnloc.genes.bed",
  col_names = c("seqid", "start", "end", "gene_id", "score", "strand"),
  show_col_types = FALSE
) %>%
  filter(seqid == "chr02_A1") %>%
  mutate(mid = (start + end) / 2)

chr_len <- max(genes_bed$end)

## Label genes as XL / XR ----
chr02_labelled <- genes_bed %>%
  left_join(ortho_A %>% select(axg_A1, ChrType_A), by = c("gene_id" = "axg_A1")) %>%
  filter(ChrType_A %in% c("XL", "XR"))

## Ideogram blocks: majority arm per 2 Mb window ----
BIN <- 2e6
arm_bins <- chr02_labelled %>%
  mutate(bin = floor(mid / BIN) * BIN) %>%
  dplyr::count(bin, ChrType_A) %>%
  group_by(bin) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup()

arm_bins_full <- tibble(bin = seq(0, chr_len, by = BIN)) %>%
  left_join(arm_bins, by = "bin") %>%
  mutate(ChrType_A = replace_na(ChrType_A, "none"))

## Reproduction genes from significant XR GO terms ----
terms_of_interest <- c("sex differentiation",
                       "reproductive structure development",
                       "reproductive system development")

XR_annotated <- read_tsv(file.path(outdir_A, "XR_vs_autosome_GO_annotated.tsv"),
                         show_col_types = FALSE)

repro_genes <- XR_annotated %>%
  filter(Description %in% terms_of_interest) %>%
  distinct(gene_id, Preferred_name) %>%
  mutate(label = coalesce(Preferred_name, gene_id)) %>%   # unnamed genes get their ID
  left_join(genes_bed, by = "gene_id") %>%
  filter(!is.na(mid)) %>%
  arrange(mid)

## Spread labels evenly over the XR region (plus padding) ----
xr_range <- range(arm_bins$bin[arm_bins$ChrType_A == "XR"])
pad      <- 0.1 * chr_len
repro_genes <- repro_genes %>%
  mutate(label_x = seq(max(0, xr_range[1] - pad),
                       min(chr_len, xr_range[2] + BIN + pad),
                       length.out = n()))

## Plot ----
Y_CHR  <- 0      # chromosome centre
H_CHR  <- 0.08   # half-height of chromosome bar
Y_ELB  <- 0.35   # elbow height
Y_LAB  <- 0.55   # label height

p_neoX <- ggplot() +
  # chromosome outline
  geom_rect(aes(xmin = 0, xmax = chr_len, ymin = Y_CHR - H_CHR, ymax = Y_CHR + H_CHR),
            fill = "grey92", colour = "grey40", linewidth = 0.3) +
  # XL / XR blocks
  geom_rect(data = arm_bins,
            aes(xmin = bin, xmax = bin + BIN, ymin = Y_CHR - H_CHR, ymax = Y_CHR + H_CHR,
                fill = ChrType_A)) +
  # gene ticks on the chromosome
  geom_segment(data = repro_genes,
               aes(x = mid, xend = mid, y = Y_CHR - H_CHR, yend = Y_CHR + H_CHR),
               linewidth = 0.4) +
  # elbow connectors
  geom_segment(data = repro_genes,
               aes(x = mid, xend = mid, y = Y_CHR + H_CHR, yend = Y_ELB - 0.1),
               colour = "grey50", linewidth = 0.3) +
  geom_segment(data = repro_genes,
               aes(x = mid, xend = label_x, y = Y_ELB - 0.1, yend = Y_ELB),
               colour = "grey50", linewidth = 0.3) +
  geom_segment(data = repro_genes,
               aes(x = label_x, xend = label_x, y = Y_ELB, yend = Y_LAB - 0.02),
               colour = "grey50", linewidth = 0.3) +
  # gene labels (italic, vertical)
  geom_text(data = repro_genes,
            aes(x = label_x, y = Y_LAB, label = label),
            angle = 90, hjust = 0, size = 3.2, fontface = "italic") +
  # arm labels under the chromosome
  annotate("text", x = mean(range(arm_bins$bin[arm_bins$ChrType_A == "XL"])),
           y = Y_CHR - 0.2, label = "XL", fontface = "bold", size = 4) +
  annotate("text", x = mean(xr_range), y = Y_CHR - 0.2,
           label = "XR", fontface = "bold", size = 4) +
  scale_fill_manual(values = c(XL = "#4E79A7", XR = "#E15759", none = "grey85"),
                    labels = c(XL = "XL (ancestral X)", XR = "XR (former autosomes)",
                               none = "No XL/XR orthologs"),
                    breaks = c("XL", "XR", "none"), name = NULL) +
  scale_x_continuous(labels = function(x) x / 1e6, expand = expansion(mult = 0.01)) +
  coord_cartesian(ylim = c(-0.3, 0.9), clip = "off") +
  labs(x = "Position on neo-X, chr02_A1 (Mb)", y = NULL) +
  theme_classic(base_size = 11) +
  theme(axis.line.y = element_blank(), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), legend.position = "bottom")

p_neoX

ggsave(file.path(outdir_A, "chr02_A1_XLXR_reprogenes.pdf"), p_neoX,
       width = 10, height = 4.5, useDingbats = FALSE)


# 7. GO dot plots (custom) ------------------------------------------------------

library(scales)

TOP_N <- 20   # top terms per arm, by Padj

## Tidy enrichment results ----
tidy_go <- function(enrich, arm, top_n = TOP_N) {
  enrich@result %>%
    as_tibble() %>%
    filter(p.adjust <= 0.05, Count >= 5) %>%
    mutate(arm        = arm,
           gene_ratio = map_dbl(strsplit(GeneRatio, "/"), ~ as.numeric(.x[1]) / as.numeric(.x[2])),
           term       = str_wrap(str_to_sentence(Description), 45)) %>%
    slice_min(p.adjust, n = top_n, with_ties = FALSE)
}

go_dot <- bind_rows(tidy_go(go_XL_A, "XL arm"),
                    tidy_go(go_XR_A, "XR arm")) %>%
  # unique y key per arm so terms order within each panel
  mutate(key = paste(arm, term, sep = "___"),
         key = fct_reorder(key, gene_ratio))

library(patchwork)

## Rename arms ----
go_dot <- go_dot %>%
  mutate(arm = recode(arm, "XL (ancestral X)" = "XL arm",
                      "XR (former autosomes)" = "XR arm"))

## Shared scale limits and size breaks ----
padj_lims   <- range(go_dot$p.adjust)
count_lims  <- range(go_dot$Count)
count_brks  <- pretty(count_lims, n = 4)
count_brks  <- count_brks[count_brks >= count_lims[1] & count_brks <= count_lims[2]]

## One panel per arm ----
go_panel <- function(df, title) {
  ggplot(df, aes(x = gene_ratio, y = fct_reorder(term, gene_ratio))) +
    geom_point(aes(size = Count, fill = p.adjust), shape = 21, colour = "grey20", stroke = 0.3) +
    scale_fill_viridis_c(option = "plasma", direction = -1, trans = "log10",
                         limits = padj_lims, labels = label_scientific(digits = 1),
                         name = "Padj") +
    scale_size_area(max_size = 10, limits = c(0, count_lims[2]),
                    breaks = count_brks, name = "Genes") +
    scale_x_continuous(labels = label_number(accuracy = 0.01),
                       expand = expansion(mult = 0.15)) +
    labs(x = "Gene ratio", y = NULL, title = title) +
    theme_bw(base_size = 11) +
    theme(axis.text.y      = element_text(size = 9, lineheight = 0.85),
          plot.title       = element_text(face = "bold", size = 12),
          panel.grid.minor = element_blank())
}

p_XL <- go_panel(filter(go_dot, arm == "XL arm"), "XL arm")
p_XR <- go_panel(filter(go_dot, arm == "XR arm"), "XR arm")

## Combine side by side, one shared legend ----
p_go <- (p_XL | p_XR) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

p_go

ggsave(file.path(outdir_A, "GO_dotplot_XL_XR_landscape.pdf"), p_go,
       width = 14, height = 2 + 0.32 * max(table(go_dot$arm)), useDingbats = FALSE)


# 8. GO results with gene names ------------------------------------------------

## Replace OG IDs with gene names (fallback to OG ID) ----
og_to_name <- og_annotation_A %>%
  mutate(name = coalesce(Preferred_name, Orthogroup)) %>%
  { setNames(.$name, .$Orthogroup) }

add_gene_names <- function(enrich, og_to_name) {
  enrich@result %>%
    as_tibble() %>%
    mutate(gene_names = map_chr(strsplit(geneID, "/"),
                                ~ paste(og_to_name[.x], collapse = "/"))) %>%
    relocate(gene_names, .after = geneID)
}

## Write tables ----
if (!is.null(go_XL_A)) write_tsv(add_gene_names(go_XL_A, og_to_name),
                                 file.path(outdir_A, "XL_GO_genenames.tsv"))
if (!is.null(go_XR_A)) write_tsv(add_gene_names(go_XR_A, og_to_name),
                                 file.path(outdir_A, "XR_GO_genenames.tsv"))

