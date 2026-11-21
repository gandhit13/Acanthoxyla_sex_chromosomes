# NOTE
  # I discontinued this because the GO fns were way too broad and cryptic.



# GO analysis: MBG & FBG on X and autosomes, per tissue -----------------------
# Replaces the "TO DO: GO analysis" section at the end of the C. hookeri SBG script.
# Same approach as the MAIN HEB script (section 16): eggNOG GO terms + clusterProfiler::enricher
# see: https://github.com/dadrasarmin/enrichment_analysis_for_non_model_organism
# Needs from above: z_head2, z_legs2, z_gonads2 (sex_bias + ChrType, scaffolds 1-18 only)

library(clusterProfiler)
library(ontologyIndex)
library(UpSetR)
library(ComplexUpset)   # both UpSetR and ComplexUpset have upset(), so call them with ::
# NOTE: clusterProfiler loads AnnotationDbi, which masks dplyr::select -> use dplyr::select below

## Paths ----
go_obo          <- "/nesi/nobackup/ga02470/annotation/go.obo"
CLI_EGGNOG_FILE <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/eggnog_whole_genomes/cli_annevo_gemoma_combined.emapper.annotations"  
GTF_CLI         <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/cli/cli_superscf_annevo_gemoma_combined.gtf"
file.exists(c(go_obo, CLI_EGGNOG_FILE, GTF_CLI))   # all TRUE

OUT_GO <- "./sex_bias_cli/GO_analysis"
dir.create(OUT_GO, showWarnings = FALSE, recursive = TRUE)


## Load GO ontology database ----
# The .obo file contains the full GO database with term IDs, names and relationships
if (!file.exists(go_obo)) download.file("https://purl.obolibrary.org/obo/go.obo", go_obo)

ontology <- get_ontology(
  file                    = go_obo,
  propagate_relationships = "is_a",
  extract_tags            = "everything",
  merge_equivalent_terms  = TRUE)   # collapse synonymous GO terms

cat("Ontology loaded:", length(ontology$id), "terms\n")
# 48332 terms

## Map eggNOG query IDs to count-table gene IDs ----
# eggNOG was run on proteins, so GeMoMa genes carry their transcript name
# (e.g. "bacillus_bacillus_rna-XM_063362518.1_R7") while the counts use gene_id "gene_N".
# ANNEVO genes already match after removing ".t1". Lookup is built from the GTF.
tx2gene_cli <- read_tsv(GTF_CLI, col_names = FALSE, comment = "#", quote = "",
                        col_types = cols(.default = "c")) %>%
  dplyr::filter(str_detect(X9, "transcript_id")) %>%
  transmute(tx_id   = str_remove(str_match(X9, 'transcript_id "([^"]+)"')[, 2], "\\.t\\d+$"),
            gene_id = str_match(X9, 'gene_id "([^"]+)"')[, 2]) %>%
  distinct(tx_id, .keep_all = TRUE)

# Replace transcript IDs with gene IDs (unchanged if no match, e.g. ANNEVO genes)
to_gene_id <- function(ids, lookup) coalesce(lookup$gene_id[match(ids, lookup$tx_id)], ids)


## Read eggNOG annotations ----
eggnog_cli <- read_tsv(CLI_EGGNOG_FILE, comment = "##", col_types = cols()) %>%
  dplyr::rename(query = `#query`) %>%
  mutate(gene = to_gene_id(str_remove(query, "\\.t\\d+$"), tx2gene_cli))

# Sanity check: proportion of tested genes that have an eggNOG hit (should be high, not ~0)
tested_genes <- unique(c(z_head2$gene_id, z_legs2$gene_id, z_gonads2$gene_id))
cat("Tested genes with an eggNOG hit:", round(mean(tested_genes %in% eggnog_cli$gene) * 100, 1), "%\n")
#69.3%

## Build GO term tables ----
# one row per GO term per gene
term2gene <- eggnog_cli %>%
  dplyr::filter(GOs != "-", !is.na(GOs)) %>%
  separate_rows(GOs, sep = ",") %>%
  dplyr::select(term = GOs, gene) %>%
  distinct()

# human-readable names for GO terms, deprecated terms removed
term2name <- term2gene %>%
  distinct(term) %>%
  mutate(name = ontology$name[term]) %>%
  drop_na() %>%
  dplyr::filter(!grepl("obsolete", name))

# keep term2gene and term2name consistent
term2gene <- term2gene %>% dplyr::filter(term %in% term2name$term)

# gene ID -> preferred gene name (keeps the ID when no name exists)
gene_names_cli <- eggnog_cli %>%
  transmute(gene, gene_name = na_if(Preferred_name, "-")) %>%
  drop_na() %>%
  distinct(gene, .keep_all = TRUE)

get_name <- function(ids) coalesce(gene_names_cli$gene_name[match(ids, gene_names_cli$gene)], ids)


## Over-representation analysis (ORA) ----
run_ora <- function(genes, background, label) {
  cat("Running ORA:", label, "- n genes:", length(genes), "\n")
  
  # Only run ORA if at least 5 genes in the set
  if (length(genes) < 5) {
    cat("  Skipping - too few genes\n")
    return(NULL)
  }
  
  # tests whether GO terms are over-represented in the gene set compared with the background
  enrich <- enricher(
    gene          = genes,
    TERM2GENE     = term2gene,
    TERM2NAME     = term2name,
    universe      = background,
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    pAdjustMethod = "BH",
    minGSSize     = 10,    # min genes in background for a term to be tested
    maxGSSize     = 200)   # exclude very broad terms with >200 background genes
  
  if (is.null(enrich) || nrow(enrich@result) == 0) {
    cat("  No enrichment results\n")
    return(NULL)
  }
  
  # Save results with readable gene names, e.g. "Six4/tsr/wg"
  enrich@result %>%
    mutate(gene_names = map_chr(geneID, ~ paste(unique(get_name(str_split(.x, "/")[[1]])), collapse = "/"))) %>%
    write.csv(file.path(OUT_GO, paste0(label, "_GO_ORA.csv")), row.names = FALSE)
  
  n_sig <- sum(enrich@result$p.adjust <= 0.05)
  cat("  Significant terms:", n_sig, "\n")
  
  # Plot if significant results
  if (n_sig > 0) {
    p <- dotplot(enrich, x = "GeneRatio", color = "p.adjust", orderBy = "x",
                 showCategory = 30, font.size = 9, label_format = 40) +
      ggtitle(gsub("_", " ", label))
    ggsave(file.path(OUT_GO, paste0(label, "_GO_dotplot.pdf")), p, width = 10, height = 8)
  }
  
  enrich
}


## Gene sets: tissue x sex bias x chromosome ----
# Background = all genes expressed (tested by DESeq2) in that tissue, X and autosomes together.
# Same background for MBG_X, MBG_A, FBG_X and FBG_A, so GO terms are comparable in the UpSet.
z_all <- bind_rows(z_gonads2 %>% mutate(Tissue = "Gonads"),
                   z_head2   %>% mutate(Tissue = "Head"),
                   z_legs2   %>% mutate(Tissue = "Legs")) %>%
  mutate(Chr   = if_else(ChrType == "X", "X", "A"),
         Class = paste0(case_when(sex_bias == "male-biased"   ~ "MBG",
                                  sex_bias == "female-biased" ~ "FBG",
                                  TRUE                        ~ "UBG"), "_", Chr))

# Check: genes per tissue x class
z_all %>% dplyr::count(Tissue, Class) %>% pivot_wider(names_from = Class, values_from = n)

classes <- c("MBG_X", "MBG_A", "FBG_X", "FBG_A")
tissues <- c("Gonads", "Head", "Legs")


## Run ORA for the 12 sets ----
go_sbg <- list()

for (tis in tissues) {
  bg <- z_all %>% dplyr::filter(Tissue == tis)   # all expressed genes in this tissue
  for (cl in classes) {
    genes <- bg %>% dplyr::filter(Class == cl) %>% pull(gene_id)
    label <- paste(tis, cl, sep = "_")
    go_sbg[[label]] <- run_ora(genes, bg$gene_id, label)
  }
}

saveRDS(go_sbg, file.path(OUT_GO, "go_results_SBG_tissue_ChrType.rds"))
#go_sbg <- readRDS(file.path(OUT_GO, "go_results_SBG_tissue_ChrType.rds"))


## Summary table and all significant terms ----
# Function to get significant GO terms from enrich object (same as MAIN script)
get_sig_terms <- function(enrich_obj) {
  if (is.null(enrich_obj)) return(character(0))
  enrich_obj@result %>% dplyr::filter(p.adjust <= 0.05) %>% pull(Description)
}

go_summary <- tibble(
  Set        = names(go_sbg),
  N_genes    = map_int(Set, function(s) {
    tis <- str_extract(s, "^[^_]+"); cl <- str_remove(s, "^[^_]+_")
    sum(z_all$Tissue == tis & z_all$Class == cl)
  }),
  N_sig_terms = map_int(go_sbg, ~ length(get_sig_terms(.x))))

go_summary
write_csv(go_summary, file.path(OUT_GO, "GO_summary_SBG_tissue_ChrType.csv"))

# One table with every significant term, for the results text / supplement
go_sig_all <- imap_dfr(go_sbg, function(e, s) {
  if (is.null(e)) return(NULL)
  e@result %>%
    dplyr::filter(p.adjust <= 0.05) %>%
    mutate(Tissue = str_extract(s, "^[^_]+"), Class = str_remove(s, "^[^_]+_"))
}) %>%
  mutate(gene_names = map_chr(geneID, ~ paste(unique(get_name(str_split(.x, "/")[[1]])), collapse = "/"))) %>%
  dplyr::select(Tissue, Class, ID, Description, GeneRatio, BgRatio, p.adjust, Count, gene_names)

write_csv(go_sig_all, file.path(OUT_GO, "GO_significant_terms_SBG_tissue_ChrType.csv"))


# UpSet of shared GO terms ----------------------------------------------------

## a. All 12 sets (UpSetR, as in MAIN section 16d) ----
sets_all <- map(go_sbg, get_sig_terms)

cat("Sig terms per set:\n")
print(lengths(sets_all))

# filter empty sets
sets_all <- sets_all[lengths(sets_all) > 0]
mat      <- fromList(sets_all)

set_order      <- paste(rep(tissues, each = 4), classes, sep = "_")
set_order_filt <- set_order[set_order %in% colnames(mat)]

pdf(file.path(OUT_GO, "upset_GO_SBG_tissue_ChrType.pdf"), width = 14, height = 8)
UpSetR::upset(
  mat,
  sets            = rev(set_order_filt),
  keep.order      = TRUE,
  order.by        = "freq",
  decreasing      = TRUE,
  mb.ratio        = c(0.6, 0.4),
  text.scale      = c(1.4, 1.2, 1, 1, 1.2, 1),
  point.size      = 2.5,
  line.size       = 0.8,
  mainbar.y.label = "Intersection size",
  sets.x.label    = "Significant GO terms",
  main.bar.color  = "steelblue"
)
dev.off()


## b. Four gene classes, bars coloured by tissue (ComplexUpset, as in MAIN section 16f) ----

tissue_cols <- c(Gonads = "#CC79A7", Head = "#009E73", Legs = "#E69F00")

# One row per GO term per tissue, TRUE/FALSE per gene class
go_class <- imap_dfr(go_sbg, ~ tibble(Description = get_sig_terms(.x)) %>% mutate(set = .y)) %>%
  mutate(Tissue = factor(str_extract(set, "^[^_]+"), levels = tissues),
         Class  = str_remove(set, "^[^_]+_"),
         value  = TRUE) %>%
  dplyr::select(-set) %>%
  distinct(Description, Tissue, Class, .keep_all = TRUE) %>%   # a name can occur twice under different GO IDs
  pivot_wider(names_from = Class, values_from = value, values_fill = FALSE)

# add classes with no significant terms as FALSE columns
for (cl in classes) if (!cl %in% colnames(go_class)) go_class[[cl]] <- FALSE

p_go_class <- ComplexUpset::upset(
  go_class,
  intersect   = rev(classes),                        # the 4 gene classes = the sets
  name        = NULL,
  labeller    = function(x) gsub("_", " ", x),       # MBG_X -> MBG X
  sort_sets   = FALSE,
  width_ratio = 0.2,
  base_annotations = list(
    "Shared GO terms" =
      intersection_size(counts = FALSE, mapping = aes(fill = Tissue)) +
      # one total above each bar
      geom_text(aes(label = after_stat(count), y = after_stat(count), group = 1),
                stat = "count", vjust = -0.4, size = 3.5) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
      scale_fill_manual(values = tissue_cols, name = NULL)
  ),
  set_sizes = upset_set_size() + ylab("GO terms"),
  themes    = upset_default_themes(text = element_text(size = 12))
)

ggsave(file.path(OUT_GO, "upset_GO_SBG_classes_by_tissue.pdf"), p_go_class, width = 9, height = 6)


