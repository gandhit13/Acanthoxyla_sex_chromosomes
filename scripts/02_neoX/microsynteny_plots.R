library(gggenomes)
library(dplyr)
library(readr)
library(ggplot2)
library(stringr)

setwd("/nesi/nobackup/ga02470/mcscan/01_all13")


# 1. Load bed files -------------------------------------------------------

read_mcscan_bed <- function(filepath, genome_id){
 
  # read .bed6 files
  read_tsv(filepath, 
           col_names = c("seq_id", "start", "end", "feat_id", "score_bed", "strand"),
           col_type = "ciccic",
           comment = "#") %>% 
    mutate(start = start + 1L, #convert to 1-based for gggenomes 
           genome_id = genome_id,
           type = "gene") 
}


# Load A1, B bed files
bed_B1 <- read_mcscan_bed("axi_B1_AGcombined_NoUnloc.bed", "axi_B1")
bed_A <- read_mcscan_bed("axi_A_AGcombined_NoUnloc.bed", "axi_A")

# Filter rows to X/neoX
genes_B1 <- bed_B1 %>% filter(str_detect(seq_id, "^chr02"))
genes_A <- bed_A %>% filter(str_detect(seq_id, "^chr02"))

# How many homologs retained
cat("chr02 genes — B1:", nrow(genes_B1), "  A:", nrow(genes_A), "\n")
  ## chr02 genes — B1: 3045   A: 6474 


# 2. Load .anchors.simple, filter to chr02_B blocks -----------------------

# .anchors.simple has no header, one block per line:
# ref_start_gene  ref_end_gene  qry_start_gene  qry_end_gene  score  orientation

simple_raw <- read_tsv("axi_B2_AGcombined_NoUnloc.axi_A_AGcombined_NoUnloc.anchors.simple",
                       col_names = c("ref_s", "ref_e", "qry_s", "qry_e", "score", "orient"),
                       col_types = "ccccic", comment = "#")

# Retain only syntenic blocks on X/neoX, removing intrachromosomal rearrangements
blocks_chr02 <- simple_raw %>% 
  filter(str_detect(ref_s, "^chr02"),
         str_detect(qry_s, "^chr02"))

# How many inverted, collinear, total syntenic blocks
cat("chr02↔chr02 blocks:", nrow(blocks_chr02), "\n") ## 17
cat("collinear (+):", sum(blocks_chr02$orient == "+"), "\n") ## 8
cat("inverted (-):", sum(blocks_chr02$orient == "-"), "\n") ## 7


# 3. Connect anchor gene names to gene coordinates ------------------------


# Plot --------------------------------------------------------------------



# Read pre-resolved files from Python
links    <- read_tsv("axi_chr02_links.tsv")
genes_B2 <- read_tsv("axi_chr02_genes_B2.tsv")
genes_A  <- read_tsv("axi_chr02_genes_A.tsv")

# Chromosome length track
seqs <- bind_rows(genes_B2, genes_A) |>
  group_by(seq_id, genome_id) |>
  summarise(start = 1L, end = max(end), .groups = "drop")

# Plot — identical to before, no changes needed here
p <- gggenomes(
  seqs  = seqs,
  genes = bind_rows(genes_B1, genes_A),
  links = links
) +
  geom_seq() +
  geom_seq_label(size = 3.5, fontface = "bold") +
  geom_gene(aes(fill = genome_id, colour = genome_id), size = 3) +
  geom_link(aes(fill = strand, alpha = log10(score + 1)), colour = NA) +
  scale_fill_manual(
    values = c("+" = "#2980b9", "-" = "#e74c3c",
               "axi_B2" = "#2c3e50", "axi_A" = "#7f8c8d"),
    labels = c("+" = "Collinear", "-" = "Inverted",
               "axi_B2" = "axi B2", "axi_A" = "axi A"),
    name = NULL
  ) +
  scale_colour_manual(
    values = c("axi_B2" = "#2c3e50", "axi_A" = "#7f8c8d"),
    guide  = "none"
  ) +
  scale_alpha_continuous(range = c(0.25, 0.85), name = "Block score (log10)") +
  labs(
    title    = "axi chr02: B2 vs A — syntenic blocks",
    subtitle = paste0(sum(links$strand == "+"), " collinear  |  ",
                      sum(links$strand == "-"), " inverted")
  ) +
  theme_gggenomes_clean(base_size = 11) +
  theme(legend.position = "bottom")

p






