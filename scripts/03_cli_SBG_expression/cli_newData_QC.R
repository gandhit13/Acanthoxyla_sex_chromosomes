library(DESeq2)
library(dplyr)
library(readr)
library(stringr)
library(ggplot2)

setwd("/nesi/nobackup/ga02470/rnaseq_map")

# 1. Read counts ---------------------------------------------------------------

raw_counts <- read_delim("./counts_eagleNGI/cli_gene_counts.txt",
                         delim = "\t", comment = "#", show_col_types = FALSE)

## Shorten BAM paths to sample names ----
colnames(raw_counts)[7:ncol(raw_counts)] <-
  str_extract(colnames(raw_counts)[7:ncol(raw_counts)], "[A-Z]{3}-[A-Z]{2}-[A-Z]-[0-9]+")

## Keep sexual males (CLM) and sexual females (CLF-TP) ----
cli_counts <- raw_counts %>%
  select(Geneid, matches("^(CLM-|CLF-TP-)")) %>%
  column_to_rownames("Geneid") %>%
  as.matrix()


# 2. Sample metadata -----------------------------------------------------------

col_data <- tibble(sample = colnames(cli_counts)) %>%
  mutate(
    sex    = if_else(str_starts(sample, "CLM"), "Male", "Female"),
    tissue = case_when(
      str_detect(sample, "-O-") ~ "Ovaries",
      str_detect(sample, "-T-") ~ "Testes",
      str_detect(sample, "-H-") ~ "Head",
      str_detect(sample, "-L-") ~ "Legs",
      str_detect(sample, "-M-") ~ "Midgut",
      str_detect(sample, "-A-") ~ "Accessory gland"
    ),
    group = str_replace(paste(sex, tissue), "Male Testes", "Male Testis")
  ) %>%
  column_to_rownames("sample")

# 3. PCA function --------------------------------------------------------------

run_pca <- function(counts, meta, title) {
  meta <- meta[colnames(counts), , drop = FALSE]
  dds  <- DESeqDataSetFromMatrix(counts, meta, design = ~ group)
  vsd  <- vst(dds)
  
  pca_df <- plotPCA(vsd, intgroup = "group", returnData = TRUE)
  pct    <- round(100 * attr(pca_df, "percentVar"))
  
  ggplot(pca_df, aes(PC1, PC2, colour = group)) +
    geom_point(size = 4) +
    labs(x = paste0("PC1: ", pct[1], "% variance"),
         y = paste0("PC2: ", pct[2], "% variance"),
         colour = NULL, title = title) +
    theme_bw(base_size = 14)
}


# 4. PCA: all samples ----------------------------------------------------------

p_all <- run_pca(cli_counts, col_data, "C. hookeri - all samples")
p_all
#ggsave("./RNAseq_DC/RNAseq_QC/PCA_CLI_allSamples.pdf", p_all, width = 8, height = 6)


# 5. PCA: gonads, head and legs ------------------------------------------------

run_pca_six <- function(counts, cdata, title) {
  cdata <- cdata[colnames(counts), , drop = FALSE]   # match samples to counts
  cdata$tissue_grp <- dplyr::case_when(
    cdata$tissue %in% c("Testes", "Ovaries") ~ "Gonads",
    cdata$tissue == "Head" ~ "Head",
    cdata$tissue == "Legs" ~ "Legs")
  cdata$tissue_grp <- factor(cdata$tissue_grp, levels = c("Head", "Legs", "Gonads"))
  
  dds <- DESeqDataSetFromMatrix(counts, cdata, design = ~ 1)
  vsd <- vst(dds, blind = TRUE)
  pca <- plotPCA(vsd, intgroup = c("sex", "tissue_grp"), returnData = TRUE)
  pv  <- round(100 * attr(pca, "percentVar"))
  
  ggplot(pca, aes(PC1, PC2, colour = tissue_grp, shape = sex)) +
    geom_point(size = 3.5, alpha = 0.9) +
    scale_colour_manual(values = c(Head = "#0072B2", Legs = "#009E73", Gonads = "#D55E00"),
                        name = "Tissue") +
    scale_shape_manual(values = c(16, 17), name = "Sex") +
    labs(title = title,
         x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) +
     theme_bw(base_size = 13) +
    theme(axis.text  = element_text(colour = "black"),
          plot.title = element_text(face = "italic"))
}

## Plot ----
keep <- rownames(col_data)[col_data$tissue %in% c("Testes", "Ovaries", "Head", "Legs")]

p_six <- run_pca_six(cli_counts[, keep], col_data, "C. hookeri - gonads, head and legs")
p_six
#ggsave("./RNAseq_DC/RNAseq_QC/PCA_CLI_gonads_head_legs.pdf", p_six, width = 8, height = 6)




# Paths ------------------------------------------------------------------------
STAR_DIR <- "/nesi/nobackup/ga02470/rnaseq_map/cli"
FC_SUM   <- "/nesi/nobackup/ga02470/rnaseq_map/counts_eagleNGI/cli_gene_counts.txt.summary"
OUT      <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/RNAseq_QC/cli_read_stats.tsv"

keep_regex <- "^(CLM-HR-[THL]|CLF-TP-[OHL])-[0-9]+$"   # six groups only

# STAR alignment stats ---------------------------------------------------------
read_star <- function(f) {
  x <- read_delim(f, delim = "|", col_names = c("key", "value"),
                  trim_ws = TRUE, show_col_types = FALSE) %>%
    filter(!is.na(value)) %>%
    mutate(value = parse_number(value))
  get <- function(k) x$value[x$key == k]
  tibble(
    Sample            = str_extract(basename(f), "CL[MF]-[A-Z]{2}-[A-Z]-[0-9]+"),
    Input_read_pairs  = get("Number of input reads"),
    Unique_pct        = get("Uniquely mapped reads %"),
    Multi_pct         = get("% of reads mapped to multiple loci"),
    Too_many_loci_pct = get("% of reads mapped to too many loci")
  )
}

star <- list.files(STAR_DIR, pattern = "_to_cli_Log.final.out$", full.names = TRUE) %>%
  map_dfr(read_star) %>%
  filter(str_detect(Sample, keep_regex))

# featureCounts assignment stats -----------------------------------------------
fc <- read_tsv(FC_SUM, show_col_types = FALSE) %>%
  pivot_longer(-Status, names_to = "bam", values_to = "n") %>%
  mutate(Sample = str_extract(bam, "CL[MF]-[A-Z]{2}-[A-Z]-[0-9]+")) %>%
  filter(str_detect(Sample, keep_regex)) %>%
  group_by(Sample) %>%
  summarise(Assigned     = n[Status == "Assigned"],
            Assigned_pct = round(100 * Assigned / sum(n), 2),
            .groups = "drop")

# Combine ----------------------------------------------------------------------
stats <- star %>%
  left_join(fc, by = "Sample") %>%
  mutate(
    Sex    = if_else(str_starts(Sample, "CLM"), "Male", "Female"),
    Tissue = case_when(str_sub(Sample, 8, 8) == "O" ~ "Ovaries",
                       str_sub(Sample, 8, 8) == "T" ~ "Testes",
                       str_sub(Sample, 8, 8) == "H" ~ "Head",
                       str_sub(Sample, 8, 8) == "L" ~ "Legs")
  ) %>%
  select(Sex, Tissue, Sample, Input_read_pairs, Unique_pct, Multi_pct,
         Too_many_loci_pct, Assigned, Assigned_pct) %>%
  arrange(Sex, Tissue, Sample)

stats
write_tsv(stats, OUT)



