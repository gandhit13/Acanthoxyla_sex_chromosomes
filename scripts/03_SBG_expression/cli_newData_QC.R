library(DESeq2)
library(dplyr)
library(readr)
library(stringr)
library(ggplot2)
setwd("/nesi/nobackup/ga02470/rnaseq_map")

# Load raw clitarchus data ------------------------------------------------

raw_cli_counts <- read_delim("./counts/cli_gene_counts.txt",
                             delim = "\t",
                             comment = "#")

# clean-up the raw df

## get col names
bam_cols <- colnames(raw_cli_counts)[7:ncol(raw_cli_counts)]

## extract only bam names
new_names <- str_extract(bam_cols, "[A-Z]{3}-[A-Z]{2}-[A-Z]-[0-9]+")

## replace old col names with new ones
colnames(raw_cli_counts)[7:ncol(raw_cli_counts)] <- new_names

## clean Chr & strand columns
raw_cli_counts <- raw_cli_counts %>%
  mutate(
    Chr = map_chr(str_split(Chr, ";"), 1),
    Strand = map_chr(str_split(Strand, ";"), 1)
  )

## saving the cleaned counts file
write_tsv(
  raw_cli_counts,
  file.path(
    "/nesi/nobackup/ga02470/rnaseq_map/counts/2.eagle.acanthoxyla/cleaned",
    "cli_gene_counts_cleaned.tsv"))


# Table of raw counts per sample
sample_totals <- raw_cli_counts %>%
  select(-Geneid, -Chr, -Start, -End, -Strand, -Length) %>%
  summarise(across(everything(), sum))

sample_totals


# Subset data for CLM & CLF-TP ------------------------------------------------------

# subset data to get only CLM & CLF-TP
cli_counts <- raw_cli_counts %>%
  dplyr::select(matches("^(CLM-|CLF-TP-)"))

rownames(cli_counts) = raw_cli_counts$Geneid
cli_counts <- as.matrix(cli_counts)

# QC data for CLM & CLF-TP ------------------------------------------------------

# boxplot of raw counts per gene
pdf("./RNAseq_DC/intermediate_plots/cli_newData_geneCounts.pdf", 
    width = 12, height = 9)

boxplot(cli_counts, las = 2, names = colnames(cli_counts),
        main = "Raw read counts per gene", 
        ylab = "Counts", cex.lab = 0.7, cex.axis = 0.6)

dev.off()

# boxplot of raw counts per gene

logCounts <- log2(as.matrix(cli_counts) + 0.5)
colnames(logCounts) <- colnames(cli_counts) 
logCounts_list <- as.list(as.data.frame(logCounts))

pdf("./RNAseq_DC/intermediate_plots/cli_newData_log2geneCounts.pdf", width = 12, height = 9)
par(mar = c(12, 5, 4, 2))  
boxplot(logCounts_list, las = 2,
        cex.axis = 0.6, cex.names = 0.6,
        main = "Raw read counts per gene (log2 scale)")
dev.off()

# boxplot of raw total read counts
pdf("./RNAseq_DC/intermediate_plots/cli_newData_readCounts.pdf", width = 12, height = 9)

colSums(cli_counts) %>% barplot(., ylab="Reads mapped per sample",
                                las = 2, names = colnames(cli_counts),
                                cex.axis = 0.6, cex.names = 0.6,
                                main = "Raw read counts per sample")
dev.off()

write_tsv(sample_totals, "./RNAseq_DC/intermediate_df/cli_totalReadsPerSample.tsv")


# Create metadata CLM, CLF-TP ---------------------------------------------------
# could also make it manually if that's easier

col_data <- data.frame(
  sample = colnames(cli_counts)) %>%     
  mutate(
    sex = ifelse(str_starts(sample, "CLM"), "Male", "Female"),
    population = str_extract(sample, "(?<=CL[MF]-)[^-]+"),
    replicate  = str_extract(sample, "[0-9]+$"),
    tissue = case_when(
      str_detect(sample, "-O-") ~ "Ovaries",
      str_detect(sample, "-T-") ~ "Testes",
      str_detect(sample, "-M-") ~ "Midgut",
      str_detect(sample, "-H-") ~ "Head",
      str_detect(sample, "-L-") ~ "Legs",
      str_detect(sample, "-A-") ~ "Accessory_gland"
    ),
    repro_mode = "sexual"
  )

# save it first
write.table(col_data,
            file = "./RNAseq_DC/colData/cli_colData_CLM_CLF-TP.tsv",
            sep = "\t",
            row.names = TRUE,
            col.names = TRUE,
            quote = FALSE)

# Format metadata for DESeq2
## set rownames to samples 
rownames(col_data) <- col_data$sample
## REMOVE sample column (important)
col_data$sample <- NULL

# ensure columns and metadata align

rownames(col_data) <- col_data$sample
rownames(col_data)
cli_counts %>%  colnames


# PCA with DESeq2 ---------------------------------------------------------

# Make DESeq2 object
dds <- DESeqDataSetFromMatrix(countData = cli_counts,
                              colData = col_data,
                              design = ~ sex + tissue)

# vst transformation (stabilizes variance for PCA)

### rld <- rlogTransformation(dds) # this was taken too long so switched to vst which is faster & fine for PCA

vsd <-  vst(dds)

# Generate PCA plot

pca_colors <- c(
  "Male:Head"            = "#1f77b4",
  "Female:Head"          = "#ff7f0e",
  "Male:Legs"            = "#2ca02c",
  "Female:Legs"          = "#d62728",
  "Male:Midgut"          = "#9467bd",
  "Female:Midgut"        = "#8c564b",
  "Male:Testes"          = "#a2ddb1",
  "Female:Ovaries"       = "#e377c2",
  "Male:Accessory_gland" = "#7f7f7f"
)

p1 <- plotPCA(vsd, intgroup = c("sex", "tissue")) +
  geom_point(size = 4) +
  ggtitle("CLI sexual - All samples") +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11)
  ) +
  scale_color_manual(
    name = "Sex",
    values = pca_colors, 
    labels = c(
      "Female:Head"          = "Female Head",
      "Female:Legs"          = "Female Legs",
      "Female:Midgut"        = "Female Midgut",
      "Female:Ovaries"       = "Female Ovaries",
      "Male:Head"            = "Male Head",
      "Male:Legs"            = "Male Legs",
      "Male:Midgut"          = "Male Midgut",
      "Male:Testes"          = "Male Testes",
      "Male:Accessory_gland" = "Male Accessory gland"
    )
  )

ggsave(plot = p1,"./RNAseq_DC/results/PCA_CLI_allSamples.pdf", 
       width = 8, height = 6)



# Identify outliers from metadata -----------------------------------------

## Extract the PCA coordinates
pca_df <- plotPCA(vsd, intgroup = c("sex","tissue"), returnData = TRUE)

## Found that CLM-TP-M-1 is the outlier


# Redo PCA with outliers removed ----------------------------------------------


generate_cli_pca <- function(count_matrix, col_data, title,
                             outlier_samples = NULL) {
  
  # 1. Ensure columns and metadata align
  stopifnot(all(colnames(count_matrix) %in% rownames(col_data)))
  col_data <- col_data[colnames(count_matrix), , drop = FALSE]
  
  # 2. Create DESeq object
  dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData   = col_data,
    design    = ~ sex + tissue
  )
  
  # 3. Remove outliers if specified
  if (!is.null(outlier_samples)) {
    dds <- dds[, !(colnames(dds) %in% outlier_samples)]
  }
  
  # 4. Recompute vst AFTER removing outliers
  vsd <- vst(dds)
  
  # 5. Create combined grouping variable
  vsd$group <- paste(vsd$sex, vsd$tissue, sep = ":")
  
  # 6. Extract PCA data
  pca_df <- plotPCA(vsd, intgroup = "group", returnData = TRUE)
  percentVar <- round(100 * attr(pca_df, "percentVar"))
  
  # 7. Plot
  p <- ggplot(pca_df, aes(PC1, PC2, color = group)) +
    geom_point(size = 4) +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    ggtitle(title) +
    theme_bw(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 11)
    ) +
    scale_color_manual(
      name = "Tissues",
      values = c(
        "Male:Head"            = "#1f77b4",
        "Female:Head"          = "#ff7f0e",
        "Male:Legs"            = "#2ca02c",
        "Female:Legs"          = "#d62728",
        "Male:Midgut"          = "#9467bd",
        "Female:Midgut"        = "#8c564b",
        "Male:Testes"          = "#a2ddb1",
        "Female:Ovaries"       = "#e377c2",
        "Male:Accessory_gland" = "#7f7f7f"
      ),
      labels = c(
        "Female:Head"          = "Female Head",
        "Female:Legs"          = "Female Legs",
        "Female:Midgut"        = "Female Midgut",
        "Female:Ovaries"       = "Female Ovaries",
        "Male:Head"            = "Male Head",
        "Male:Legs"            = "Male Legs",
        "Male:Midgut"          = "Male Midgut",
        "Male:Testes"          = "Male Testes",
        "Male:Accessory_gland" = "Male Accessory gland"
      )
    )
  
  return(p)
}

# without CLM-TP-M-1
p2 <- generate_cli_pca(
  count_matrix = cli_counts,
  col_data = col_data,
  title = "CLI sexual - CLM-TP-M-1 outlier removed",
  outlier_samples = "CLM-TP-M-1"
)

ggsave(plot = p2, "./RNAseq_DC/results/PCA_CLI_outlierRemoved1.pdf", 
       width = 8, height = 6)

# without all male midguts
p3 <- generate_cli_pca(
  count_matrix = cli_counts,
  col_data = col_data,
  title = "CLI sexual - all male midguts removed",
  outlier_samples = c("CLM-TP-M-1", "CLM-CW-M-2", "CLM-HR-M-3")
)

ggsave(plot = p3, "./RNAseq_DC/results/PCA_CLI_outlierRemoved2.pdf", 
       width = 8, height = 6)

# without all midguts
p4 <- generate_cli_pca(
  count_matrix = cli_counts,
  col_data = col_data,
  title = "CLI sexual - all midguts removed",
  outlier_samples = c("CLM-TP-M-1", "CLM-CW-M-2", "CLM-HR-M-3",
                      "CLF-TP-M-1", "CLF-TP-M-2", "CLF-TP-M-3", 
                      "CLF-TP-M-4", "CLF-TP-M-5")
)

ggsave(plot = p4, "./RNAseq_DC/results/PCA_CLI_outlierRemoved3.pdf", 
       width = 8, height = 6)


# Remove outliers from df -------------------------------------------------

# subset data to get: CLM (sexual, midguts removed), CLF-TP (sexual)
# add lengths
filt_cli_counts <- raw_cli_counts %>%
  dplyr::select(Geneid, Chr, Start, End, Strand,Length, 
                matches("^(CLM-|CLF-TP-)")) %>% 
  dplyr::select(-c("CLM-TP-M-1", "CLM-CW-M-2", "CLM-HR-M-3",
                   "CLF-TP-M-1", "CLF-TP-M-2", "CLF-TP-M-3", 
                   "CLF-TP-M-4", "CLF-TP-M-5"))

rownames(filt_cli_counts) = raw_cli_counts$Geneid


# Subset data for CLM & CLF-CK ---------------------------------------------------

# subset data to get only CLM & CLF-CK
cli_counts2 <- raw_cli_counts %>%
  dplyr::select(Geneid, Chr, Start, End, Strand,Length, 
                matches("^(CLM-|CLF-TP-)"))  %>% 
  dplyr::select(-matches("-A-|-H-|-M-"))

rownames(cli_counts2) = raw_cli_counts$Geneid



# Metadata CLM, CLF-CK ----------------------------------------------------------

cli_counts2_filt <- raw_cli_counts %>%
  dplyr::select(matches("^(CLM-|CLF-TP-)"))  %>% 
  dplyr::select(-matches("-A-|-H-|-M-"))

col_data2 <- data.frame(
  sample = colnames(cli_counts2_filt)) %>%     
  mutate(
    sex = ifelse(str_starts(sample, "CLM"), "Male", "Female"),
    population = str_extract(sample, "(?<=CL[MF]-)[^-]+"),
    replicate  = str_extract(sample, "[0-9]+$"),
    tissue = case_when(
      str_detect(sample, "-O-") ~ "Ovaries",
      str_detect(sample, "-T-") ~ "Testes",
      str_detect(sample, "-L-") ~ "Legs",
    ),
    repro_mode = case_when(
      str_detect(sample, "CLM") ~ "Sexual",
      str_detect(sample, "CLF") ~ "Geographic_partheno"
    )
  )

# save it first
write.table(col_data2, 
            file = "./RNAseq_DC/colData/cli_colData_CLM_CLF-CK.tsv",
            sep = "\t",
            row.names = TRUE,
            col.names = TRUE,
            quote = FALSE)

# Format metadata for deseq2
rownames(col_data2) <- col_data2$sample

# REMOVE sample column (important)
col_data2$sample <- NULL


# PCA: CLM, CLF-CK --------------------------------------------------------

# need to make a metadata table
p5 <- generate_cli_pca(
  count_matrix = cli_counts2_filt,
  col_data = col_data2,
  title = "CLM, CLF-CK")

p5

ggsave(plot = p5, "./RNAseq_DC/results/PCA_CLM_CLF-CK.pdf", 
       width = 8, height = 6)

# Save df -----------------------------------------------------------------

write_tsv(sample_totals, "./RNAseq_DC/intermediate_df/counts_totalReadsPerSample.tsv")

write_tsv(filt_cli_counts, "./RNAseq_DC/intermediate_df/counts_CLM_CLF-TP.tsv")
write_tsv(cli_counts2, "./RNAseq_DC/intermediate_df/counts_CLM_CLF-CK.tsv")



# Saving raw counts of Clitarchus for only female sexual head, ovary -------------------------------------------

raw_cli_counts <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/counts/cli_gene_counts.txt",
                             delim = "\t",
                             comment = "#")

# clean-up the raw df

## get col names
bam_cols <- colnames(raw_cli_counts)[7:ncol(raw_cli_counts)]

## extract only bam names
new_names <- str_extract(bam_cols, "[A-Z]{3}-[A-Z]{2}-[A-Z]-[0-9]+")

## replace old col names with new ones
colnames(raw_cli_counts)[7:ncol(raw_cli_counts)] <- new_names

## clean Chr & strand columns
raw_cli_counts <- raw_cli_counts %>%
  mutate(
    Chr = map_chr(str_split(Chr, ";"), 1),
    Strand = map_chr(str_split(Strand, ";"), 1)
  )


# Clean and save df for sexual

cli_counts_sexual <- raw_cli_counts %>%
  dplyr::select(Geneid, Chr, Start, End, Strand,Length, 
                matches("^(CLM-|CLF-TP-)")) %>% 
  dplyr::select(-c("CLM-TP-M-1", "CLM-CW-M-2", "CLM-HR-M-3",
                   "CLF-TP-M-1", "CLF-TP-M-2", "CLF-TP-M-3", 
                   "CLF-TP-M-4", "CLF-TP-M-5"))

#write_tsv(cli_counts_sexual, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "cli_sexual_alltissues_gene_counts_cleaned.tsv"))

# Filtering out only ovary and head for female sexual

cli_counts_female <- raw_cli_counts %>%
  dplyr::select(Geneid, Chr, Start, End, Strand,Length, 
                matches("^(CLF-TP-O-|CLF-TP-L-)")) 

#write_tsv(cli_counts_female, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "cli_female_sexual_gene_counts_cleaned.tsv"))

# Clean and save df for geo partheno

cli_counts_partheno <- raw_cli_counts %>%
  dplyr::select(Geneid, Chr, Start, End, Strand,Length, 
                matches("^(CLF-CK-)"))

#write_tsv(cli_counts_partheno, file.path("/nesi/nobackup/ga02470/rnaseq_map/counts/cleaned", "cli_partheno_gene_counts_cleaned.tsv"))



