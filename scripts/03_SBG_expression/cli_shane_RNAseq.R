library(DESeq2)
library(dplyr)
library(readr)
library(stringr)
library(ggplot2)
setwd("/nesi/nobackup/ga02470/rnaseq_map")

# Load Shane's RNA-seq data -----------------------------------------------

raw_cli_shane_counts <- read_delim("./counts/cli_shane_gene_counts.txt",
                             delim = "\t",
                             comment = "#")

# clean-up the raw df

## get col names
bam_cols <- colnames(raw_cli_shane_counts)[7:ncol(raw_cli_shane_counts)]

## extract only bam names - this regex is specific to the files
new_names <- str_extract(bam_cols, "[A-Z]{3}_[A-Z]{2}_5[0-9]+")

## replace old col names with new ones
colnames(raw_cli_shane_counts)[7:ncol(raw_cli_shane_counts)] <- new_names

# subset data to get only Geneid and counts
cli_shane_counts <- raw_cli_shane_counts %>% 
  dplyr::select(matches("CLH")) %>% 
  as.matrix()

rownames(cli_shane_counts) = raw_cli_shane_counts$Geneid


# Visualise data ----------------------------------------------------------

# boxplot of raw counts per gene
pdf("./RNAseq_DC/intermediate_plots/cli_shaneData_geneCounts.pdf", width = 12, height = 9)

boxplot(cli_shane_counts, las = 2, names = colnames(cli_shane_counts),
        main = "Raw read counts per gene", 
        ylab = "Counts", cex.lab = 0.7, cex.axis = 0.6)

dev.off()

# boxplot of raw counts per gene

logCounts <- log2(as.matrix(cli_shane_counts) + 0.5)
colnames(logCounts) <- colnames(cli_shane_counts) 
logCounts_list <- as.list(as.data.frame(logCounts))

pdf("./RNAseq_DC/intermediate_plots/cli_shaneData_log2geneCounts.pdf", width = 12, height = 9)
par(mar = c(12, 5, 4, 2))  
boxplot(logCounts_list, las = 2,
        cex.axis = 0.6, cex.names = 0.6)
dev.off()

# boxplot of raw total read counts
pdf("./RNAseq_DC/intermediate_plots/cli_shaneData_readCounts.pdf", width = 12, height = 9)

colSums(cli_shane_counts) %>% barplot(., ylab="Reads mapped per sample",
                                las = 2, names = colnames(cli_shane_counts),
                                cex.axis = 0.6, cex.names = 0.6,
                                main = "Raw read counts per sample (Shane data")
dev.off()


# Combine Shane's CLI data with new CLI data ------------------------------

cli_combined <- cbind(cli_counts, cli_shane_counts)
dim(cli_combined)


# Update metadata ---------------------------------------------------------

# Load cli metadata
col_data <-  read.table(file = "./RNAseq_DC/colData/cli_colData_allSamples.tsv",
                        header = TRUE)

# Add col for batch
col_data$batch <- "1_new"

# Create metadata for Shane data
shane_sample <- data.frame(
  sex = "Male", population = "TP", replicate = 1:5, tissue = "Legs",
  repro_mode = "sexual", batch = "2_shane"
)

rownames(shane_sample) <- colnames(cli_shane_counts)

# Combine metadata
col_data_combined <- rbind(col_data, shane_sample)


# PCA with DESeq2 ---------------------------------------------------------

# Make DESeq2 object
dds <- DESeqDataSetFromMatrix(countData = cli_combined,
                              colData = col_data_combined,
                              design = ~ batch + sex + tissue)

# vst transformation (stabilizes variance for PCA)
vsd <-  vst(dds)

# PCA plot of old and new RNA-seq data
p_cli_combined <-  plotPCA(vsd, intgroup = c("batch", "sex", "tissue"))+
  geom_point(size = 2) +
  ggtitle("CLI sexual - New library (all tissues) and Shane's library (leg)") +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11)
  ) +
  labs(color = "Batch, Sex, Tissue")
  
ggsave(plot = p_cli_combined,"./RNAseq_DC/results/PCA_CLI_allSamples_and_shaneSamples.pdf", 
       width = 8, height = 6)




