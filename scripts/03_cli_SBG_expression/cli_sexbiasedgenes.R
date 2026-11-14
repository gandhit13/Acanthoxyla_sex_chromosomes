library(dplyr)
library(tidyverse)
library(DESeq2)
library(purrr)
library(ggstatsplot)

setwd("/nesi/nobackup/ga02470/sex_chromosome/cli_sbg_expression")

# Input count matrix ------------------------------------------------------

raw_cli <- read_delim(file = "/nesi/nobackup/ga02470/sex_chromosome/cli_sbg_expression/intermediate_df/counts_CLM_CLF-TP.tsv",
                       delim = "\t", comment = "#")

## Clean the Chr column
raw_cli <- raw_cli %>% mutate(Chr = map_chr(str_split(Chr, ";"), 1))
## Clean the Strand column
raw_cli <- raw_cli %>% mutate(Strand = map_chr(str_split(Strand, ";"), 1))

# Counts for CLM, CLF_TP (sexual)
raw_cli_TP <- raw_cli %>%
  dplyr::select(Geneid, Chr, Start, End, Strand,Length, 
                matches("^(CLM-|CLF-TP-)"))

head(raw_cli_TP)
#write.table(raw_cli_TP, file = "intermediate_df/counts_CLM_CLF-TP_clean.tsv", row.names=F, quote=F, sep='\t')

## Set geneID as row names and remove annotation columns
counts_cli_TP <- raw_cli_TP %>% 
  select(-c(Chr, Start, End, Length, Strand)) 


counts_cli_TP <- counts_cli_TP %>% 
  as.data.frame() %>% 
  column_to_rownames(var = "Geneid") %>% 
  dplyr::select(-matches("-A-"))

head(counts_cli_TP)
colnames(counts_cli_TP)
rownames(counts_cli_TP) %>% head


# Input colData -----------------------------------------------------------

colData_cli_TP <- data.frame(
  sample = colnames(counts_cli_TP)) %>%     
  mutate(
    sex = ifelse(str_starts(sample, "CLM"), "Male", "Female"),
    tissue = case_when(
      str_detect(sample, "-O-") ~ "Ovaries",
      str_detect(sample, "-T-") ~ "Testes",
      str_detect(sample, "-H-") ~ "Head",
      str_detect(sample, "-L-") ~ "Legs"
    ),
    repro_mode = "sexual"
  )

# Set rownames of colData as sample
colData_cli_TP <- colData_cli_TP %>% column_to_rownames("sample")
colData_cli_TP


# Sex-biased DGE - Head ---------------------------------------------------

# Subset df
colData_cli_TP_head <- colData_cli_TP %>% filter(tissue == "Head")
counts_cli_TP_head <- counts_cli_TP[, rownames(colData_cli_TP_head)]

# Keep genes expressed in at least 4 samples of either sex
# Using OR (|) so sex-limited genes (0 in one sex, expressed in other) are retained
female_samples <- rownames(colData_cli_TP_head[colData_cli_TP_head$sex == "Female", ])
male_samples <- rownames(colData_cli_TP_head[colData_cli_TP_head$sex == "Male", ])

keep <- rowSums(counts_cli_TP_head[, female_samples] > 0) >= 4 |
  rowSums(counts_cli_TP_head[, male_samples] > 0) >= 4

counts_cli_TP_head_filtered <- counts_cli_TP_head[keep, ]

# Count genes pre and post filter
cat("Genes before pre-filter:", nrow(counts_cli_TP_head), "\n") ## 36,355 
cat("Genes after pre-filter:", nrow(counts_cli_TP_head_filtered), "\n") ## 16,424 
cat("Genes removed:", nrow(counts_cli_TP_head) - nrow(counts_cli_TP_head_filtered), "\n") ## 19,931

# Create deseq2 object
dds_head <- DESeqDataSetFromMatrix(countData = counts_cli_TP_head_filtered,
                                   colData = colData_cli_TP_head,
                                   design = ~ sex)

# Set reference sex as Female
dds_head$sex <- relevel(dds_head$sex, ref = "Female")

# Run DESeq2
dds_head <- DESeq(dds_head)

# QC: PCA
vsd_head <- vst(dds_head, blind = TRUE)
plotPCA(vsd_head, intgroup = "sex")

# Get base mean expression of male and female samples
bm_head <- sapply(levels(dds_head$sex),
                  function(lvl) rowMeans(counts(dds_head, normalized=TRUE)[, dds_head$sex == lvl]))

# Results with log2FC threshold (padj<0.05)
res_head <- results(dds_head, alpha = 0.05)
summary(res_head)

# Combine results with bm per sex
z_head <- cbind(gene_id = rownames(res_head), bm_head, as.data.frame(res_head))

# Adjust for pvalue==1 (zero variance) to ensure genes are not treated as false-positives
z_head$padj[!is.na(z_head$padj) & z_head$pvalue == 1] <- 1

# Remove genes with low counts/outliers which have padj = NA
z_head <- z_head[complete.cases(z_head), ]
cat("Genes in final results table:", nrow(z_head), "\n") ## 14,676

# Classify sex-bias
z_head$sex_bias <- "unbiased"
z_head$sex_bias[z_head$log2FoldChange < -2 & z_head$padj < 0.05] <- "female-biased"
z_head$sex_bias[z_head$log2FoldChange > 2 & z_head$padj < 0.05] <- "male-biased"
table(z_head$sex_bias)

##female-biased   male-biased      unbiased 
##222           168         12805

write.table(z_head, file="./clitarchus_SBG/DEG_MvF_head_cli_sexual.tsv", sep = "\t", quote=F, row.names=F)

# How many sex-biased genes
z_head %>% filter(sex_bias == "female-biased") %>% nrow() #220
z_head %>% filter(sex_bias == "male-biased") %>% nrow() #168
z_head %>% filter(sex_bias == "unbiased") %>% nrow() #12805


# Sex-biased DGE - Legs ---------------------------------------------------------

# Subset df
colData_cli_TP_legs <- colData_cli_TP %>% filter(tissue == "Legs")
counts_cli_TP_legs <- counts_cli_TP[, rownames(colData_cli_TP_legs)]

# Keep genes expressed in at least 4 samples of either sex
# Using OR (|) so sex-limited genes (0 in one sex, expressed in other) are retained
female_samples <- rownames(colData_cli_TP_legs[colData_cli_TP_legs$sex == "Female", ])
male_samples <- rownames(colData_cli_TP_legs[colData_cli_TP_legs$sex == "Male",   ])

keep <- rowSums(counts_cli_TP_legs[, female_samples] > 0) >= 4 |
  rowSums(counts_cli_TP_legs[, male_samples]   > 0) >= 4

counts_cli_TP_legs_filtered <- counts_cli_TP_legs[keep, ]

# Count genes pre and post filter
cat("Genes before pre-filter:", nrow(counts_cli_TP_legs), "\n") ## 36,355 
cat("Genes after pre-filter:", nrow(counts_cli_TP_legs_filtered), "\n") ## 15,968    
cat("Genes removed:", nrow(counts_cli_TP_legs) - nrow(counts_cli_TP_legs_filtered), "\n") ## 20,387   

# Create deseq2 object
dds_legs <- DESeqDataSetFromMatrix(countData = counts_cli_TP_legs_filtered,
                                   colData = colData_cli_TP_legs,
                                   design = ~ sex)

# Set reference sex as Female
dds_legs$sex <- relevel(dds_legs$sex, ref = "Female")

# Run DESeq2
dds_legs <- DESeq(dds_legs)

# QC: PCA
vsd_legs <- vst(dds_legs, blind = TRUE)
plotPCA(vsd_legs, intgroup = "sex")

# Get base mean expression of male and female samples
bm_legs <- sapply(levels(dds_legs$sex),
                  function(lvl) rowMeans(counts(dds_legs, normalized=TRUE)[, dds_legs$sex == lvl]))

# Results with log2FC threshold (padj<0.05)
res_legs <- results(dds_legs, alpha = 0.05)
summary(res_legs)

# Combine results with bm per sex
z_legs <- cbind(gene_id = rownames(res_legs), bm_legs, as.data.frame(res_legs))

# Adjust for pvalue==1 (zero variance) to ensure genes are not treated as false-positives
z_legs$padj[!is.na(z_legs$pvalue) & z_legs$pvalue == 1] <- 1

# Remove genes with low counts/outliers which have padj = NA
z_legs <- z_legs[complete.cases(z_legs), ]
cat("Genes in final results table:", nrow(z_legs), "\n") ## 16,181

# Classify sex-bias
z_legs$sex_bias <- "unbiased"
z_legs$sex_bias[z_legs$log2FoldChange >  2 & z_legs$padj < 0.05] <- "male-biased"
z_legs$sex_bias[z_legs$log2FoldChange < -2 & z_legs$padj < 0.05] <- "female-biased"

table(z_legs$sex_bias)

##female-biased   male-biased      unbiased 
##203           569         14827

write.table(z_legs, file="./clitarchus_SBG/DEG_MvF_legs_cli_sexual.tsv", sep = "\t", quote=F, row.names=F)

# How many sex-biased genes
z_legs %>% filter(sex_bias == "female-biased") %>% nrow() #203
z_legs %>% filter(sex_bias == "male-biased") %>% nrow() #569
z_legs %>% filter(sex_bias == "unbiased") %>% nrow() #14827

# Sex-biased DGE - Gonads ---------------------------------------------------------

# Subset df
colData_cli_TP_gonads <- colData_cli_TP %>% filter(tissue %in% c("Ovaries", "Testes"))
counts_cli_TP_gonads <- counts_cli_TP[, rownames(colData_cli_TP_gonads)]

# Keep genes expressed in at least 4 samples of either sex
# Using OR (|) so sex-limited genes (0 in one sex, expressed in other) are retained
female_samples <- rownames(colData_cli_TP_gonads[colData_cli_TP_gonads$sex == "Female", ])
male_samples <- rownames(colData_cli_TP_gonads[colData_cli_TP_gonads$sex == "Male",   ])

keep <- rowSums(counts_cli_TP_gonads[, female_samples] > 0) >= 4 |
  rowSums(counts_cli_TP_gonads[, male_samples]   > 0) >= 4

counts_cli_TP_gonads_filtered <- counts_cli_TP_gonads[keep, ]

# Count genes pre and post filter
cat("Genes before pre-filter:", nrow(counts_cli_TP_gonads), "\n") ## 36,355 
cat("Genes after pre-filter:", nrow(counts_cli_TP_gonads_filtered), "\n") ## 17,425 
cat("Genes removed:", nrow(counts_cli_TP_gonads) - nrow(counts_cli_TP_gonads_filtered), "\n") ## 18,930    

# Create deseq2 object
dds_gonads <- DESeqDataSetFromMatrix(countData = counts_cli_TP_gonads_filtered,
                                   colData = colData_cli_TP_gonads,
                                   design = ~ sex)

# Set reference sex as Female
dds_gonads$sex <- relevel(dds_gonads$sex, ref = "Female")

# Run DESeq2
dds_gonads <- DESeq(dds_gonads)

# QC: PCA
vsd_gonads <- vst(dds_gonads, blind = TRUE)
plotPCA(vsd_gonads, intgroup = "sex")

# Get base mean expression of male and female samples
bm_gonads <- sapply(levels(dds_gonads$sex),
                  function(lvl) rowMeans(counts(dds_gonads, normalized=TRUE)[, dds_gonads$sex == lvl]))

# Results with log2FC threshold (padj<0.05)
res_gonads <- results(dds_gonads, alpha = 0.05)
summary(res_gonads)

# Combine results with bm per sex
z_gonads <- cbind(gene_id = rownames(res_gonads), bm_gonads, as.data.frame(res_gonads))

# Adjust for pvalue==1 (zero variance) to ensure genes are not treated as false-positives
z_gonads$padj[!is.na(z_gonads$pvalue) & z_gonads$pvalue == 1] <- 1

# Remove genes with low counts/outliers which have padj = NA
z_gonads <- z_gonads[complete.cases(z_gonads), ]
cat("Genes in final results table:", nrow(z_gonads), "\n") ## 17,197 

# Classify sex-bias
z_gonads$sex_bias <- "unbiased"
z_gonads$sex_bias[z_gonads$log2FoldChange > 2 & z_gonads$padj < 0.05] <- "male-biased"
z_gonads$sex_bias[z_gonads$log2FoldChange < -2 & z_gonads$padj < 0.05] <- "female-biased"

table(z_gonads$sex_bias)

##female-biased   male-biased      unbiased 
##2409          2955         11833 

# Save results
write.table(z_gonads, file="./clitarchus_SBG/DEG_MvF_gonads_cli_sexual.tsv", sep = "\t", quote=F, row.names=F)

# How many sex-biased genes
z_gonads %>% filter(sex_bias == "female-biased") %>% nrow() #2409
z_gonads %>% filter(sex_bias == "male-biased") %>% nrow() #2955
z_gonads %>% filter(sex_bias == "unbiased") %>% nrow() #11833


# Distribution in X vs autosomes ------------------------------------------

# Annotate genes with chromosome type (also removing scf that are not X, 18 superscf)
x_scaffold_cli <- "scaffold_2"
scaffolds_1_18 <- paste0("scaffold_", 1:18)

raw_cli_TP <- read_tsv(file = "/nesi/nobackup/ga02470/sex_chromosome/cli_sbg_expression/intermediate_df/counts_CLM_CLF-TP.tsv") %>%
  mutate(Chr = map_chr(str_split(Chr, ";"), 1))

annot_chr <- raw_cli_TP %>%
  mutate(ChrType = ifelse(Chr %in% x_scaffold_cli, "X", "Autosome")) %>%
  filter(Chr %in% scaffolds_1_18) %>%
  select(Geneid, ChrType)

nrow(annot_chr)   # should be ~35,654

# N genes in whole assembly vs 18 superscf
raw_cli_TP %>% summarise(n_genes = n()) ## 36,355
raw_cli_TP %>% filter(Chr %in% scaffolds_1_18) %>% summarise(n_genes = n()) ## 35,654

# Join annotations with DGE table
z_head <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/clitarchus_SBG/DEG_MvF_head_cli_sexual.tsv")
z_legs <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/clitarchus_SBG/DEG_MvF_legs_cli_sexual.tsv")
z_gonads <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/clitarchus_SBG/DEG_MvF_gonads_cli_sexual.tsv")

z_head2 <- z_head %>% inner_join(annot_chr, by = c("gene_id" = "Geneid"))
z_legs2 <- z_legs %>% inner_join(annot_chr, by = c("gene_id" = "Geneid"))
z_gonads2 <- z_gonads %>% inner_join(annot_chr, by = c("gene_id" = "Geneid"))

# Quick check to make sure all three sex_bias categories are present
table(z_head2$sex_bias, z_head2$ChrType)
table(z_legs2$sex_bias, z_legs2$ChrType)
table(z_gonads2$sex_bias, z_gonads2$ChrType)

# Percentage of sex-biased genes out of total expressed genes (pvadj<0.05)
calc_perc <- function(df){
  df %>% group_by(ChrType, sex_bias) %>% 
    summarise(n = n(), .groups = "drop") %>% 
    group_by(ChrType) %>% 
    mutate(sum_Ngenes = sum(n), perc = (n/sum_Ngenes)*100)
}

calc_perc(z_head2)
calc_perc(z_legs2)
calc_perc(z_gonads2)

# N of total genes 
total_head <- results(dds_head) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  inner_join(annot_chr, by = c("gene_id" = "Geneid"))

total_head %>% dplyr::count(ChrType)

total_legs <- results(dds_legs) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  inner_join(annot_chr, by = c("gene_id" = "Geneid"))

total_legs %>% dplyr::count(ChrType)


total_gonads <- results(dds_gonads) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  inner_join(annot_chr, by = c("gene_id" = "Geneid"))

total_gonads %>% dplyr::count(ChrType)


# Summarize proportions in each category by ChrType
prepare_plot_df <- function(df) {
  df %>%
    group_by(ChrType, sex_bias) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(ChrType) %>%
    mutate(
      prop     = n / sum(n),
      sex_bias = factor(sex_bias, levels = c("male-biased", "unbiased", "female-biased")),
      ChrType  = factor(ChrType,  levels = c("Autosome", "X"))
    )
}

plot_head <- prepare_plot_df(z_head2) %>% mutate(Tissue = "Head")
plot_legs <- prepare_plot_df(z_legs2) %>% mutate(Tissue = "Legs")
plot_gonads <- prepare_plot_df(z_gonads2) %>% mutate(Tissue = "Gonads")


# Combine into a single df for plotting
plot_all <- bind_rows(plot_head, plot_legs, plot_gonads) %>%
  mutate(Tissue = factor(Tissue, levels = c("Gonads", "Head", "Legs")))

# Plot
ggplot(plot_all, aes(x = prop, y = ChrType, fill = sex_bias)) +
  geom_bar(stat = "identity", position = "stack",
           color = "black", linewidth = 0.3, width = 0.7) +
  facet_grid(Tissue ~ ., switch = "y") +
  scale_fill_manual(
    values = c(
      "male-biased"   = "#2166AC",
      "unbiased"      = "grey85",
      "female-biased" = "#B2182B"
    ),
    labels = c("Male-biased", "Unbiased", "Female-biased")
  ) +
  scale_x_continuous(
    expand = c(0, 0),
    limits = c(0, 1.02),
    labels = scales::percent_format(accuracy = 1)
  ) +
  scale_y_discrete(labels = c("Autosome" = "A", "X" = "X")) +
  labs(
    x    = "Proportion of sex-biased genes",
    y    = "",
    fill = "",
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.text.y.left  = element_text(face = "bold", size = 11, angle = 0, hjust = 1),
    strip.background   = element_blank(),
    strip.placement    = "outside",
    axis.text.y        = element_text(face = "bold", size = 11),
    axis.text.x        = element_text(face = "bold"),
    axis.title.x       = element_text(face = "bold"),
    axis.line          = element_line(linewidth = 0.4),
    legend.position    = "right",
    legend.title       = element_blank(),
    legend.text        = element_text(size = 10, face = "bold"),
    legend.background  = element_rect(color = "black", linewidth = 0.4),
    legend.margin      = margin(5, 8, 5, 8),
    legend.key.size    = unit(0.5, "cm"),
    plot.title         = element_text(face = "bold", hjust = 0.5, size = 13),
    panel.spacing      = unit(0.8, "lines")
  )

ggsave("./clitarchus_SBG/sex_bias_cli_sexual.pdf", width = 9, height = 6)


# Sex-biased genes on autosomes -------------------------------------------

# Extract chromosome information from raw counts
raw_cli <- raw_cli %>%
  mutate(Chr = map_chr(str_split(Chr, ";"), 1))

# Annotate sex-biased genes df and select scf 1,3-18
z_head3 <- z_head %>% inner_join(raw_cli, by = c("gene_id" = "Geneid"))  %>%
  filter(!is.na(Chr), Chr %in% c("scaffold_1", paste0("scaffold_", 3:18)))

z_legs3 <- z_legs %>% inner_join(raw_cli, by = c("gene_id" = "Geneid"))  %>%
  filter(!is.na(Chr), Chr %in% c("scaffold_1", paste0("scaffold_", 3:18)))

z_gonads3 <- z_gonads %>% inner_join(raw_cli, by = c("gene_id" = "Geneid"))  %>%
  filter(!is.na(Chr), Chr %in% c("scaffold_1", paste0("scaffold_", 3:18)))

# Function to summarise proportions per autosome
summary_autosomes <- function(df){ 
  df %>%
    group_by(Chr, sex_bias) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(Chr) %>%
    mutate(total = sum(n), perc = (n / total) * 100)
}

head_sbg_auto <- summary_autosomes(z_head3) %>% filter(!is.na(sex_bias))
legs_sbg_auto <- summary_autosomes(z_legs3) %>% filter(!is.na(sex_bias))
gonads_sbg_auto <- summary_autosomes(z_gonads3) %>% filter(!is.na(sex_bias))
gonads_sbg_auto$Chr


# Plot - gonad autosomes

gonads_sbg_auto <- gonads_sbg_auto %>%
  mutate(Chr = factor(Chr, levels = paste0("scaffold_", 1:18)))

ggplot(gonads_sbg_auto %>% filter(!is.na(sex_bias)), 
       aes(x = Chr, y = perc, fill = sex_bias)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  geom_text(aes(label = ifelse(perc > 5, paste0(round(perc), "%"), "")),
            position = position_stack(vjust = 0.5),
            size = 3, color = "white", fontface = "bold") +
  scale_fill_manual(
    values = c(
      "male-biased"   = "#2166AC",
      "unbiased"      = "grey85",
      "female-biased" = "#B2182B"
    ),
    labels = c("Female-biased", "Male-biased", "Unbiased")
  ) +
  scale_x_discrete(labels = function(x) gsub("scaffold_", "chr", x),
                   na.translate = FALSE) +
  scale_y_continuous(expand = c(0, 0),
                     limits = c(0, 101),
                     breaks = seq(0, 100, 25)) +
  coord_flip() +
  labs(x = "", y = "% of genes", fill = NULL,  # fill = NULL removes legend title space
       title = "Proportion of sex-biased genes per autosome (gonads)") +
  theme_bw() +
  theme(
    axis.text.x        = element_text(face = "bold", size = 10),
    axis.text.y        = element_text(face = "bold", size = 10),
    axis.line          = element_line(linewidth = 0.4),
    legend.position    = "right",
    legend.title       = element_blank(),   # removes legend title completely
    legend.text        = element_text(size = 10, face = "bold"),
    legend.background  = element_rect(color = "black", linewidth = 0.4),
    legend.margin      = margin(5, 8, 5, 8),
    legend.key.size    = unit(0.5, "cm"),
    plot.title         = element_text(face = "bold", hjust = 0.5, size = 13),
    panel.grid.major.y = element_blank()
  )

ggsave("./clitarchus_SBG/auto_sex_bias_cli_sexual_gonads.pdf", width = 9, height = 6)


# Plot - head autosomes

head_sbg_auto <- head_sbg_auto %>%
  mutate(Chr = factor(Chr, levels = paste0("scaffold_", 1:18)))

ggplot(head_sbg_auto %>% filter(!is.na(sex_bias)), 
       aes(x = Chr, y = perc, fill = sex_bias)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  geom_text(aes(label = ifelse(perc > 7, paste0(round(perc), "%"), "")),
            position = position_stack(vjust = 0.5),
            size = 3, color = "white", fontface = "bold") +
  scale_fill_manual(
    values = c(
      "male-biased"   = "#2166AC",
      "unbiased"      = "grey85",
      "female-biased" = "#B2182B"
    ),
    labels = c("Female-biased", "Male-biased", "Unbiased")
  ) +
  scale_x_discrete(labels = function(x) gsub("scaffold_", "chr", x),
                   na.translate = FALSE) +
  scale_y_continuous(expand = c(0, 0),
                     limits = c(0, 101),
                     breaks = seq(0, 100, 25)) +
  coord_flip() +
  labs(x = "", y = "% of genes", fill = NULL,  # fill = NULL removes legend title space
       title = "Proportion of sex-biased genes per autosome (Head)") +
  theme_bw() +
  theme(
    axis.text.x        = element_text(face = "bold", size = 10),
    axis.text.y        = element_text(face = "bold", size = 10),
    axis.line          = element_line(linewidth = 0.4),
    legend.position    = "right",
    legend.title       = element_blank(),   # removes legend title completely
    legend.text        = element_text(size = 10, face = "bold"),
    legend.background  = element_rect(color = "black", linewidth = 0.4),
    legend.margin      = margin(5, 8, 5, 8),
    legend.key.size    = unit(0.5, "cm"),
    plot.title         = element_text(face = "bold", hjust = 0.5, size = 13),
    panel.grid.major.y = element_blank()
  )

ggsave("./clitarchus_SBG/auto_sex_bias_cli_sexual_head.pdf", width = 12, height = 6)


# Plot - legs autosomes

legs_sbg_auto <- legs_sbg_auto %>%
  mutate(Chr = factor(Chr, levels = paste0("scaffold_", 1:18)))

ggplot(legs_sbg_auto %>% filter(!is.na(sex_bias)), 
       aes(x = Chr, y = perc, fill = sex_bias)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  geom_text(aes(label = ifelse(perc > 7, paste0(round(perc), "%"), "")),
            position = position_stack(vjust = 0.5),
            size = 3, color = "white", fontface = "bold") +
  scale_fill_manual(
    values = c(
      "male-biased"   = "#2166AC",
      "unbiased"      = "grey85",
      "female-biased" = "#B2182B"
    ),
    labels = c("Female-biased", "Male-biased", "Unbiased")
  ) +
  scale_x_discrete(labels = function(x) gsub("scaffold_", "chr", x),
                   na.translate = FALSE) +
  scale_y_continuous(expand = c(0, 0),
                     limits = c(0, 101),
                     breaks = seq(0, 100, 25)) +
  coord_flip() +
  labs(x = "", y = "% of genes", fill = NULL,  # fill = NULL removes legend title space
       title = "Proportion of sex-biased genes per autosome (Legs)") +
  theme_bw() +
  theme(
    axis.text.x        = element_text(face = "bold", size = 10),
    axis.text.y        = element_text(face = "bold", size = 10),
    axis.line          = element_line(linewidth = 0.4),
    legend.position    = "right",
    legend.title       = element_blank(),   # removes legend title completely
    legend.text        = element_text(size = 10, face = "bold"),
    legend.background  = element_rect(color = "black", linewidth = 0.4),
    legend.margin      = margin(5, 8, 5, 8),
    legend.key.size    = unit(0.5, "cm"),
    plot.title         = element_text(face = "bold", hjust = 0.5, size = 13),
    panel.grid.major.y = element_blank()
  )

ggsave("./clitarchus_SBG/auto_sex_bias_cli_sexual_legs.pdf", width = 12, height = 6)


# X enrichment of sex-biased genes (Fisher's exact test) ------------------------
# Each test compares male-biased (or female-biased) genes with unbiased genes.
# Odds ratio > 1 = over-represented on X; < 1 = under-represented on X.

## Gonads ----

### Male-biased vs unbiased
gonads_MBG     <- z_gonads2 %>% filter(sex_bias %in% c("male-biased", "unbiased"))
tab_gonads_MBG <- table(factor(gonads_MBG$sex_bias, levels = c("male-biased", "unbiased")),
                        factor(gonads_MBG$ChrType,  levels = c("X", "Autosome")))
tab_gonads_MBG
ft_gonads_MBG  <- fisher.test(tab_gonads_MBG)
ft_gonads_MBG

### Female-biased vs unbiased
gonads_FBG     <- z_gonads2 %>% filter(sex_bias %in% c("female-biased", "unbiased"))
tab_gonads_FBG <- table(factor(gonads_FBG$sex_bias, levels = c("female-biased", "unbiased")),
                        factor(gonads_FBG$ChrType,  levels = c("X", "Autosome")))
tab_gonads_FBG
ft_gonads_FBG  <- fisher.test(tab_gonads_FBG)
ft_gonads_FBG


## Head ----

### Male-biased vs unbiased
head_MBG     <- z_head2 %>% filter(sex_bias %in% c("male-biased", "unbiased"))
tab_head_MBG <- table(factor(head_MBG$sex_bias, levels = c("male-biased", "unbiased")),
                      factor(head_MBG$ChrType,  levels = c("X", "Autosome")))
tab_head_MBG
ft_head_MBG  <- fisher.test(tab_head_MBG)
ft_head_MBG

### Female-biased vs unbiased
head_FBG     <- z_head2 %>% filter(sex_bias %in% c("female-biased", "unbiased"))
tab_head_FBG <- table(factor(head_FBG$sex_bias, levels = c("female-biased", "unbiased")),
                      factor(head_FBG$ChrType,  levels = c("X", "Autosome")))
tab_head_FBG
ft_head_FBG  <- fisher.test(tab_head_FBG)
ft_head_FBG


## Legs ----

### Male-biased vs unbiased
legs_MBG     <- z_legs2 %>% filter(sex_bias %in% c("male-biased", "unbiased"))
tab_legs_MBG <- table(factor(legs_MBG$sex_bias, levels = c("male-biased", "unbiased")),
                      factor(legs_MBG$ChrType,  levels = c("X", "Autosome")))
tab_legs_MBG
ft_legs_MBG  <- fisher.test(tab_legs_MBG)
ft_legs_MBG

### Female-biased vs unbiased
legs_FBG     <- z_legs2 %>% filter(sex_bias %in% c("female-biased", "unbiased"))
tab_legs_FBG <- table(factor(legs_FBG$sex_bias, levels = c("female-biased", "unbiased")),
                      factor(legs_FBG$ChrType,  levels = c("X", "Autosome")))
tab_legs_FBG
ft_legs_FBG  <- fisher.test(tab_legs_FBG)
ft_legs_FBG


## Summary table for reporting ----

### Collect the six tests
tabs <- list(Gonads_MBG = tab_gonads_MBG, Gonads_FBG = tab_gonads_FBG,
             Head_MBG   = tab_head_MBG,   Head_FBG   = tab_head_FBG,
             Legs_MBG   = tab_legs_MBG,   Legs_FBG   = tab_legs_FBG)

fts  <- list(Gonads_MBG = ft_gonads_MBG,  Gonads_FBG = ft_gonads_FBG,
             Head_MBG   = ft_head_MBG,    Head_FBG   = ft_head_FBG,
             Legs_MBG   = ft_legs_MBG,    Legs_FBG   = ft_legs_FBG)

### One row per test
x_enrich <- tibble(
  Tissue        = c("Gonads", "Gonads", "Head", "Head", "Legs", "Legs"),
  Sex_bias      = rep(c("Male-biased", "Female-biased"), 3),
  N_X           = sapply(tabs, function(t) t[1, "X"]),
  N_Autosome    = sapply(tabs, function(t) t[1, "Autosome"]),
  Pct_on_X      = sapply(tabs, function(t) round(100 * t[1, "X"] / sum(t[1, ]), 1)),
  Unbiased_pct_on_X = sapply(tabs, function(t) round(100 * t[2, "X"] / sum(t[2, ]), 1)),
  Odds_ratio    = sapply(fts, function(f) round(unname(f$estimate), 2)),
  CI_lower      = sapply(fts, function(f) round(f$conf.int[1], 2)),
  CI_upper      = sapply(fts, function(f) round(f$conf.int[2], 2)),
  P             = sapply(fts, function(f) f$p.value)
) %>%
  mutate(
    P_FDR     = p.adjust(P, method = "BH"),
    Direction = case_when(P_FDR >= 0.05   ~ "No difference",
                          Odds_ratio > 1  ~ "Over-represented on X",
                          Odds_ratio < 1  ~ "Under-represented on X"),
    P         = signif(P, 3),
    P_FDR     = signif(P_FDR, 3)
  )

x_enrich

### Save for Excel
write_csv(x_enrich, "./results_df/X_enrichment_sexbiased_cli.csv")


# Enrichment of sex-biased genes on individual autosomes (Fisher's exact test) ----
# Each autosome is compared with all other autosomes combined (X excluded)
# OR > 1 = sex-biased genes over-represented on that autosome relative to unbiased genes
# OR < 1 = sex-biased genes under-represented on that autosome

## Add autosome name to each expressed gene ----
autosomes <- setdiff(scaffolds_1_18, x_scaffold_cli)   # 17 autosomes

annot_auto <- raw_cli_TP %>%
  filter(Chr %in% autosomes) %>%
  select(Geneid, Chr)

auto_genes <- bind_rows(
  z_gonads2 %>% mutate(Tissue = "Gonads"),
  z_head2   %>% mutate(Tissue = "Head"),
  z_legs2   %>% mutate(Tissue = "Legs")) %>%
  inner_join(annot_auto, by = c("gene_id" = "Geneid"))

# Check: expressed genes per autosome per tissue
auto_genes %>% 
  dplyr::count(Tissue, Chr) %>% 
  pivot_wider(names_from = Tissue, values_from = n)

## Fisher's test per tissue x sex-bias class x autosome ----
auto_res <- list()

for (tis in c("Gonads", "Head", "Legs")) {
  
  # All expressed autosomal genes in this tissue (for percentages)
  expr_tis <- auto_genes %>% filter(Tissue == tis)
  
  for (sb in c("male-biased", "female-biased")) {
    
    # Keep one sex-bias class plus unbiased genes
    df <- expr_tis %>% filter(sex_bias %in% c(sb, "unbiased"))
    
    for (chr in autosomes) {
      
      # 2x2 table: gene class (sex-biased / unbiased) x location (this autosome / other autosomes)
      tab <- table(factor(df$sex_bias, levels = c(sb, "unbiased")),
                   factor(ifelse(df$Chr == chr, "This", "Other"), levels = c("This", "Other")))
      ft <- fisher.test(tab)
      
      auto_res[[paste(tis, sb, chr)]] <- tibble(
        Tissue          = tis,
        Sex_bias        = sb,
        Chr             = chr,
        Expressed_chr   = sum(expr_tis$Chr == chr),
        N_SB_chr        = tab[1, "This"],     # sex-biased genes on this autosome
        N_SB_other      = tab[1, "Other"],    # sex-biased genes on other autosomes
        Pct_SB_chr      = round(tab[1, "This"]  / sum(expr_tis$Chr == chr) * 100, 1),
        Pct_SB_other    = round(tab[1, "Other"] / sum(expr_tis$Chr != chr) * 100, 1),
        Odds_ratio      = round(unname(ft$estimate), 2),
        CI_lower        = round(ft$conf.int[1], 2),
        CI_upper        = round(ft$conf.int[2], 2),
        P               = ft$p.value)
    }
  }
}

## Combine, correct for multiple testing and save ----
auto_enrich <- bind_rows(auto_res) %>%
  group_by(Tissue, Sex_bias) %>%
  mutate(P_FDR = signif(p.adjust(P, method = "BH"), 3)) %>%   # BH across the 17 autosomes
  ungroup() %>%
  mutate(Direction = case_when(P_FDR < 0.05 & Odds_ratio > 1 ~ "Enriched",
                               P_FDR < 0.05 & Odds_ratio < 1 ~ "Depleted",
                               TRUE ~ "NS"),
         Chr = factor(Chr, levels = autosomes)) %>%
  arrange(Tissue, Sex_bias, Chr)

## Reporting table for appendix ----
# Unbiased genes per tissue x autosome
ub_auto <- auto_genes %>%
  group_by(Tissue, Chr) %>%
  summarise(N_UB = sum(sex_bias == "unbiased", na.rm = TRUE), .groups = "drop")

auto_report <- auto_enrich %>%
  left_join(ub_auto, by = c("Tissue", "Chr")) %>%
  mutate(
    `Sex bias`         = str_to_sentence(Sex_bias),
    Chromosome         = as.character(Chr),     # or str_replace(Chr, "scaffold_", "Chr")
    `N expressed`      = Expressed_chr,
    `N sex-biased (%)` = sprintf("%d (%.1f)", N_SB_chr, Pct_SB_chr),
    `N unbiased (%)`   = sprintf("%d (%.1f)", N_UB, N_UB / Expressed_chr * 100),
    `OR (95% CI)`      = sprintf("%.2f (%.2f–%.2f)", Odds_ratio, CI_lower, CI_upper),
    Padj               = ifelse(P_FDR < 0.001,
                                formatC(P_FDR, format = "e", digits = 2),
                                formatC(P_FDR, format = "f", digits = 3))) %>%
  select(Tissue, `Sex bias`, Chromosome, `N expressed`,
         `N sex-biased (%)`, `N unbiased (%)`, `OR (95% CI)`, Padj)

auto_report %>% print(n = Inf)

write_excel_csv(auto_report, "./results_df/Autosome_enrichment_sexbiased_cli.csv")

## Plot: odds ratio per autosome ----
ggplot(auto_enrich, aes(x = Chr, y = log2(Odds_ratio), colour = Direction)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(size = 2.5) +
  facet_grid(Sex_bias ~ Tissue) +
  scale_colour_manual(values = c(Enriched = "firebrick", Depleted = "steelblue", NS = "grey60")) +
  labs(x = NULL, y = expression(log[2]~"odds ratio")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))



# Volcano plots for FBG, MBG, UBG --------------------------------------------

sex_bias_cols <- c("unbiased"="grey85", "male-biased"="#2166AC", "female-biased"="#B2182B")

# Gonads 
p_volcano_gonads <- ggplot(data = z_gonads, aes(x = log2FoldChange, y = -log10(padj), color = sex_bias)) +
  geom_point(alpha = 0.6, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype="dashed", colour = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = c(-2, 2), linetype="dashed", colour = "grey40", linewidth = 0.4) +
  scale_color_manual(values = sex_bias_cols, name = "Sex bias") +
  facet_wrap(~ChrType) +
  theme_classic(base_size = 11) +
  theme(legend.position = "right",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 12)) +
  labs(title = "C. hookeri Gonads",
       x = "Log2 fold change", y = "-Log10(Padj)")

ggsave("./sex_bias_cli/DESeq2_volcano_gonads.pdf", plot = p_volcano_gonads, width = 10, height = 5, dpi = 300)

# Legs 
p_volcano_legs <- ggplot(data = z_legs2, aes(x = log2FoldChange, y = -log10(padj), color = sex_bias)) +
  geom_point(alpha = 0.6, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype="dashed", colour = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = c(-2, 2), linetype="dashed", colour = "grey40", linewidth = 0.4) +
  scale_color_manual(values = sex_bias_cols, name = "Sex bias") +
  facet_wrap(~ChrType) +
  theme_classic(base_size = 11) +
  theme(legend.position = "right",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 12)) +
  labs(title = "C. hookeri Legs",
       x = "Log2 fold change", y = "-Log10(Padj)")

ggsave("./sex_bias_cli/DESeq2_volcano_legs.pdf", plot = p_volcano_legs, width = 10, height = 5, dpi = 300)

# Head 
p_volcano_head <- ggplot(data = z_head2, aes(x = log2FoldChange, y = -log10(padj), color = sex_bias)) +
  geom_point(alpha = 0.6, size = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype="dashed", colour = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = c(-2, 2), linetype="dashed", colour = "grey40", linewidth = 0.4) +
  scale_color_manual(values = sex_bias_cols, name = "Sex bias") +
  facet_wrap(~ChrType) +
  theme_classic(base_size = 11) +
  theme(legend.position = "right",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 12)) +
  labs(title = "C. hookeri Head",
       x = "Log2 fold change", y = "-Log10(Padj)")

ggsave("./sex_bias_cli/DESeq2_volcano_head.pdf", plot = p_volcano_head, width = 10, height = 5, dpi = 300)





# Log2TPM levels for FBG, MBG, UBG  -------------------------------------------

# Load TPM count matrix
tpm <- read_delim("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/intermediate_df/counts_CLM_CLF-TP_tpm.txt",
                  delim = "\t")

tpm <- as.data.frame(tpm) %>%
  mutate(Chr = map_chr(str_split(Chr, ";"), 1))

dim(tpm) # 36,533 Geneid
head(tpm)

# Subset for gene of interest from DGE

tpm_gonads <- tpm %>%
  filter(Geneid %in% z_gonads2$gene_id)

dim(tpm_gonads) #17085    38

tpm_legs <- tpm %>%
  filter(Geneid %in% z_legs2$gene_id)

dim(tpm_legs) #15509    38

tpm_head <- tpm %>%
  filter(Geneid %in% z_head2$gene_id)

dim(tpm_head) #13129    38


# Annotate X and autosomes
x_scaffold_cli <- "scaffold_2"
scaffolds_1_18 <- paste0("scaffold_", 1:18)

tpm_gonads <- tpm_gonads %>%
  mutate(ChrType = ifelse(Chr %in% x_scaffold_cli, "X", "Autosome")) %>% 
  filter(Chr %in% scaffolds_1_18)

tpm_legs <- tpm_legs %>%
  mutate(ChrType = ifelse(Chr %in% x_scaffold_cli, "X", "Autosome")) %>% 
  filter(Chr %in% scaffolds_1_18)

tpm_head <- tpm_head %>%
  mutate(ChrType = ifelse(Chr %in% x_scaffold_cli, "X", "Autosome")) %>% 
  filter(Chr %in% scaffolds_1_18)


# Avg across reps

legs_male   <- grep("CLM.*\\.L\\.", colnames(tpm_legs), value = TRUE)
legs_female <- grep("CLF.*\\.L\\.", colnames(tpm_legs), value = TRUE)
gonads_male <- grep("CLM.*\\.T\\.", colnames(tpm_gonads), value = TRUE)
gonads_female <- grep("CLF.*\\.O\\.", colnames(tpm_gonads), value = TRUE)
head_male <- grep("CLM.*\\.H\\.", colnames(tpm_head), value = TRUE)
head_female <- grep("CLF.*\\.H\\.", colnames(tpm_head), value = TRUE)

tpm_gonads_avg <- tpm_gonads %>%
  mutate(
    Female = rowMeans(across(all_of(gonads_female)), na.rm = TRUE),
    Male   = rowMeans(across(all_of(gonads_male)), na.rm = TRUE)
  ) %>%
  select(Geneid, Chr, ChrType, Female, Male)

tpm_legs_avg <- tpm_legs %>%
  mutate(
    Female = rowMeans(across(all_of(legs_female)), na.rm = TRUE),
    Male   = rowMeans(across(all_of(legs_male)), na.rm = TRUE)
  ) %>%
  select(Geneid, Chr, ChrType, Female, Male)

tpm_head_avg <- tpm_head %>%
  mutate(
    Female = rowMeans(across(all_of(head_female)), na.rm = TRUE),
    Male   = rowMeans(across(all_of(head_male)), na.rm = TRUE)
  ) %>%
  select(Geneid, Chr, ChrType, Female, Male)


# Calc log2TPM

calc_log2TPM <- function(df){
  df %>% 
    mutate(log2TPM_Female = log2(Female + 0.5)) %>% 
    mutate(log2TPM_Male = log2(Male + 0.5))
}

tpm_gonads_avg <- calc_log2TPM(tpm_gonads_avg)
tpm_legs_avg <- calc_log2TPM(tpm_legs_avg)
tpm_head_avg <- calc_log2TPM(tpm_head_avg)

# Adding sex bias to df

tpm_gonads_avg <- tpm_gonads_avg %>% 
  left_join(
    z_gonads2 %>% select(gene_id, sex_bias),
    by = c("Geneid" = "gene_id")
  )

tpm_legs_avg <- tpm_legs_avg %>% 
  left_join(
    z_legs2 %>% select(gene_id, sex_bias),
    by = c("Geneid" = "gene_id")
  )

tpm_head_avg <- tpm_head_avg %>% 
  left_join(
    z_head2 %>% select(gene_id, sex_bias),
    by = c("Geneid" = "gene_id")
  )


# Group by sex-bias & ChrType

tpm_gonads_long <- tpm_gonads_avg %>% 
  pivot_longer(cols = c(log2TPM_Female, log2TPM_Male),
               names_to = "sex", values_to = "log2TPM") %>% 
  mutate(sex = recode(sex, log2TPM_Female = "Female", log2TPM_Male = "Male"),
         group = factor(
           paste0(
             ifelse(sex_bias == "female-biased", "FBG",
                    ifelse(sex_bias == "male-biased",   "MBG", "UBG")),
             "_", ChrType),
           levels = c("FBG_Autosome", "FBG_X",
                      "MBG_Autosome", "MBG_X",
                      "UBG_Autosome", "UBG_X")))


tpm_legs_long <- tpm_legs_avg %>% 
  pivot_longer(cols = c(log2TPM_Female, log2TPM_Male),
               names_to = "sex", values_to = "log2TPM") %>% 
  mutate(sex = recode(sex, log2TPM_Female = "Female", log2TPM_Male = "Male"),
         group = factor(
           paste0(
             ifelse(sex_bias == "female-biased", "FBG",
                    ifelse(sex_bias == "male-biased",   "MBG", "UBG")),
             "_", ChrType),
           levels = c("FBG_Autosome", "FBG_X",
                      "MBG_Autosome", "MBG_X",
                      "UBG_Autosome", "UBG_X")))

tpm_head_long <- tpm_head_avg %>% 
  pivot_longer(cols = c(log2TPM_Female, log2TPM_Male),
               names_to = "sex", values_to = "log2TPM") %>% 
  mutate(sex = recode(sex, log2TPM_Female = "Female", log2TPM_Male = "Male"),
         group = factor(
           paste0(
             ifelse(sex_bias == "female-biased", "FBG",
                    ifelse(sex_bias == "male-biased",   "MBG", "UBG")),
             "_", ChrType),
           levels = c("FBG_Autosome", "FBG_X",
                      "MBG_Autosome", "MBG_X",
                      "UBG_Autosome", "UBG_X")))


# Plot log2TPM 

p_log2TPM_female_gonads <-  ggbetweenstats(
  data = tpm_gonads_long[tpm_gonads_long$sex == "Female", ],
  x = group,
  y = log2TPM,
  xlab = "",
  ylab = "log2(TPM)",
  type = "np",
  plot.type = "violin",
  pairwise.display = "none",
  p.adjust.method = "BH",
  title = "C. hookeri sexual female - Gonads",
  package = "ggsci",
  palette = "nrc_npg",
  results.subtitle = FALSE
) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right")

ggsave("./sex_bias_cli/sexbias_log2TPM_female_gonads.pdf", plot = p_log2TPM_female_gonads, width = 12, height = 8, dpi = 300)


p_log2TPM_female_legs <- ggbetweenstats(
  data = tpm_legs_long[tpm_legs_long$sex == "Female", ],
  x = group,
  y = log2TPM,
  xlab = "",
  ylab = "log2(TPM)",
  type = "np",
  plot.type = "violin",
  pairwise.display = "none",
  p.adjust.method = "BH",
  title = "C. hookeri sexual female - Legs",
  package = "ggsci",
  palette = "nrc_npg",
  results.subtitle = FALSE
) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right")

ggsave("./sex_bias_cli/sexbias_log2TPM_female_legs.pdf", plot = p_log2TPM_female_legs, width = 12, height = 8, dpi = 300)

p_log2TPM_female_head <- ggbetweenstats(
  data = tpm_head_long[tpm_head_long$sex == "Female", ],
  x = group,
  y = log2TPM,
  xlab = "",
  ylab = "log2(TPM)",
  type = "np",
  plot.type = "violin",
  pairwise.display = "none",
  p.adjust.method = "BH",
  title = "C. hookeri sexual female - Head",
  package = "ggsci",
  palette = "nrc_npg",
  results.subtitle = FALSE
) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right")

ggsave("./sex_bias_cli/sexbias_log2TPM_female_head.pdf", plot = p_log2TPM_female_head, width = 12, height = 8, dpi = 300)


p_log2TPM_male_gonads <-  ggbetweenstats(
  data = tpm_gonads_long[tpm_gonads_long$sex == "Male", ],
  x = group,
  y = log2TPM,
  xlab = "",
  ylab = "log2(TPM)",
  type = "np",
  plot.type = "violin",
  pairwise.display = "none",
  p.adjust.method = "BH",
  title = "C. hookeri sexual male - Gonads",
  package = "ggsci",
  palette = "nrc_npg",
  results.subtitle = FALSE
) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right")

ggsave("./sex_bias_cli/sexbias_log2TPM_male_gonads.pdf", plot = p_log2TPM_male_gonads, width = 12, height = 8, dpi = 300)


p_log2TPM_male_legs <- ggbetweenstats(
  data = tpm_legs_long[tpm_legs_long$sex == "Male", ],
  x = group,
  y = log2TPM,
  xlab = "",
  ylab = "log2(TPM)",
  type = "np",
  plot.type = "violin",
  pairwise.display = "none",
  p.adjust.method = "BH",
  title = "C. hookeri sexual male - Legs",
  package = "ggsci",
  palette = "nrc_npg",
  results.subtitle = FALSE
) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right")

ggsave("./sex_bias_cli/sexbias_log2TPM_male_legs.pdf", plot = p_log2TPM_male_legs, width = 12, height = 8, dpi = 300)


p_log2TPM_male_head <-  ggbetweenstats(
  data = tpm_head_long[tpm_head_long$sex == "Male", ],
  x = group,
  y = log2TPM,
  xlab = "",
  ylab = "log2(TPM)",
  type = "np",
  plot.type = "violin",
  pairwise.display = "none",
  p.adjust.method = "BH",
  title = "C. hookeri sexual male - Head",
  package = "ggsci",
  palette = "nrc_npg",
  results.subtitle = FALSE
) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right")

ggsave("./sex_bias_cli/sexbias_log2TPM_male_head.pdf", plot = p_log2TPM_male_head, width = 12, height = 8, dpi = 300)


# TO DO: GO analysis: MBG & FBG per tissue -------------------------------------------
# see: https://github.com/dadrasarmin/enrichment_analysis_for_non_model_organism

library(topGO)
library(clusterProfiler)
library(ontologyIndex)

## Load GO ontology database ----
# The .obo file contains the full GO database with term IDs, names and relationships
go_obo <- "/nesi/nobackup/ga02470/annotation/go.obo"
if (!file.exists(go_obo)) {
  download.file("https://purl.obolibrary.org/obo/go.obo", go_obo)
}

ontology <- get_ontology(
  file                    = go_obo,
  propagate_relationships = "is_a",
  extract_tags            = "everything",
  merge_equivalent_terms  = TRUE)

cat("Ontology loaded:", length(ontology$id), "terms\n")

## eggNOG annotation file for Cli ----
# TODO: confirm this path — the eggnog_whole_genomes dir used for axg/axp/axi
# doesn't include a cli file, so update this to wherever Cli's emapper
# annotations actually live
CLI_EGGNOG_FILE <- "/nesi/nobackup/ga02470/annotation/cli_annevo_gemoma_combined/eggnog_whole_genomes/cli_annevo_gemoma_combined.emapper.annotations"

## Output folders (within sex_bias_cli) ----
OUT_GO_TISSUE          <- "./sex_bias_cli/GO_analysis/MBG_FBG_per_tissue"
OUT_GO_TISSUE_CHRTYPE  <- "./sex_bias_cli/GO_analysis/MBG_FBG_per_tissue_ChrType"

for (d in c(OUT_GO_TISSUE, OUT_GO_TISSUE_CHRTYPE)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

## Build GO term tables from eggNOG annotations ----
build_go_tables <- function(emapper_file) {
  eggnog <- read_tsv(emapper_file, comment = "##", col_types = cols()) %>%
    rename(query = `#query`) %>%
    dplyr::select(query, GOs) %>%
    dplyr::filter(GOs != "-") %>%
    separate_rows(GOs, sep = ",") %>%
    mutate(gene = gsub("\\.t\\d+$", "", query)) %>%
    dplyr::select(term = GOs, gene) %>%
    distinct() %>%
    drop_na()
  
  term2name <- eggnog %>%
    mutate(name = ontology$name[term]) %>%
    dplyr::select(term, name) %>%
    distinct() %>%
    drop_na() %>%
    filter(!grepl("obsolete", name))
  
  term2gene <- eggnog %>%
    filter(term %in% term2name$term)
  
  list(term2gene = term2gene, term2name = term2name)
}

go_cli <- build_go_tables(CLI_EGGNOG_FILE)


## Over-representation analysis (ORA) ----
run_ora <- function(genes, background, term2gene, term2name, label, out_dir) {
  cat("Running ORA:", label, "- n genes:", length(genes), "\n")
  
  if (length(genes) < 5) {
    cat("Skipping - too few genes\n")
    return(NULL)
  }
  
  enrich <- enricher(
    gene          = genes,
    TERM2GENE     = term2gene,
    TERM2NAME     = term2name,
    universe      = background,
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    pAdjustMethod = "BH",
    minGSSize     = 10,
    maxGSSize     = 200
  )
  
  if (is.null(enrich) || nrow(enrich@result) == 0) {
    cat("  No enrichment results\n")
    return(NULL)
  }
  
  write.csv(enrich@result,
            file.path(out_dir, paste0(label, "_GO_ORA.csv")),
            row.names = FALSE)
  
  if (any(enrich@result$p.adjust <= 0.05)) {
    p <- dotplot(enrich,
                 x            = "GeneRatio",
                 color        = "p.adjust",
                 orderBy      = "x",
                 showCategory = 100,
                 font.size    = 8) +
      ggtitle(paste("GO -", gsub("_", " ", label)))
    
    ggsave(file.path(out_dir, paste0(label, "_GO_dotplot.pdf")),
           p, width = 10, height = 8)
    
    cat("  Significant terms:", sum(enrich@result$p.adjust <= 0.05), "\n")
  } else {
    cat("  No significant terms after BH correction\n")
  }
  
  enrich
}


## Run ORA: MBG & FBG per tissue ----
# Background per tissue = every gene DESeq2 tested for that tissue (z_head /
# z_legs / z_gonads, before the sex-bias split), so enrichment is judged
# against what was actually testable, not the whole genome

go_results_tissue <- list(
  head_MBG   = run_ora(z_head   %>% filter(sex_bias == "male-biased")   %>% pull(gene_id),
                       z_head$gene_id, go_cli$term2gene, go_cli$term2name,
                       "head_MBG", OUT_GO_TISSUE),
  head_FBG   = run_ora(z_head   %>% filter(sex_bias == "female-biased") %>% pull(gene_id),
                       z_head$gene_id, go_cli$term2gene, go_cli$term2name,
                       "head_FBG", OUT_GO_TISSUE),
  legs_MBG   = run_ora(z_legs   %>% filter(sex_bias == "male-biased")   %>% pull(gene_id),
                       z_legs$gene_id, go_cli$term2gene, go_cli$term2name,
                       "legs_MBG", OUT_GO_TISSUE),
  legs_FBG   = run_ora(z_legs   %>% filter(sex_bias == "female-biased") %>% pull(gene_id),
                       z_legs$gene_id, go_cli$term2gene, go_cli$term2name,
                       "legs_FBG", OUT_GO_TISSUE),
  gonads_MBG = run_ora(z_gonads %>% filter(sex_bias == "male-biased")   %>% pull(gene_id),
                       z_gonads$gene_id, go_cli$term2gene, go_cli$term2name,
                       "gonads_MBG", OUT_GO_TISSUE),
  gonads_FBG = run_ora(z_gonads %>% filter(sex_bias == "female-biased") %>% pull(gene_id),
                       z_gonads$gene_id, go_cli$term2gene, go_cli$term2name,
                       "gonads_FBG", OUT_GO_TISSUE)
)

saveRDS(go_results_tissue, file.path(OUT_GO_TISSUE, "go_results_tissue.rds"))



# GO analysis: MBG & FBG on X vs Autosomes, per tissue -------------------------
# Uses z_head2 / z_legs2 / z_gonads2 (already ChrType-annotated in the
# "Distribution in X vs autosomes" section above). Background per cell is
# every gene of that ChrType tested in that tissue — so e.g. legs_MBG_X is
# tested against all X-linked genes tested in legs, not all legs genes

## Build the 12 tissue x sex-bias x ChrType gene sets and their backgrounds ----
chrtype_tissue_combos <- list(
  list(df = z_head2,   tissue = "head",   bias = "male-biased",   ChrType = "X",        label = "head_MBG_X"),
  list(df = z_head2,   tissue = "head",   bias = "male-biased",   ChrType = "Autosome",  label = "head_MBG_Auto"),
  list(df = z_head2,   tissue = "head",   bias = "female-biased", ChrType = "X",        label = "head_FBG_X"),
  list(df = z_head2,   tissue = "head",   bias = "female-biased", ChrType = "Autosome",  label = "head_FBG_Auto"),
  list(df = z_legs2,   tissue = "legs",   bias = "male-biased",   ChrType = "X",        label = "legs_MBG_X"),
  list(df = z_legs2,   tissue = "legs",   bias = "male-biased",   ChrType = "Autosome",  label = "legs_MBG_Auto"),
  list(df = z_legs2,   tissue = "legs",   bias = "female-biased", ChrType = "X",        label = "legs_FBG_X"),
  list(df = z_legs2,   tissue = "legs",   bias = "female-biased", ChrType = "Autosome",  label = "legs_FBG_Auto"),
  list(df = z_gonads2, tissue = "gonads", bias = "male-biased",   ChrType = "X",        label = "gonads_MBG_X"),
  list(df = z_gonads2, tissue = "gonads", bias = "male-biased",   ChrType = "Autosome",  label = "gonads_MBG_Auto"),
  list(df = z_gonads2, tissue = "gonads", bias = "female-biased", ChrType = "X",        label = "gonads_FBG_X"),
  list(df = z_gonads2, tissue = "gonads", bias = "female-biased", ChrType = "Autosome",  label = "gonads_FBG_Auto")
)

go_results_chrtype <- map(chrtype_tissue_combos, function(x) {
  genes      <- x$df %>% filter(sex_bias == x$bias, ChrType == x$ChrType) %>% pull(gene_id)
  background <- x$df %>% filter(ChrType == x$ChrType) %>% pull(gene_id)
  run_ora(genes, background, go_cli$term2gene, go_cli$term2name,
          x$label, OUT_GO_TISSUE_CHRTYPE)
})
names(go_results_chrtype) <- map_chr(chrtype_tissue_combos, "label")

saveRDS(go_results_chrtype, file.path(OUT_GO_TISSUE_CHRTYPE, "go_results_chrtype.rds"))



# Attach gene names to GO output CSVs -----------------------------------------

## Gene name lookup from Cli eggNOG annotations ----
build_gene_name_lookup <- function(emapper_file) {
  read_tsv(emapper_file, comment = "##", col_types = cols()) %>%
    rename(query = `#query`) %>%
    dplyr::select(query, Preferred_name) %>%
    mutate(
      gene = gsub("\\.t\\d+$", "", query),
      gene_name = ifelse(Preferred_name == "-" | is.na(Preferred_name),
                         NA_character_, Preferred_name)
    ) %>%
    dplyr::select(gene, gene_name) %>%
    distinct() %>%
    drop_na()
}

gene_names_cli <- build_gene_name_lookup(CLI_EGGNOG_FILE)

## Adds a `gene_names` column to a GO ORA result table, mapping each
## "/"-separated geneID from clusterProfiler's output to its preferred name
annotate_gene_names <- function(df, lookup) {
  df %>%
    mutate(gene_names = map_chr(geneID, function(ids) {
      genes  <- str_split(ids, "/")[[1]]
      result <- map_chr(genes, function(g) {
        nm <- lookup$gene_name[match(g, lookup$gene)]
        if (!is.na(nm)) return(nm)
        g
      })
      paste(unique(result), collapse = "/")
    }))
}

## Annotate every GO ORA csv in both output folders, saved to an "annotated" subfolder
for (dir_path in c(OUT_GO_TISSUE, OUT_GO_TISSUE_CHRTYPE)) {
  out_annot <- file.path(dir_path, "annotated")
  dir.create(out_annot, showWarnings = FALSE, recursive = TRUE)
  
  csv_files <- list.files(dir_path, pattern = "_GO_ORA\\.csv$", full.names = TRUE)
  
  if (length(csv_files) == 0) {
    cat(dir_path, "— no CSV files found, skipping\n")
    next
  }
  
  for (f in csv_files) {
    df_annot <- read_csv(f, col_types = cols()) %>%
      annotate_gene_names(gene_names_cli)
    write.csv(df_annot, file.path(out_annot, basename(f)), row.names = FALSE)
  }
  cat(dir_path, "—", length(csv_files), "files annotated\n")
}



