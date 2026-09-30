#!/usr/bin/env Rscript

# Usage: Rscript calculateTPM.R counts_CLM_CLF-TP.tsv 

setwd("/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/intermediate_df")
library(dplyr)
library(tidyr)

## functions for rpkm and tpm
## from https://gist.github.com/slowkow/c6ab0348747f86e2748b#file-counts_to_tpm-r-L44
## from https://www.biostars.org/p/171766/
rpkm <- function(counts, lengths) {
  rate <- counts / lengths
  rate / sum(counts) * 1e9
}

tpm <- function(counts, lengths) {
  rate <- counts / lengths
  rate / sum(rate) * 1e6
}

## read table from featureCounts output
args <- commandArgs(T)
tag <- tools::file_path_sans_ext(args[1])
ftr.cnt <- read.table(args[1], sep="\t", stringsAsFactors=FALSE,
                      header=TRUE)
ftr.cnt$Length <- as.numeric(ftr.cnt$Length)

## convert to long format
long_df <- ftr.cnt %>%
  pivot_longer(cols = 7:ncol(ftr.cnt),
               names_to = "sample",
               values_to = "cnt")

## RPKM
ftr.rpkm <- long_df %>%
  group_by(sample) %>%
  mutate(rpkm = rpkm(cnt, Length)) %>%
  select(Geneid, Chr, sample, rpkm) %>%
  pivot_wider(names_from = sample, values_from = rpkm)

write.table(ftr.rpkm, file=paste0(tag, "_rpkm.txt"), sep="\t", row.names=FALSE, quote=FALSE)


## TPM
ftr.tpm <- long_df %>%
  group_by(sample) %>%
  mutate(tpm = tpm(cnt, Length)) %>%
  select(Geneid, Chr, sample, tpm) %>%
  pivot_wider(names_from = sample, values_from = tpm)

write.table(ftr.tpm, file=paste0(tag, "_tpm.txt"), sep="\t", row.names=FALSE, quote=FALSE)







