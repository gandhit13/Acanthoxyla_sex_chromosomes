
# Load libraries ----------------------------------------------------------

library(tidyverse)
library(devtools)
#devtools::install_github("daewoooo/SVbyEye", branch="master")
library(SVbyEye)
library(GenomicRanges)
library(ggplot2)
library(rtracklayer)

setwd("/nesi/nobackup/ga02470/svbyeye")


# Reading and filtering PAF alignments ------------------------------------

## Get PAF file directory to read
paf_dir <- "/nesi/nobackup/ga02470/svbyeye/1.minimap"

## Read in PAF
axg_A1_vs_B <- readPaf(
  paf.file = file.path(paf_dir, "axg_A1_vs_B_aln.paf"),
  include.paf.tags = TRUE, restrict.paf.tags = "cg"
)

axi_A_vs_B1 <- readPaf(
  paf.file = file.path(paf_dir, "axi_A_vs_B1_aln.paf"),
  include.paf.tags = TRUE, restrict.paf.tags = "cg"
)

axp_A1_vs_B <- readPaf(
  paf.file = file.path(paf_dir, "axp_A1_vs_B_aln.paf"),
  include.paf.tags = TRUE, restrict.paf.tags = "cg"
)

axx_A1_vs_A3 <- readPaf(
  paf.file = file.path(paf_dir, "axx_A1_vs_A3_aln.paf"),
  include.paf.tags = TRUE, restrict.paf.tags = "cg"
)

axg_A1_vs_B
axi_A_vs_B1
axp_A1_vs_B
axx_A1_vs_A3


## Filter alignment based on size >50 kb
axg_A1_vs_B_filt  <- filterPaf(paf.table = axg_A1_vs_B,  min.align.len = 50000)
dim(axg_A1_vs_B_filt)

axi_A_vs_B1_filt  <- filterPaf(paf.table = axi_A_vs_B1,  min.align.len = 50000)
dim(axi_A_vs_B1_filt)

axp_A1_vs_B_filt  <- filterPaf(paf.table = axp_A1_vs_B,  min.align.len = 50000)
dim(axp_A1_vs_B_filt)

axx_A1_vs_A3_filt <- filterPaf(paf.table = axx_A1_vs_A3, min.align.len = 50000)
dim(axx_A1_vs_A3_filt)

## Force to flip orientation of PAF alignments given the desired strand
axg_A1_vs_B_filt  <- flipPaf(paf.table = axg_A1_vs_B_filt,  majority.strand = "+")
axi_A_vs_B1_filt  <- flipPaf(paf.table = axi_A_vs_B1_filt,  majority.strand = "+")
axp_A1_vs_B_filt  <- flipPaf(paf.table = axp_A1_vs_B_filt,  majority.strand = "+")
axx_A1_vs_A3_filt <- flipPaf(paf.table = axx_A1_vs_A3_filt, majority.strand = "+")


# Load GFF ----------------------------------------------------------------

gff_dir <- "/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/x_neoX_homoeologs"

# Read raw gff files for those chromosomes
axg_chr02_A1_raw <- read.table(file.path(gff_dir, "axg_chr02_A1.gff"),
                               sep = "\t", quote = "", comment.char = "#", stringsAsFactors = FALSE)

axg_chr02_B_raw <- read.table(file.path(gff_dir, "axg_chr02_11_13_17_B.gff"),
                              sep = "\t", quote = "", comment.char = "#", stringsAsFactors = FALSE)

axi_chr02_A_raw <- read.table(file.path(gff_dir, "axi_chr02_A.gff"),
                              sep = "\t", quote = "", comment.char = "#", stringsAsFactors = FALSE)

axi_chr02_B1_raw <- read.table(file.path(gff_dir, "axi_chr02_11_13_17_B1.gff"),
                               sep = "\t", quote = "", comment.char = "#", stringsAsFactors = FALSE)

axp_chr02_A1_raw <- read.table(file.path(gff_dir, "axp_chr02_A1.gff"),
                               sep = "\t", quote = "", comment.char = "#", stringsAsFactors = FALSE)

axp_chr02_B_raw <- read.table(file.path(gff_dir, "axp_chr02_11_13_17_B.gff"),
                              sep = "\t", quote = "", comment.char = "#", stringsAsFactors = FALSE)

axx_chr02_A1_raw <- read.table(file.path(gff_dir, "axx_chr02_A1.gff"),
                               sep = "\t", quote = "", comment.char = "#", stringsAsFactors = FALSE)

axx_chr02_A3_raw <- read.table(file.path(gff_dir, "axx_chr02_A3.gff"),
                               sep = "\t", quote = "", comment.char = "#", stringsAsFactors = FALSE)

# Assign column names
gff_cols <- c("seqname", "source", "type", "start", "end",
              "score", "strand", "frame", "attributes")

colnames(axg_chr02_A1_raw)  <- gff_cols
colnames(axg_chr02_B_raw)   <- gff_cols
colnames(axi_chr02_A_raw)   <- gff_cols
colnames(axi_chr02_B1_raw)  <- gff_cols
colnames(axp_chr02_A1_raw)  <- gff_cols
colnames(axp_chr02_B_raw)   <- gff_cols
colnames(axx_chr02_A1_raw)  <- gff_cols
colnames(axx_chr02_A3_raw)  <- gff_cols

# Convert to GRanges
axg_chr02_A1_gr <- makeGRangesFromDataFrame(axg_chr02_A1_raw,
                                            seqnames.field = "seqname", start.field = "start", end.field = "end",
                                            strand.field = "strand", keep.extra.columns = TRUE)

axg_chr02_B_gr <- makeGRangesFromDataFrame(axg_chr02_B_raw,
                                           seqnames.field = "seqname", start.field = "start", end.field = "end",
                                           strand.field = "strand", keep.extra.columns = TRUE)

axi_chr02_A_gr <- makeGRangesFromDataFrame(axi_chr02_A_raw,
                                           seqnames.field = "seqname", start.field = "start", end.field = "end",
                                           strand.field = "strand", keep.extra.columns = TRUE)

axi_chr02_B1_gr <- makeGRangesFromDataFrame(axi_chr02_B1_raw,
                                            seqnames.field = "seqname", start.field = "start", end.field = "end",
                                            strand.field = "strand", keep.extra.columns = TRUE)

axp_chr02_A1_gr <- makeGRangesFromDataFrame(axp_chr02_A1_raw,
                                            seqnames.field = "seqname", start.field = "start", end.field = "end",
                                            strand.field = "strand", keep.extra.columns = TRUE)

axp_chr02_B_gr <- makeGRangesFromDataFrame(axp_chr02_B_raw,
                                           seqnames.field = "seqname", start.field = "start", end.field = "end",
                                           strand.field = "strand", keep.extra.columns = TRUE)

axx_chr02_A1_gr <- makeGRangesFromDataFrame(axx_chr02_A1_raw,
                                            seqnames.field = "seqname", start.field = "start", end.field = "end",
                                            strand.field = "strand", keep.extra.columns = TRUE)

axx_chr02_A3_gr <- makeGRangesFromDataFrame(axx_chr02_A3_raw,
                                            seqnames.field = "seqname", start.field = "start", end.field = "end",
                                            strand.field = "strand", keep.extra.columns = TRUE)

axg_chr02_A1_gr
axg_chr02_B_gr
axi_chr02_A_gr
axi_chr02_B1_gr
axp_chr02_A1_gr
axp_chr02_B_gr
axx_chr02_A1_gr
axx_chr02_A3_gr


# AXG plot ----------------------------------------------------------------

## Filter alignment based on size >50 kb
axg_A1_vs_B_filt  <- filterPaf(paf.table = axg_A1_vs_B,  min.align.len = 50000)
dim(axg_A1_vs_B_filt)

## Filter alignment based on size >1 kb
axg_A1_vs_B_filt_1kb  <- filterPaf(paf.table = axg_A1_vs_B,  min.align.len = 1000)
dim(axg_A1_vs_B_filt_1kb)

## Macrosynteny
plotMiro(paf.table = axg_A1_vs_B_filt, color.by = "direction",
         genomic.scale = "Mbp")

## Microsynteny at inversions
axg_p1 <- plotMiro(paf.table = axg_A1_vs_B_filt, color.by = "direction",
  genomic.scale = "Mbp", target.region = "chr02_A1:320000000-360000000")

addAnnotation(
  ggplot.obj = axg_p1, annot.gr = axg_chr02_A1_gr, coordinate.space = "target",
  shape = "arrowhead")


# looks too crowded, not sure what to do... TBC








