library(GENESPACE)
library(SynTangleR)
library(tidyverse)

setwd("~/00_nesi_projects/ga02470_nobackup/sex_chromosome/stickinsect_collinearity")

# Setup ----

load("./outputs/results/gsParams.rda", verbose = TRUE)

SYNTANGLE_EXE <- "/nesi/project/ga02470/software/SynTangle/.venv/bin/syntangle"

genome_ids <- c("axx_A1", "axi_A", "axg_A1", "axp_A1", "axi_B1", "axg_B", "axp_B",
                "cli", "dryococelus", "cryptophyllium", "bacillus", "timemacris")

bacillus_chr_order <- c(
  "NC_086331.1", "NC_086330.1", "NC_086332.1", "NC_086333.1", "NC_086334.1",
  "NC_086335.1", "NC_086336.1", "NC_086337.1", "NC_086338.1", "NC_086339.1",
  "NW_026962011.1", "NC_086340.1", "NC_086341.1", "NC_086342.1", "NC_086343.1",
  "NC_086344.1", "NW_026962013.1", "NW_026962010.1", "NC_086345.1", "NW_026962012.1"
)

# Plotting arguments shared by every call, so ordering stays identical
rip_args <- list(
  gsParam           = gsParam,
  refGenome         = "bacillus",
  genomeIDs         = genome_ids,
  useOrder          = FALSE,
  customRefChrOrder = bacillus_chr_order,
  forceRecalcBlocks = FALSE
)

# Style arguments, white background throughout
style_args <- list(
  braidAlpha      = 0.8,
  chrFill         = "grey85",
  chrBorderCol    = "grey85",
  chrBorderLwd    = 0.1,
  chrExpand       = 0.4,
  chrLabFontSize  = 5,
  chrLabFun       = function(x) gsub("chr|scaf|chromosome|scaffold|^lg|_|-", "", tolower(x)),
  backgroundColor = "white",
  addThemes       = ggplot2::theme(
    plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
    panel.background = ggplot2::element_rect(fill = "white", colour = NA)
  ),
  verbose         = FALSE
)


# 1. Base riparian (no manual inversions) ----

rp <- do.call(plot_riparian, rip_args)


# 2. SynTangle flip helper ----
# Keeps GENESPACE chromosome order, optimises orientations only

flips <- syntangle_flip_assist(
  rp,
  useOrder   = FALSE,
  output     = "results/syntangle_flips",   # must be new or empty
  executable = SYNTANGLE_EXE
)

flips$stats              # crossings before vs after
flips$invertTheseChrs    # full inversion list (replaces invchr)


# 3. Inversions: SynTangle + manual flip ----

manual_flip <- data.frame(genome = "axp_B", chr = "chr02_B")

# Toggle: add if absent, remove if SynTangle already flipped it
inv_final <- bind_rows(
  anti_join(flips$invertTheseChrs, manual_flip, by = c("genome", "chr")),
  anti_join(manual_flip, flips$invertTheseChrs, by = c("genome", "chr"))
)


# 4. Colours ----

COLOUR_MODE <- "soft"   # run "soft" first, then switch to "highlightX"

## Option A: soft palette ----
soft_pal <- colorRampPalette(c("#4E79A7", "#76B7B2", "#59A14F", "#EDC948",
                               "#F28E2B", "#E15759", "#B07AA1", "#9C755F"))

## Option B: highlight X ----
BACILLUS_X <- "NC_086331.1"   # <- confirm this is the B. rossius X
x_bed <- data.frame(genome = "bacillus", chr = BACILLUS_X,
                    start = 0, end = 1e9, color = "#D1495B")

colour_args <- if (COLOUR_MODE == "soft") {
  list(palette = soft_pal)
} else {
  list(highlightBed = x_bed, backgroundColor = "grey88")
}

# 5. Plot and save PDF ----

style_args <- list(
  braidAlpha     = 0.75,
  chrFill        = "grey92",
  chrBorderCol   = "grey60",
  chrBorderLwd   = 0.2,
  chrExpand      = 0.4,
  chrLabFontSize = 4,
  chrLabFun      = function(x) gsub("^chr|^scaffold_|_", "", x),  # keep original case
  addThemes      = ggplot2::theme(
    plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
    panel.background = ggplot2::element_rect(fill = "white", colour = NA)
  ),
  verbose        = FALSE
)

colour_args <- if (COLOUR_MODE == "soft") {
  list(palette = soft_pal, backgroundColor = NULL)
} else {
  list(highlightBed = x_bed, backgroundColor = "grey88")  # non-X braids in light grey
}

pdf("results/riparian_syntangle.pdf", width = 12, height = 8, useDingbats = FALSE)
ripDat <- do.call(plot_riparian, c(rip_args, style_args, colour_args,
                                   list(invertTheseChrs = inv_final)))
dev.off()


