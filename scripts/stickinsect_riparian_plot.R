library(GENESPACE)
library(SynTangleR)
library(tidyverse)

setwd("~/00_nesi_projects/ga02470_nobackup/sex_chromosome/stickinsect_collinearity")

# Setup ----

load("./output_2/results/gsParams.rda", verbose = TRUE)

SYNTANGLE_EXE <- "/nesi/project/ga02470/software/SynTangle/.venv/bin/syntangle"

genome_ids <- c("axx_A1", "axi_A", "axg_A1", "axp_A1", "axi_B1", "axg_A3_B", "axp_B",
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
  braidAlpha     = 0.75,
  chrFill        = "grey92",
  chrBorderCol   = "grey60",
  chrBorderLwd   = 0.2,
  chrExpand      = 0.4,
  chrLabFontSize = 4,
  chrLabFun      = function(x) rep("", length(x)),  # no chromosome labels
  addThemes      = ggplot2::theme(
    plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
    panel.background = ggplot2::element_rect(fill = "white", colour = NA)
  ),
  verbose        = FALSE
)

# 1. Base riparian (no manual inversions) ----

rp <- do.call(plot_riparian, rip_args)


# 2. SynTangle flip helper ----
# Keeps GENESPACE chromosome order, optimises orientations only

flips <- syntangle_flip_assist(
  rp,
  useOrder   = FALSE,
  output     = "results_2/syntangle_flips",   # must be new or empty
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

## Build plot on a throwaway device of the final size (bar heights depend on device size) ----
pdf(NULL, width = 12, height = 8)
ripDat <- do.call(plot_riparian, c(rip_args, style_args, colour_args,
                                   list(invertTheseChrs = inv_final)))
dev.off()

## Remove chromosome name layer ----
p <- ripDat$plotData$ggplotObj
is_chr_lab <- vapply(p$layers, function(l)
  inherits(l$geom, "GeomText") && is.data.frame(l$data) && "chrLab" %in% names(l$data),
  logical(1))
p$layers <- p$layers[!is_chr_lab]

ggplot2::ggsave("results/riparian_syntangle.pdf", p,
                width = 12, height = 8, useDingbats = FALSE)



# X gene content conservation ---------------------------------------------


library(data.table)
library(tidyverse)

# Load ----
load("./output_2/results/gsParams.rda")
bed <- fread(file.path(gsParam$paths$results, "combBed.txt"))

## X chromosome name per genome (fill in) ----
x_chr <- c(
  timemacris     = "CHR_X_NAME",
  bacillus       = "NC_0863XX.1",
  dryococelus    = "CM0569XX.1",
  cryptophyllium = "CM1465XX.1",
  cli            = "scaffold_2",
  axg_A1         = "chr02_A1",
  axg_A3_B       = "chr02_B",
  axi_A          = "chr02_A",
  axi_B1         = "chr02_B1",
  axp_A1         = "chr02_A1",
  axp_B          = "chr02_B",
  axx_A1         = "chr02_A1"
)

x_chr[c("bacillus", "cryptophyllium", "dryococelus", "timemacris")] <-
  c("NC_086331.1", "CM146556.1", "CM057009.1", "CM115237.1")

# One-to-one orthologs ----
bed <- as.data.table(bed)
bed <- bed[isArrayRep == TRUE]
bed[, og_id := as.character(globOG)]

n_genomes <- uniqueN(bed$genome)

og_counts <- bed[, .N, by = .(og_id, genome)]
sco <- og_counts[, .(n_gen = .N, all_one = all(N == 1)), by = og_id][
  n_gen == n_genomes & all_one == TRUE, og_id]

length(sco) #6128

# Label X vs autosome ----
sco_tab <- bed[og_id %in% sco] %>%
  as_tibble() %>%
  mutate(ChrType = if_else(chr == x_chr[genome], "X", "Autosome")) %>%
  select(og_id, genome, ChrType) %>%
  pivot_wider(names_from = genome, values_from = ChrType)


# X conservation relative to T. cristinae reference ----
REF <- "timemacris"

x_cons <- map_dfr(setdiff(names(x_chr), REF), function(g) {
  ref   <- factor(sco_tab[[REF]], levels = c("X", "Autosome"))
  other <- factor(sco_tab[[g]],   levels = c("X", "Autosome"))
  tab   <- table(ref, other)
  tibble(
    genome        = g,
    n_ref_X       = sum(tab["X", ]),          # X-linked in reference
    n_ref_A       = sum(tab["Autosome", ]),   # autosomal in reference
    n_X           = sum(tab[, "X"]),          # X-linked in this genome
    n_A           = sum(tab[, "Autosome"]),   # autosomal in this genome
    n_X_to_X      = tab["X", "X"],            # X in both
    n_X_to_A      = tab["X", "Autosome"],     # ref X, autosomal here
    n_A_to_X      = tab["Autosome", "X"],     # ref autosomal, X here
    pct_X_stays_X = 100 * tab["X", "X"] / sum(tab["X", ]),
    pct_A_moves_X = 100 * tab["Autosome", "X"] / sum(tab["Autosome", ]),
    fisher_p      = fisher.test(tab)$p.value
  )
})

x_cons %>% View()



# X conservation relative to B. rossius reference -----------------------------------------------------------------------

REF <- "bacillus"

x_cons <- map_dfr(setdiff(names(x_chr), REF), function(g) {
  ref   <- factor(sco_tab[[REF]], levels = c("X", "Autosome"))
  other <- factor(sco_tab[[g]],   levels = c("X", "Autosome"))
  tab   <- table(ref, other)
  tibble(
    genome        = g,
    n_ref_X       = sum(tab["X", ]),       # X orthologs in Bacillus
    n_X_to_X      = tab["X", "X"],         # of those, X-linked in this genome
    pct_X_stays_X = round(100 * tab["X", "X"] / sum(tab["X", ]), 1),
    n_A_to_X      = tab["Autosome", "X"],  # Bacillus autosomal, X-linked here
    pct_A_moves_X = round(100 * tab["Autosome", "X"] / sum(tab["Autosome", ]), 1)
  )
})

x_cons









