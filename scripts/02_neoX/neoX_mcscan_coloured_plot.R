# MCscan neo-X ribbon plot in ggplot2 ----
library(tidyverse)

setwd("/nesi/nobackup/ga02470/sex_chromosome/mcscan/01_all13")

## Genomes in plot order (top to bottom) ----
genomes <- c("cli_superscf_AGcombined",
             "axp_B_AGcombined_NoUnloc",
             "axg_A3_B_AGcombined_NoUnloc",
             "axi_B1_AGcombined_NoUnloc",
             "axi_B2_AGcombined_NoUnloc",
             "axi_A_AGcombined_NoUnloc",
             "axp_A1_AGcombined_NoUnloc",
             "axp_A2_AGcombined_NoUnloc",
             "axg_A1_AGcombined_NoUnloc",
             "axg_A2_AGcombined_NoUnloc",
             "axx_A1_AGcombined_NoUnloc",
             "axx_A2_AGcombined_NoUnloc",
             "axx_A3_AGcombined_NoUnloc")

pairs <- paste(head(genomes, -1), tail(genomes, -1), sep = ".")

## Track labels and colours ----
tracks <- tibble(
  genome = genomes,
  label  = c('italic("C. hookeri")',
             'italic("A. prasina")~"(AXP) B"',
             'italic("A. prasina")~"(AXG) B"',
             'italic("A. inermis")~"(AXI) B1"',
             'italic("A. inermis")~"(AXI) B2"',
             'italic("A. inermis")~"(AXI) A"',
             'italic("A. prasina")~"(AXP) A1"',
             'italic("A. prasina")~"(AXP) A2"',
             'italic("A. prasina")~"(AXG) A1"',
             'italic("A. prasina")~"(AXG) A2"',
             'italic("A. prasina")~"(AXX) A1"',
             'italic("A. prasina")~"(AXX) A2"',
             'italic("A. prasina")~"(AXX) A3"'),
  col    = c("black", "#D55E00", "#0072B2", "#009E73", "#009E73", "#009E73",
             "#D55E00", "#D55E00", "#0072B2", "#0072B2", "#E69F00", "#E69F00", "#E69F00"),
  y      = -(seq_along(genomes) - 1))

arm_cols <- c(XL = "#CC79A7", XR = "#56B4E9")   # ribbon colours

## Chromosomes to plot (from seqids_X; "-" = reversed) ----
seqids <- read_lines("seqids_X") %>% str_split(",")
names(seqids) <- genomes

seq_tab <- tibble(genome  = rep(genomes, lengths(seqids)),
                  chr_raw = unlist(seqids)) %>%
  mutate(chr  = str_remove(chr_raw, "-$"),     # clean chromosome name
         flip = str_ends(chr_raw, "-")) %>%    # TRUE = reversed
  group_by(genome) %>%
  mutate(ord = row_number()) %>%
  ungroup()
seq_tab

## Gene positions from bed files ----
bed_list <- list()
for (g in genomes) {
  bed_list[[g]] <- read_tsv(paste0(g, ".bed"), col_names = FALSE,
                            col_types = cols(.default = "c")) %>%
    transmute(genome = g, chr = X1, start = as.numeric(X2),
              end = as.numeric(X3), gene = X4)
}
genes <- bind_rows(bed_list) %>%
  inner_join(seq_tab %>% select(genome, chr), by = c("genome", "chr"))

genes %>% dplyr::count(genome, chr) %>% print(n = Inf)   # check: all chromosomes present

## Chromosome layout (each track scaled to the same width) ----
gap <- 0.02

chroms <- genes %>%
  group_by(genome, chr) %>%
  summarise(len = max(end), .groups = "drop") %>%
  left_join(seq_tab, by = c("genome", "chr")) %>%
  arrange(genome, ord) %>%
  group_by(genome) %>%
  mutate(scale = (1 - gap * (n() - 1)) / sum(len),
         x0    = (cumsum(len) - len) * scale + gap * (row_number() - 1),
         x1    = x0 + len * scale) %>%
  ungroup() %>%
  left_join(tracks %>% select(genome, y), by = "genome")

genes <- genes %>%
  left_join(chroms %>% select(genome, chr, len, flip, x0, scale, y), by = c("genome", "chr")) %>%
  mutate(mid = (start + end) / 2,
         mid = ifelse(flip, len - mid, mid),    # reverse flipped chromosomes
         x   = x0 + mid * scale)

## Label genes XL / XR (seed from C. hookeri, pass down via anchors) ----
arm <- genes %>%
  filter(genome == genomes[1]) %>%
  mutate(arm = case_when(chr == "scaffold_2" ~ "XL",
                         chr %in% c("scaffold_11", "scaffold_13", "scaffold_17") ~ "XR")) %>%
  filter(!is.na(arm)) %>%
  select(genome, gene, arm)

for (i in seq_along(pairs)) {
  anc <- read_tsv(paste0(pairs[i], ".lifted.anchors"), comment = "#",
                  col_names = c("g1", "g2", "score"), col_types = "ccc")
  new <- anc %>%
    inner_join(arm %>% filter(genome == genomes[i]), by = c("g1" = "gene")) %>%
    transmute(genome = genomes[i + 1], gene = g2, arm)
  arm <- bind_rows(arm, new) %>% distinct(genome, gene, .keep_all = TRUE)
}
arm %>% dplyr::count(genome, arm) %>% print(n = Inf)   # check: XL and XR in every genome

## Ribbons from anchors, split into XL / XR runs ----
h  <- 0.07                        # half bar height
tt <- seq(0, 1, length.out = 30)  # points along each curve

rib_list <- list()
for (i in seq_along(pairs)) {
  pos1 <- genes %>% filter(genome == genomes[i])     %>% select(gene, x1 = x, y1 = y)
  pos2 <- genes %>% filter(genome == genomes[i + 1]) %>% select(gene, x2 = x, y2 = y)
  arm1 <- arm   %>% filter(genome == genomes[i])     %>% select(gene, arm)
  
  # Anchor pairs; lines starting with "#" separate blocks
  anc <- tibble(line = read_lines(paste0(pairs[i], ".anchors.new"))) %>%
    mutate(block = cumsum(str_starts(line, "#"))) %>%
    filter(!str_starts(line, "#")) %>%
    separate(line, into = c("g1", "g2", "score"), sep = "\t", fill = "right") %>%
    inner_join(pos1, by = c("g1" = "gene")) %>%
    inner_join(pos2, by = c("g2" = "gene")) %>%
    left_join(arm1,  by = c("g1" = "gene")) %>%
    mutate(arm = replace_na(arm, "other"))
  
  # Split each block wherever the arm label changes
  segs <- anc %>%
    group_by(block) %>%
    arrange(x1, .by_group = TRUE) %>%
    mutate(run = cumsum(arm != dplyr::lag(arm, default = dplyr::first(arm)))) %>%
    group_by(block, run, arm) %>%
    summarise(a = dplyr::first(x1), b = dplyr::last(x1),     # top edge
              d = dplyr::first(x2), c = dplyr::last(x2),     # bottom edge (keeps inversions)
              y1 = dplyr::first(y1) - h, y2 = dplyr::first(y2) + h,
              .groups = "drop") %>%
    mutate(block = paste(i, block, run))
  
  # Polygon: top a->b, curve b->c, bottom c->d, curve d->a
  rib_list[[i]] <- bind_rows(
    segs %>% transmute(block, arm, ord = 1, x = a, y = y1),
    segs %>% transmute(block, arm, ord = 2, x = b, y = y1),
    segs %>% crossing(tt = tt) %>%
      transmute(block, arm, ord = 3 + tt,
                x = b + (c - b) * (3 * tt^2 - 2 * tt^3), y = y1 + (y2 - y1) * tt),
    segs %>% transmute(block, arm, ord = 5, x = d, y = y2),
    segs %>% crossing(tt = tt) %>%
      transmute(block, arm, ord = 6 + tt,
                x = d + (a - d) * (3 * tt^2 - 2 * tt^3), y = y2 + (y1 - y2) * tt))
}

ribbons <- bind_rows(rib_list) %>% arrange(block, ord)

ribbons %>% distinct(block, arm) %>% dplyr::count(arm)   # check

## XL / XR brackets under the bottom neo-X ----
bracket_y <- min(tracks$y) - 0.3

# Labelled genes on the bottom neo-X, ordered along the chromosome
bottom <- genes %>%
  filter(genome == dplyr::last(genomes)) %>%
  inner_join(arm %>% filter(genome == dplyr::last(genomes)) %>% select(gene, arm), by = "gene") %>%
  arrange(x)

# Which arm sits on the left (lower median position)
left_arm  <- bottom %>% group_by(arm) %>% summarise(m = median(x)) %>% arrange(m) %>% pull(arm)
right_arm <- left_arm[2]
left_arm  <- left_arm[1]

# Boundary = position that puts the most genes on their correct side
correct  <- cumsum(bottom$arm == left_arm) +                         # left-arm genes left of cut
  (sum(bottom$arm == right_arm) - cumsum(bottom$arm == right_arm))  # right-arm genes right of cut
boundary <- bottom$x[which.max(correct)]

# Chromosome ends of the bottom neo-X
bottom_chr <- chroms %>% filter(genome == dplyr::last(genomes))

arm_span <- tibble(arm  = c(left_arm, right_arm),
                   xmin = c(bottom_chr$x0, boundary),
                   xmax = c(boundary, bottom_chr$x1)) %>%
  mutate(label = c(XL = "XL", XR = "XR")[arm],
         col   = arm_cols[arm])
arm_span   # check: XL and XR meet at the boundary, no overlap

## Top labels for C. hookeri chromosomes ----
top_labs <- chroms %>%
  filter(genome == genomes[1]) %>%
  mutate(label = case_when(chr == "scaffold_2"  ~ "X chromosome",
                           chr == "scaffold_11" ~ "Chr11",
                           chr == "scaffold_13" ~ "Chr13",
                           chr == "scaffold_17" ~ "Chr17"))

## Plot ----
# colours stored in data so ribbons and chromosomes share one fill scale
ribbons_col <- ribbons %>% 
  filter(arm != "other") %>%                 # drop grey (unlabelled) ribbons
  mutate(fill_col = arm_cols[arm])

chroms_col <- chroms %>% 
  left_join(tracks %>% select(genome, col), by = "genome")

p_neoX <- ggplot() +
  # ribbons
  geom_polygon(data = ribbons_col,
               aes(x, y, group = block, fill = fill_col), alpha = 0.6, colour = NA) +
  # chromosomes coloured by lineage
  geom_rect(data = chroms_col, aes(xmin = x0, xmax = x1, ymin = y - h, ymax = y + h, fill = col),
            colour = "black", linewidth = 0.2) +
  # XL / XR brackets
  geom_segment(data = arm_span, aes(x = xmin, xend = xmax, y = bracket_y, yend = bracket_y, colour = col),
               linewidth = 0.8) +
  geom_segment(data = arm_span, aes(x = xmin, xend = xmin, y = bracket_y, yend = bracket_y + 0.1, colour = col),
               linewidth = 0.8) +
  geom_segment(data = arm_span, aes(x = xmax, xend = xmax, y = bracket_y, yend = bracket_y + 0.1, colour = col),
               linewidth = 0.8) +
  # track and chromosome labels
  geom_text(data = tracks, aes(x = -0.02, y = y, label = label, colour = col),
            parse = TRUE, hjust = 1, size = 4.5) +
  geom_text(data = top_labs, aes(x = (x0 + x1) / 2, y = y + 0.25, label = label), size = 4.5) +
  geom_text(data = arm_span, aes(x = (xmin + xmax) / 2, y = bracket_y - 0.2, label = label, colour = col),
            size = 4.5) +
  annotate("text", x = 0.5, y = bracket_y - 0.55, label = "Neo-X chromosome", size = 3.8) +
  scale_colour_identity() +
  scale_fill_identity() +
  coord_cartesian(xlim = c(-0.4, 1.01), clip = "off") +
  theme_void() +
  theme(legend.position = "none", plot.margin = margin(10, 10, 10, 10))

p_neoX
ggsave("neoX_mcscan_arms.pdf", p_neoX, width = 9, height = 9)



