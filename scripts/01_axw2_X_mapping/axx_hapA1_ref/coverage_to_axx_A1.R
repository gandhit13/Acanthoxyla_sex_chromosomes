setwd("/nesi/nobackup/ga02470/sex_chromosome/axw2_X/axx_A1_map/")
library(data.table)
library(ggplot2)
library(tidyverse)

# Input mosdepth table ----------------------------------------------------

dt_female <- fread("unfiltered/cov.500kbpwin.mq60.axw2_illum_to_axx_A1_softmasked.sorted.regions.bed.gz") %>%
  rename(scaffold = V1, start = V2, end = V3, cov = V4)

dt_male <- fread("unfiltered/cov.500kbpwin.mq60.axx501_ont_to_axx_A1_softmasked.regions.bed.gz") %>%
  rename(scaffold = V1, start = V2, end = V3, cov = V4)

# Quick sanity check
## no of windows per scaffold
dt_female[, .N, by = scaffold]
dt_male[, .N, by = scaffold]

## range of coverage 
dt_female[, range(cov)] #0 to 370.43
dt_male[, range(cov)] #0 to 531.23

## proportion of scf with zero coverage
dt_female[cov == 0, .N] / nrow(dt_female) # 0.5%
dt_male[cov == 0, .N] / nrow(dt_male) # 0.2%

## coverage at different quantiles
quantile(dt_female$cov, probs = c(0.25, 0.50, 0.75, 0.90, 0.99, 0.999))
## 25%      50%      75%      90%      99%    99.9% 
## 15.93000 18.88000 20.61000 21.61000 27.46120 64.91048 

quantile(dt_male$cov, probs = c(0.25, 0.50, 0.75, 0.90, 0.99, 0.999))
## 25%   50%   75%   90%   99% 99.9% 
## 5.9600  8.6500  9.4400 10.1100 16.8112 45.2408 

# Calc median coverage
cov_median_female <- median(dt_female$cov[dt_female$cov > 0]) 
cov_median_female ## 18.9

cov_median_male <- median(dt_male$cov[dt_male$cov > 0])
cov_median_male ## 8.65

# Set upper limit for coverage as 1.5x median cov
upper_cap_female <- cov_median_female * 1.5 
upper_cap_female ## 28.35

upper_cap_male <- cov_median_male * 1.5 
upper_cap_male ## 12.975

# Subset df to get only those scf with coverage < upper_cap
dt_clean_female <-  dt_female[cov <= upper_cap_female & cov > 0]
head(dt_clean_female)

dt_clean_male <- dt_male[cov <= upper_cap_male & cov > 0]
head(dt_clean_male)


# Normalized coverage per chr ---------------------------------------------

# Summarize coverage per chr
summarise_cov <- function(dt_clean) {
  dt_clean %>%
    mutate(window_len = end - start) %>%
    group_by(scaffold) %>%
    summarise(
      total_length = sum(window_len),
      mean_cov     = sum(cov * window_len) / sum(window_len),
      .groups      = "drop"
    ) %>%
    filter(total_length >= 1e5) %>%
    mutate(norm_cov = mean_cov / median(mean_cov))
}

# Male cov per chr
contig_cov_male   <- summarise_cov(dt_clean_male)
contig_cov_male

# Female cov per chr
contig_cov_female <- summarise_cov(dt_clean_female)
contig_cov_female

# Male:female cov per chr
contig_cov_mf <- left_join(x = contig_cov_male, 
                            y = contig_cov_female,
                            by = "scaffold") %>% 
  mutate(MF_norm_cov = norm_cov.x / norm_cov.y)
contig_cov_mf

# Histogram showing normalized cov
ggplot(contig_cov_male, aes(x = scaffold, y = norm_cov)) +
  geom_col() +
  geom_hline(yintercept = c(0.5, 1.0), linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  scale_y_continuous(limits = c(0, 1.2)) +
  labs(x = NULL, y = "Normalised coverage",
       title = "Male coverage on AXX_A1 scaffolds") +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x        = element_text(angle = 45, hjust = 1),
    axis.line          = element_line(linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin        = margin(8, 8, 8, 8)
  )  
  
ggplot(contig_cov_female, aes(x = scaffold, y = norm_cov)) +
  geom_col() +
  geom_hline(yintercept = c(0.5, 1.0), linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  scale_y_continuous(limits = c(0, 1.2)) +
  labs(x = NULL, y = "Normalised coverage",
       title = "Female coverage on AXX_A1 scaffolds") +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x        = element_text(angle = 45, hjust = 1),
    axis.line          = element_line(linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin        = margin(8, 8, 8, 8)
  )  

ggplot(contig_cov_mf, aes(x = scaffold, y = MF_norm_cov)) +
  geom_col() +
  geom_hline(yintercept = c(0.5, 1.0), linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  scale_y_continuous(limits = c(0, 1.2)) +
  labs(x = NULL, y = "M/F normalised coverage",
       title = "Male:female coverage on AXX_A1 scaffolds") +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x        = element_text(angle = 45, hjust = 1),
    axis.line          = element_line(linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin        = margin(8, 8, 8, 8)
  )  


# Sliding window along AXX_A1 ---------------------------------------------

# Normalize coverage per sliding window
dt_clean_female <- dt_clean_female %>% mutate(norm_cov = cov/cov_median_female)
dt_clean_female

dt_clean_male <- dt_clean_male %>% mutate(norm_cov = cov/cov_median_male)
dt_clean_male

# Male:female cov 
## filtered low coverage windows with norm_cov < 0.3x
dt_ratio <- inner_join(
  dt_clean_male %>% select(scaffold, start, end, male_cov = cov, male_norm = norm_cov),
  dt_clean_female %>% select(scaffold, start, end, female_cov = cov, female_norm = norm_cov),
  by = c("scaffold", "start", "end")) %>%
  filter(male_norm > 0.2 & female_norm > 0.2) %>% 
  mutate(mf_ratio = male_norm / female_norm) %>% 
  mutate(log2_mf_ratio = log2(mf_ratio + 0.5))

# Extract chr02_A1
dt_ratio_chr02 <- dt_ratio %>%
  filter(scaffold == "chr02_A1") %>% 
  mutate(pos_mb = (start + end) / 2 / 1e6)
  
head(dt_ratio_chr02)
dim(dt_ratio_chr02)

# Plot

## male
ggplot(dt_ratio_chr02, aes(x = pos_mb, y = male_norm)) +
  geom_line(colour = "#534AB7", linewidth = 0.3, alpha = 0.8) +
  coord_cartesian(ylim = c(0, 1.5)) +
  labs(x = "chr02_A1", y = "Normalized coverage", 
       title = "Male coverage on chr02_A1")+
  theme_bw(base_size = 11)+
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.border = element_rect(linewidth = 0.6),
    plot.title = element_text(size = 10, hjust = 0), 
    axis.title = element_text(size = 9), 
    axis.text = element_text(size =7) 
  )

ggsave("male_norm_coverage_AXXchr02A1.pdf", width = 6, height = 3)

ggplot(dt_ratio_chr02, aes(x = pos_mb, y = male_cov)) +
  geom_line(colour = "#534AB7", linewidth = 0.3, alpha = 0.8) +
  labs(x = "chr02_A1", y = "Read coverage", 
       title = "Male coverage on chr02_A1")+
  theme_bw(base_size = 11)+
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.border = element_rect(linewidth = 0.6),
    plot.title = element_text(size = 10, hjust = 0), 
    axis.title = element_text(size = 9), 
    axis.text = element_text(size =7) 
  )

ggsave("male_coverage_AXXchr02A1.pdf", width = 6, height = 3)

## female
ggplot(dt_ratio_chr02, aes(x = pos_mb, y = female_norm)) +
  geom_line(colour = "#534AB7", linewidth = 0.3, alpha = 0.8) +
  coord_cartesian(ylim = c(0, 1.5)) +
  labs(x = "chr02_A1", y = "Normalized coverage", 
       title = "Female coverage on chr02_A1")+
  theme_bw(base_size = 11)+
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.border = element_rect(linewidth = 0.6),
    plot.title = element_text(size = 10, hjust = 0), 
    axis.title = element_text(size = 9), 
    axis.text = element_text(size =7) 
  )

ggsave("female_norm_coverage_AXXchr02A1.pdf", width = 6, height = 3)

ggplot(dt_ratio_chr02, aes(x = pos_mb, y = female_cov)) +
  geom_line(colour = "#534AB7", linewidth = 0.3, alpha = 0.8) +
  labs(x = "chr02_A1", y = "Read coverage", 
       title = "Female coverage on chr02_A1")+
  theme_bw(base_size = 11)+
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.border = element_rect(linewidth = 0.6),
    plot.title = element_text(size = 10, hjust = 0), 
    axis.title = element_text(size = 9), 
    axis.text = element_text(size =7) 
  )

ggsave("female_coverage_AXXchr02A1.pdf", width = 6, height = 3)


## male:female
ggplot(dt_ratio_chr02, aes(x = pos_mb, y = log2_mf_ratio)) +
  geom_line(colour = "#534AB7", linewidth = 0.3, alpha = 0.8) +
  coord_cartesian(ylim = c(-0.5, 2.5)) +
  labs(x = "chr02_A1", y = "log2(M/F) normalized coverage", 
       title = "Log2 (Male/female) coverage on chr02_A1")+
  theme_bw(base_size = 11)+
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.border = element_rect(linewidth = 0.6),
    plot.title = element_text(size = 10, hjust = 0), 
    axis.title = element_text(size = 9), 
    axis.text = element_text(size =7) 
  )

ggsave("log2mf_norm_coverage_AXXchr02A1.pdf", width = 6, height = 3)

ggplot(dt_ratio_chr02, aes(x = pos_mb, y = mf_ratio)) +
  geom_line(colour = "#534AB7", linewidth = 0.3, alpha = 0.8) +
  coord_cartesian(ylim = c(0, 2.5)) +
  labs(x = "chr02_A1", y = "Normalized coverage", 
       title = "Male/female coverage on chr02_A1") +
  theme_bw(base_size = 11)+
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.border = element_rect(linewidth = 0.6),
    plot.title = element_text(size = 10, hjust = 0), 
    axis.title = element_text(size = 9), 
    axis.text = element_text(size =7) 
  )

ggsave("mf_norm_coverage_AXXchr02A1.pdf", width = 6, height = 3)


# Male and female coverage along the neo-X ----

library(zoo)

## XL / XR boundary on chr02_A1 (Mb) ----
XL_END_MB <- 000   # <- set to the XL/XR breakpoint on chr02_A1

## Long format: one row per window per sex ----
cov_long <- dt_ratio_chr02 %>%
  dplyr::select(pos_mb, Male = male_norm, Female = female_norm) %>%
  tidyr::pivot_longer(c(Male, Female), names_to = "Sex", values_to = "norm_cov") %>%
  dplyr::group_by(Sex) %>%
  dplyr::arrange(pos_mb, .by_group = TRUE) %>%
  # rolling mean over 5 x 500-kb windows (2.5 Mb) to smooth noise
  dplyr::mutate(norm_cov_smooth = zoo::rollmean(norm_cov, k = 5, fill = NA, align = "center")) %>%
  dplyr::ungroup()

## Plot ----
# Male coverage along the neo-X ----
p_cov <- dt_ratio_chr02 %>%
  dplyr::mutate(pos_mb = (start + end) / 2 / 1e6) %>%
  ggplot(aes(pos_mb, male_norm)) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey40", linewidth = 0.4) +
  geom_line(colour = "#7B5EA7", linewidth = 0.4) +
  scale_y_continuous(limits = c(0, 1.5), breaks = c(0, 0.5, 1, 1.5)) +
  scale_x_continuous(breaks = seq(0, 600, 200),
                     minor_breaks = seq(0, 600, 100),
                     limits = c(0, 600),
                     guide = guide_axis(minor.ticks = TRUE)) +
  labs(x = "Position on neo-X (Mb)", y = "Normalised male coverage") +
  theme_classic(base_size = 12) +
  theme(axis.text = element_text(colour = "black"))

p_cov
ggsave("male_norm_coverage_neoX.pdf", p_cov, width = 7, height = 3)


# Male and female normalised coverage along the neo-X ----

cov_long <- dt_ratio_chr02 %>%
  dplyr::mutate(pos_mb = (start + end) / 2 / 1e6) %>%
  dplyr::select(pos_mb, Male = male_norm, Female = female_norm) %>%
  tidyr::pivot_longer(c(Male, Female), names_to = "Sex", values_to = "norm_cov")

p_cov <- ggplot(cov_long, aes(pos_mb, norm_cov, colour = Sex)) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey40", linewidth = 0.4) +
  geom_line(linewidth = 0.4) +
  scale_colour_manual(values = c(Male = "#7B5EA7", Female = "#E08E45"), name = NULL) +
  scale_y_continuous(limits = c(0, 1.5), breaks = c(0, 0.5, 1, 1.5)) +
  scale_x_continuous(breaks = seq(0, 600, 200),
                     minor_breaks = seq(0, 600, 100),
                     limits = c(0, 600),
                     guide = guide_axis(minor.ticks = TRUE)) +
  labs(x = "Position on neo-X (Mb)", y = "Normalised coverage") +
  theme_classic(base_size = 12) +
  theme(axis.text = element_text(colour = "black"),
        legend.position = "top")

p_cov
ggsave("male_female_norm_coverage_neoX.pdf", p_cov, width = 7, height = 3)


# Male coverage along neo-X with XL/XR boundary ----

## Read PAF (C. hookeri chr11 vs axx A1 neo-X)
paf <- read.delim("/nesi/nobackup/ga02470/sex_chromosome/neoX/xlxr_boundary/cli_vs_axxA1_neoX.paf", header = FALSE)[, 1:12]
colnames(paf) <- c("q_name", "q_len", "q_start", "q_end", "strand",
                   "t_name", "t_len", "t_start", "t_end", "n_match", "aln_len", "mapq")

## Keep long unique alignments with MAPQ >= 20, alignment length >= 5000
aln <- paf %>% dplyr::filter(mapq >= 20, aln_len >= 5000)

## Bin into kb per 1-Mb bin along the neo-X
aln_bins <- aln %>%
  # take midpoint of each aln -> and then convert to 1e6
  dplyr::mutate(bin = floor((t_start + t_end) / 2 / 1e6)) %>%
  dplyr::group_by(bin) %>%
  dplyr::summarise(aln_kb = sum(aln_len) / 1e3, .groups = "drop")

aln_bins %>% dplyr::arrange(bin) %>% print(n = 40)   # check by eye where chr11 starts

## XL / XR boundary = start of the chr11 block (Mb) ----

# find coordinate where chr11 starts = 352 Mb
first_bin <- aln_bins %>% dplyr::filter(aln_kb >= 300) %>% dplyr::pull(bin) %>% min()
XL_END_MB <- min(aln$t_start[aln$t_start >= first_bin * 1e6]) / 1e6
XL_END_MB     # should be ~352.6184 Mb

## Top: male coverage ----
p_cov <- dt_ratio_chr02 %>%
  dplyr::mutate(pos_mb = (start + end) / 2 / 1e6) %>%
  ggplot(aes(pos_mb, male_norm)) +
  geom_vline(xintercept = XL_END_MB, linetype = "dotted", linewidth = 0.5) +
  geom_line(colour = "#7B5EA7", linewidth = 0.4) +
  scale_y_continuous(limits = c(0, 1.5), breaks = c(0, 0.5, 1, 1.5)) +
  scale_x_continuous(breaks = seq(0, 600, 200), minor_breaks = seq(0, 600, 100),
                     limits = c(0, 660)) +
  labs(x = NULL, y = "Normalised male coverage") +
  theme_bw(base_size = 12) +
  theme(axis.text = element_text(colour = "black"))

## Bottom: C. hookeri chr11 alignments ----
p_aln <- ggplot(aln_bins, aes(bin + 0.5, aln_kb)) +
  geom_col(width = 1, fill = "grey30") +
  geom_vline(xintercept = XL_END_MB, linetype = "dotted", linewidth = 0.5) +
  scale_x_continuous(breaks = seq(0, 600, 200), minor_breaks = seq(0, 600, 100),
                     limits = c(0, 660)) +
  labs(x = "Position on neo-X (Mb)",
       y = expression(atop("CLI chr11", "alignment (kb/Mb)"))) +
  theme_bw(base_size = 12) +
  theme(axis.text = element_text(colour = "black"))

## Combine ----
p_boundary <- p_cov / p_aln + plot_layout(heights = c(3, 1))
p_boundary
ggsave("neoX_boundary_male_cov.pdf", p_boundary, width = 7, height = 4.5)






