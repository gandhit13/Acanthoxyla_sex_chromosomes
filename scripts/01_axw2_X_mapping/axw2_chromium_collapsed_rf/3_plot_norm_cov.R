library(data.table)
library(ggplot2)
library(tidyverse)
setwd("~/00_nesi_projects/ga02470_nobackup/sex_chromosome/axw2_X/2.mosdepth")


# Read mosdepth output
dt <- fread("zcat cov.100bpwin.mq60.axx501_ont_to_AXW2_hap1_softmasked_min10kb.regions.bed.gz") %>%
  rename(scaffold = V1, start = V2, end = V3, cov = V4)


# Quick sanity check
## no of windows per scaffold
dt[, .N, by = scaffold]

## range of coverage 
dt[, range(cov)] #0 to 164,052

## proportion of scf with zero coverage
dt[cov == 0, .N] / nrow(dt) # 7.5%

## coverage at different quantiles
quantile(dt$cov, probs = c(0.25, 0.50, 0.75, 0.90, 0.99, 0.999))
## 25%      50%      75%      90%      99%    99.9% 
##  5.21000  8.16000 11.00000 13.70000 23.39000 76.81214 

# Calc median coverage
cov_median <- median(dt$cov[dt$cov > 0]) ## 8.72

# Set upper limit for coverage as 3x median cov
upper_cap <- cov_median * 3 ## 26.16

# Subset df to get only those scf with coverage < upper_cap
dt_clean <-  dt[cov <= upper_cap & cov > 0]


# Plot with scf < 100 kb --------------------------------------------------


# Make a df with scf lengths, mean cov, normalized mean cov, putative X contigs
  ## filtered out scf < 100,000
contig_cov <- dt_clean %>% 
  mutate(window_len = end - start) %>% 
  group_by(scaffold) %>% 
  summarise(total_length = sum(window_len),
            mean_cov = sum(cov * window_len) / sum(window_len),
            .groups = "drop") %>% 
  filter(total_length >= 1e5) %>% 
  mutate(
    norm_cov = mean_cov / median(mean_cov),
    putative_X = between(norm_cov, 0.35, 0.65)
  )

contig_cov

# Dot plot 
contig_cov %>%
  arrange(desc(total_length)) %>%
  mutate(rank = row_number()) %>%
  ggplot(aes(
    x      = rank,
    y      = norm_cov,
    colour = putative_X,
    size   = log10(total_length)
  )) +
  
  annotate("rect",
           xmin = -Inf, xmax = Inf, ymin = 0.35, ymax = 0.65,
           fill = "#D85A30", alpha = 0.07
  ) +
  geom_hline(yintercept = 0.5, linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  geom_point(alpha = 0.65, stroke = 0) +
  
  scale_colour_manual(
    name   = "Chromosome",
    values = c("FALSE" = "#534AB7", "TRUE" = "#D85A30"),
    labels = c("FALSE" = "Autosome", "TRUE" = "X-linked")
  ) +
  scale_size_continuous(
    name   = "Scaffold length",
    range  = c(1, 5),
    breaks = c(6, 6.5, 7, 7.5),
    labels = c("1 Mb", "3 Mb", "10 Mb", "30 Mb")
  ) +
  
  coord_cartesian(ylim = c(0, 1.5)) +
  
  labs(
    x = "",
    y = "Normalised coverage",
    title = "AXX501 ONT coverage on AXW2 scaffolds > 100 kb"
  ) +
  
  theme_classic(base_size = 11) +
  theme(
    legend.position       = "right",
    legend.box            = "vertical",
    legend.box.background = element_rect(colour = "grey80", linewidth = 0.4, fill = NA),
    legend.box.margin     = margin(4, 4, 4, 4),
    legend.box.spacing    = unit(0.3, "cm"),
    legend.margin         = margin(4, 6, 4, 6),
    legend.key.size       = unit(0.55, "lines"),
    legend.title          = element_text(size = 9, face = "bold"),
    legend.text           = element_text(size = 9),
    axis.title            = element_text(size = 10),
    axis.line             = element_line(linewidth = 0.4),
    panel.grid.major.y    = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin           = margin(8, 8, 8, 8)
  ) +
  guides(
    colour = guide_legend(order = 1, override.aes = list(size = 3)),
    size   = guide_legend(order = 2, override.aes = list(colour = "grey40"))
  )

# Save the plot
ggsave("cov_AXX501_q15ont_to_AXW2_chromium_100kb__1.pdf", width = 10, height = 7)

# Coverage histogram
contig_cov %>%
  ggplot(aes(x = norm_cov, fill = putative_X)) +
  
  annotate("rect",
           xmin = 0.35, xmax = 0.65, ymin = -Inf, ymax = Inf,
           fill = "#D85A30", alpha = 0.07
  ) +
  geom_vline(xintercept = 0.5, linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  geom_histogram(binwidth = 0.015, alpha = 0.8, colour = NA) +
  
  scale_fill_manual(
    name   = "Chromosome",
    values = c("FALSE" = "#534AB7", "TRUE" = "#D85A30"),
    labels = c("FALSE" = "Autosome", "TRUE" = "X-linked")
  ) +
  
  coord_cartesian(xlim = c(0, 2)) +
  
  labs(
    x = "Normalised coverage",
    y = "Number of scaffolds",
    title = "AXX501 ONT coverage on AXW2 scaffolds > 100 kb"
  ) +
  
  theme_classic(base_size = 11) +
  theme(
    legend.position       = "right",
    legend.box            = "vertical",
    legend.box.background = element_rect(colour = "grey80", linewidth = 0.4, fill = NA),
    legend.box.margin     = margin(4, 4, 4, 4),
    legend.margin         = margin(4, 6, 4, 6),
    legend.title          = element_text(size = 9, face = "bold"),
    legend.text           = element_text(size = 9),
    axis.title            = element_text(size = 10),
    axis.line             = element_line(linewidth = 0.4),
    panel.grid.major.y    = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin           = margin(8, 8, 8, 8)
  ) +
  guides(
    fill = guide_legend(order = 1)
  )

# Save the plot
ggsave("cov_AXX501_q15ont_to_AXW2_chromium_100kb__2.pdf", width = 10, height = 7)


# Length of putative X contigs
contig_cov %>% 
  filter(putative_X) %>%
  summarise(
    n_contigs = n(),
    total_length = sum(total_length),
    total_length_Mb = sum(total_length) / 1e6
  )
## 67 scf
## 325,285,080 bp

# Length of autosomal contigs
contig_cov %>% 
  filter(putative_X == F) %>%
  summarise(
    n_contigs = n(),
    total_length = sum(total_length),
    total_length_Mb = sum(total_length) / 1e6
  )
## 856 scf
## 2,212,609,666 bp


# Plot length distribution of X vs autosomal contigs
contig_cov %>%
  filter(!putative_X) %>%
  ggplot(aes(x = total_length / 1e6)) +
  geom_histogram(binwidth = 0.4, fill = "#534AB7", alpha = 0.8, colour = NA) +
  labs(x = "Scaffold length (Mb)", y = "Number of scaffolds", title = "Autosome (AXW2 scaffolds > 100 kb)") +
  theme_classic(base_size = 11) +
  theme(
    axis.title         = element_text(size = 10),
    axis.line          = element_line(linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin        = margin(8, 8, 8, 8)
  )

contig_cov %>%
  filter(putative_X) %>%
  ggplot(aes(x = total_length / 1e6)) +
  geom_histogram(binwidth = 0.4, fill = "#D85A30", alpha = 0.8, colour = NA) +
  labs(x = "Scaffold length (Mb)", y = "Number of scaffolds", title = "X-linked (AXW2 scaffolds > 100 kb)") +
  theme_classic(base_size = 11) +
  theme(
    axis.title         = element_text(size = 10),
    axis.line          = element_line(linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin        = margin(8, 8, 8, 8)
  )



# Plot with scf < 1 Mb --------------------------------------------------


# Make a df with scf lengths, mean cov, normalized mean cov, putative X contigs
## filtered out scf < 1 Mb
contig_cov2 <- dt_clean %>% 
  mutate(window_len = end - start) %>% 
  group_by(scaffold) %>% 
  summarise(total_length = sum(window_len),
            mean_cov = sum(cov * window_len) / sum(window_len),
            .groups = "drop") %>% 
  filter(total_length >= 1e6) %>% 
  mutate(
    norm_cov = mean_cov / median(mean_cov),
    putative_X = between(norm_cov, 0.35, 0.65)
  )

contig_cov2

# Dot plot 
contig_cov2 %>%
  arrange(desc(total_length)) %>%
  mutate(rank = row_number()) %>%
  ggplot(aes(
    x      = rank,
    y      = norm_cov,
    colour = putative_X,
    size   = log10(total_length)
  )) +
  
  annotate("rect",
           xmin = -Inf, xmax = Inf, ymin = 0.35, ymax = 0.65,
           fill = "#D85A30", alpha = 0.07
  ) +
  geom_hline(yintercept = 0.5, linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  geom_point(alpha = 0.65, stroke = 0) +
  
  scale_colour_manual(
    name   = "Chromosome",
    values = c("FALSE" = "#534AB7", "TRUE" = "#D85A30"),
    labels = c("FALSE" = "Autosome", "TRUE" = "X-linked")
  ) +
  scale_size_continuous(
    name   = "Scaffold length",
    range  = c(1, 5),
    breaks = c(6, 6.5, 7, 7.5),
    labels = c("1 Mb", "3 Mb", "10 Mb", "30 Mb")
  ) +
  
  coord_cartesian(ylim = c(0, 1.5)) +
  
  labs(
    x = "",
    y = "Normalised coverage",
    title = "AXX501 ONT coverage on AXW2 scaffolds > 1 Mb"
  ) +
  
  theme_classic(base_size = 11) +
  theme(
    legend.position       = "right",
    legend.box            = "vertical",
    legend.box.background = element_rect(colour = "grey80", linewidth = 0.4, fill = NA),
    legend.box.margin     = margin(4, 4, 4, 4),
    legend.box.spacing    = unit(0.3, "cm"),
    legend.margin         = margin(4, 6, 4, 6),
    legend.key.size       = unit(0.55, "lines"),
    legend.title          = element_text(size = 9, face = "bold"),
    legend.text           = element_text(size = 9),
    axis.title            = element_text(size = 10),
    axis.line             = element_line(linewidth = 0.4),
    panel.grid.major.y    = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin           = margin(8, 8, 8, 8)
  ) +
  guides(
    colour = guide_legend(order = 1, override.aes = list(size = 3)),
    size   = guide_legend(order = 2, override.aes = list(colour = "grey40"))
  )

# Save the plot
ggsave("cov_AXX501_q15ont_to_AXW2_chromium_1mb__1.pdf", width = 10, height = 7)

# Coverage histogram
contig_cov2 %>%
  ggplot(aes(x = norm_cov, fill = putative_X)) +
  
  annotate("rect",
           xmin = 0.35, xmax = 0.65, ymin = -Inf, ymax = Inf,
           fill = "#D85A30", alpha = 0.07
  ) +
  geom_vline(xintercept = 0.5, linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  geom_histogram(binwidth = 0.015, alpha = 0.8, colour = NA) +
  
  scale_fill_manual(
    name   = "Chromosome",
    values = c("FALSE" = "#534AB7", "TRUE" = "#D85A30"),
    labels = c("FALSE" = "Autosome", "TRUE" = "X-linked")
  ) +
  
  coord_cartesian(xlim = c(0, 2)) +
  
  labs(
    x = "Normalised coverage",
    y = "Number of scaffolds",
    title = "AXX501 ONT coverage on AXW2 scaffolds > 1 Mb"
  ) +
  
  theme_classic(base_size = 11) +
  theme(
    legend.position       = "right",
    legend.box            = "vertical",
    legend.box.background = element_rect(colour = "grey80", linewidth = 0.4, fill = NA),
    legend.box.margin     = margin(4, 4, 4, 4),
    legend.margin         = margin(4, 6, 4, 6),
    legend.title          = element_text(size = 9, face = "bold"),
    legend.text           = element_text(size = 9),
    axis.title            = element_text(size = 10),
    axis.line             = element_line(linewidth = 0.4),
    panel.grid.major.y    = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin           = margin(8, 8, 8, 8)
  ) +
  guides(
    fill = guide_legend(order = 1)
  )

# Save the plot
ggsave("cov_AXX501_q15ont_to_AXW2_chromium_1mb__2.pdf", width = 10, height = 7)


# Length of putative X contigs
contig_cov2 %>% 
  filter(putative_X) %>%
  summarise(
    n_contigs = n(),
    total_length = sum(total_length),
    total_length_Mb = sum(total_length) / 1e6
  )
## 43 scf
## 319,013,022 bp

# Length of autosomal contigs
contig_cov2 %>% 
  filter(putative_X == F) %>%
  summarise(
    n_contigs = n(),
    total_length = sum(total_length),
    total_length_Mb = sum(total_length) / 1e6
  )
## 488 contigs
## 2,071,966,226 bp

# List of X-linked scaffolds
X_scf_1mb <- contig_cov2 %>% 
  filter(putative_X) %>% 
  as.data.frame()

write.table(X_scf_1mb, file = "../3.X.fasta/axw2_hap1_X_scf_1mb.tsv",
          sep='\t', quote=F, row.names=F)


# Plot length distribution of X vs autosomal contigs
contig_cov2 %>%
  filter(!putative_X) %>%
  ggplot(aes(x = total_length / 1e6)) +
  geom_histogram(binwidth = 0.4, fill = "#534AB7", alpha = 0.8, colour = NA) +
  labs(x = "Scaffold length (Mb)", y = "Number of scaffolds", title = "Autosome (AXW2 scaffolds > 1 Mb)") +
  theme_classic(base_size = 11) +
  theme(
    axis.title         = element_text(size = 10),
    axis.line          = element_line(linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin        = margin(8, 8, 8, 8)
  )

contig_cov2 %>%
  filter(putative_X) %>%
  ggplot(aes(x = total_length / 1e6)) +
  geom_histogram(binwidth = 0.4, fill = "#D85A30", alpha = 0.8, colour = NA) +
  labs(x = "Scaffold length (Mb)", y = "Number of scaffolds", title = "X-linked (AXW2 scaffolds > 1 Mb)") +
  theme_classic(base_size = 11) +
  theme(
    axis.title         = element_text(size = 10),
    axis.line          = element_line(linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin        = margin(8, 8, 8, 8)
  )


# Plot with scf < 10 kb --------------------------------------------------


# Make a df with scf lengths, mean cov, normalized mean cov, putative X contigs
## filtered out scf < 10 kb
contig_cov3 <- dt_clean %>% 
  mutate(window_len = end - start) %>% 
  group_by(scaffold) %>% 
  summarise(total_length = sum(window_len),
            mean_cov = sum(cov * window_len) / sum(window_len),
            .groups = "drop") %>% 
  filter(total_length >= 1e4) %>% 
  mutate(
    norm_cov = mean_cov / median(mean_cov),
    putative_X = between(norm_cov, 0.35, 0.65)
  )

contig_cov3

# Dot plot 
contig_cov3 %>%
  arrange(desc(total_length)) %>%
  mutate(rank = row_number()) %>%
  ggplot(aes(
    x      = rank,
    y      = norm_cov,
    colour = putative_X,
    size   = log10(total_length)
  )) +
  
  annotate("rect",
           xmin = -Inf, xmax = Inf, ymin = 0.35, ymax = 0.65,
           fill = "#D85A30", alpha = 0.07
  ) +
  geom_hline(yintercept = 0.5, linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  geom_point(alpha = 0.65, stroke = 0) +
  
  scale_colour_manual(
    name   = "Chromosome",
    values = c("FALSE" = "#534AB7", "TRUE" = "#D85A30"),
    labels = c("FALSE" = "Autosome", "TRUE" = "X-linked")
  ) +
  scale_size_continuous(
    name   = "Scaffold length",
    range  = c(1, 5),
    breaks = c(6, 6.5, 7, 7.5),
    labels = c("1 Mb", "3 Mb", "10 Mb", "30 Mb")
  ) +
  
  coord_cartesian(ylim = c(0, 1.5)) +
  
  labs(
    x = "",
    y = "Normalised coverage",
    title = "AXX501 ONT coverage on AXW2 scaffolds > 10 kb"
  ) +
  
  theme_classic(base_size = 11) +
  theme(
    legend.position       = "right",
    legend.box            = "vertical",
    legend.box.background = element_rect(colour = "grey80", linewidth = 0.4, fill = NA),
    legend.box.margin     = margin(4, 4, 4, 4),
    legend.box.spacing    = unit(0.3, "cm"),
    legend.margin         = margin(4, 6, 4, 6),
    legend.key.size       = unit(0.55, "lines"),
    legend.title          = element_text(size = 9, face = "bold"),
    legend.text           = element_text(size = 9),
    axis.title            = element_text(size = 10),
    axis.line             = element_line(linewidth = 0.4),
    panel.grid.major.y    = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin           = margin(8, 8, 8, 8)
  ) +
  guides(
    colour = guide_legend(order = 1, override.aes = list(size = 3)),
    size   = guide_legend(order = 2, override.aes = list(colour = "grey40"))
  )

# Save the plot
ggsave("cov_AXX501_q15ont_to_AXW2_chromium_10kb__1.pdf", width = 10, height = 7)

# Coverage histogram
contig_cov3 %>%
  ggplot(aes(x = norm_cov, fill = putative_X)) +
  
  annotate("rect",
           xmin = 0.35, xmax = 0.65, ymin = -Inf, ymax = Inf,
           fill = "#D85A30", alpha = 0.07
  ) +
  geom_vline(xintercept = 0.5, linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  geom_histogram(binwidth = 0.015, alpha = 0.8, colour = NA) +
  
  scale_fill_manual(
    name   = "Chromosome",
    values = c("FALSE" = "#534AB7", "TRUE" = "#D85A30"),
    labels = c("FALSE" = "Autosome", "TRUE" = "X-linked")
  ) +
  
  coord_cartesian(xlim = c(0, 2)) +
  
  labs(
    x = "Normalised coverage",
    y = "Number of scaffolds",
    title = "AXX501 ONT coverage on AXW2 scaffolds > 10 kb"
  ) +
  
  theme_classic(base_size = 11) +
  theme(
    legend.position       = "right",
    legend.box            = "vertical",
    legend.box.background = element_rect(colour = "grey80", linewidth = 0.4, fill = NA),
    legend.box.margin     = margin(4, 4, 4, 4),
    legend.margin         = margin(4, 6, 4, 6),
    legend.title          = element_text(size = 9, face = "bold"),
    legend.text           = element_text(size = 9),
    axis.title            = element_text(size = 10),
    axis.line             = element_line(linewidth = 0.4),
    panel.grid.major.y    = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin           = margin(8, 8, 8, 8)
  ) +
  guides(
    fill = guide_legend(order = 1)
  )

# Save the plot
ggsave("cov_AXX501_q15ont_to_AXW2_chromium_10kb__2.pdf", width = 10, height = 7)


# Length of putative X contigs
contig_cov3 %>% 
  filter(putative_X) %>%
  summarise(
    n_contigs = n(),
    total_length = sum(total_length),
    total_length_Mb = sum(total_length) / 1e6
  )
## 1460 scf
## 350,432,964 bp

# Length of autosomal contigs
contig_cov3 %>% 
  filter(putative_X == F) %>%
  summarise(
    n_contigs = n(),
    total_length = sum(total_length),
    total_length_Mb = sum(total_length) / 1e6
  )
## 5871 contigs
## 2,322,270,218 bp


# Plot length distribution of X vs autosomal contigs
contig_cov3 %>%
  filter(!putative_X) %>%
  ggplot(aes(x = total_length / 1e6)) +
  geom_histogram(binwidth = 0.4, fill = "#534AB7", alpha = 0.8, colour = NA) +
  labs(x = "Scaffold length (Mb)", y = "Number of scaffolds", title = "Autosome (AXW2 scaffolds > 1 Mb)") +
  theme_classic(base_size = 11) +
  theme(
    axis.title         = element_text(size = 10),
    axis.line          = element_line(linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin        = margin(8, 8, 8, 8)
  ) +
  coord_cartesian(xlim = c(0,10))

contig_cov3 %>%
  filter(putative_X) %>%
  ggplot(aes(x = total_length / 1e6)) +
  geom_histogram(binwidth = 0.4, fill = "#D85A30", alpha = 0.8, colour = NA) +
  labs(x = "Scaffold length (Mb)", y = "Number of scaffolds", title = "X-linked (AXW2 scaffolds > 1 Mb)") +
  theme_classic(base_size = 11) +
  theme(
    axis.title         = element_text(size = 10),
    axis.line          = element_line(linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin        = margin(8, 8, 8, 8)
  )




