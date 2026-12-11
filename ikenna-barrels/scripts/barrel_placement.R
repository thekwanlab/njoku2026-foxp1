library(tidyverse)

# ── User-adjustable settings ────────────────────────────────────────────────
plot_title      <- "Barrel Placement Across Samples"
line_thickness  <- 0.75          # thickness of whiskers and caps
ctrl_palette    <- c("#08306b", "#2166ac", "#006d77", "#2ca25f")  # blue → teal → green
cKO_palette     <- c("#67000d", "#d7191c", "#e66101", "#8c510a")  # red → orange → brown
replicate_gap   <- 0.5           # extra space between samples within a genotype (in barrel widths)
genotype_gap    <- 3             # visual gap between Ctrl and cKO groups (in barrel widths)
# ────────────────────────────────────────────────────────────────────────────

# Run from project root: Rscript scripts/barrel_placement.R

barrel_dir    <- "data/barrel-counts"
metadata_file <- "data/barrel-counts/sample_metadata.csv"
output_dir    <- "results"
dir.create(output_dir, showWarnings = FALSE)

metadata <- read_csv(metadata_file, show_col_types = FALSE) %>%
  filter(sample_id != "Ctrl1")  # imaged at the wrong resolution, excluded from all barrel analyses

read_barrel_file <- function(path, sample_id, genotype) {
  raw <- read_csv(path, show_col_types = FALSE, name_repair = "minimal") %>%
    select(Type, Y) %>%
    drop_na(Type, Y)

  n            <- nrow(raw)
  image_top    <- raw$Y[n - 1]  # 2nd-to-last row = pia (smaller pixel Y)
  image_bottom <- raw$Y[n]      # last row = bottom of cortex (larger pixel Y)

  raw[seq_len(n - 2), ] %>%
    group_by(Type) %>%
    summarise(y_bottom = first(Y), y_top = last(Y), .groups = "drop") %>%
    mutate(
      norm_bottom = (image_bottom - y_bottom) / (image_bottom - image_top),
      norm_top    = (image_bottom - y_top)    / (image_bottom - image_top),
      sample_id   = sample_id,
      genotype    = genotype
    )
}

barrels <- pmap_dfr(
  list(metadata$filename, metadata$sample_id, metadata$genotype),
  function(filename, sample_id, genotype) {
    read_barrel_file(file.path(barrel_dir, filename), sample_id, genotype)
  }
)

ctrl_ids <- metadata %>% filter(genotype == "Ctrl") %>% pull(sample_id)
cKO_ids  <- metadata %>% filter(genotype == "cKO")  %>% pull(sample_id)

barrels <- barrels %>%
  mutate(sample_id = factor(sample_id, levels = c(ctrl_ids, cKO_ids))) %>%
  arrange(sample_id, Type)

sample_summary <- barrels %>%
  count(sample_id, genotype) %>%
  arrange(sample_id) %>%
  mutate(
    sample_idx = row_number() - 1,
    cum_n      = cumsum(n) - n,
    x_start    = cum_n + sample_idx * replicate_gap +
                 if_else(genotype == "cKO", genotype_gap - replicate_gap, 0) + 1
  )

barrels <- barrels %>%
  left_join(sample_summary %>% select(sample_id, x_start), by = "sample_id") %>%
  group_by(sample_id) %>%
  mutate(x_pos = x_start + row_number() - 1) %>%
  ungroup() %>%
  select(-x_start)

sample_ticks <- barrels %>%
  group_by(sample_id) %>%
  summarise(tick_x = mean(x_pos), .groups = "drop")

set.seed(42)
ctrl_colors <- sample(colorRampPalette(ctrl_palette)(length(ctrl_ids)))
cKO_colors  <- sample(colorRampPalette(cKO_palette)(length(cKO_ids)))
color_map   <- setNames(c(ctrl_colors, cKO_colors), c(ctrl_ids, cKO_ids))

cap_w <- 0.35

p <- ggplot(barrels, aes(color = sample_id)) +
  geom_segment(aes(x = x_pos, xend = x_pos,
                   y = norm_bottom, yend = norm_top),
               linewidth = line_thickness) +
  geom_segment(aes(x = x_pos - cap_w, xend = x_pos + cap_w,
                   y = norm_top, yend = norm_top),
               linewidth = line_thickness) +
  geom_segment(aes(x = x_pos - cap_w, xend = x_pos + cap_w,
                   y = norm_bottom, yend = norm_bottom),
               linewidth = line_thickness) +
  scale_color_manual(values = color_map) +
  scale_x_continuous(
    breaks = sample_ticks$tick_x,
    labels = sample_ticks$sample_id,
    expand = c(0.02, 0.02),
    name = NULL
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(0, 1),
    labels = c("subplate", "pia"),
    name = NULL
  ) +
  labs(title = plot_title) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9)
  )

ggsave(file.path(output_dir, "barrel_placement.pdf"), p, width = 10, height = 6)
ggsave(file.path(output_dir, "barrel_placement.png"), p, width = 10, height = 6, dpi = 300)
message("Saved to ", output_dir)

# ── Ctrl vs cKO comparison: Hotelling's T² on barrel (midpoint, height) ─────
# Two dimensions per barrel: midpoint = (norm_top + norm_bottom)/2, height = norm_top - norm_bottom.
# Reported two ways:
#   naive-hotelling       - pools every barrel from every mouse as if independent (pseudoreplicated
#                            across mice -> anti-conservative, reported for reference only)
#   permutation-hotelling - same T² statistic, but the null distribution comes from exactly enumerating
#                            every way to relabel genotype at the mouse level (924 = choose(12,6) ways),
#                            which respects mouse as the true independent unit

hotelling_t2 <- function(x1, x2) {
  n1 <- nrow(x1); n2 <- nrow(x2); p <- ncol(x1)
  xbar1 <- colMeans(x1); xbar2 <- colMeans(x2)
  S_pooled <- ((n1 - 1) * cov(x1) + (n2 - 1) * cov(x2)) / (n1 + n2 - 2)
  diff <- xbar1 - xbar2
  as.numeric((n1 * n2 / (n1 + n2)) * t(diff) %*% solve(S_pooled) %*% diff)
}

barrel_features <- barrels %>%
  mutate(midpoint = (norm_top + norm_bottom) / 2,
         height   = norm_top - norm_bottom) %>%
  select(sample_id, genotype, midpoint, height)

ctrl_mat <- barrel_features %>% filter(genotype == "Ctrl") %>% select(midpoint, height) %>% as.matrix()
cKO_mat  <- barrel_features %>% filter(genotype == "cKO")  %>% select(midpoint, height) %>% as.matrix()

n1 <- nrow(ctrl_mat); n2 <- nrow(cKO_mat); p <- 2
t2_obs <- hotelling_t2(ctrl_mat, cKO_mat)

# naive-hotelling: classical F-reference, treating every barrel as an independent observation
f_stat  <- ((n1 + n2 - p - 1) / ((n1 + n2 - 2) * p)) * t2_obs
p_naive <- pf(f_stat, p, n1 + n2 - p - 1, lower.tail = FALSE)

# permutation-hotelling: exact null from every mouse-level genotype relabeling
mouse_ids <- unique(barrel_features$sample_id)
n_mice    <- length(mouse_ids)
n_ctrl_mice <- barrel_features %>% distinct(sample_id, genotype) %>% filter(genotype == "Ctrl") %>% nrow()

group_a_combos <- combn(n_mice, n_ctrl_mice)
t2_perm <- apply(group_a_combos, 2, function(idx) {
  group_a_ids <- mouse_ids[idx]
  x1 <- barrel_features %>% filter(sample_id %in% group_a_ids)       %>% select(midpoint, height) %>% as.matrix()
  x2 <- barrel_features %>% filter(!sample_id %in% group_a_ids)      %>% select(midpoint, height) %>% as.matrix()
  hotelling_t2(x1, x2)
})
p_perm <- mean(t2_perm >= t2_obs)

pvalue_report <- tibble(
  p_value     = c(p_naive, p_perm),
  test_id     = c("naive-hotelling", "permutation-hotelling"),
  description = c(
    "Two-sample Hotelling's T2 on pooled barrel (midpoint, height), treating every barrel as an independent observation (pseudoreplicated across mice).",
    paste0("Two-sample Hotelling's T2 on pooled barrel (midpoint, height), with an exact p-value from permuting genotype labels at the mouse level (", ncol(group_a_combos), " possible assignments).")
  )
)

write_csv(pvalue_report, file.path(output_dir, "barrel_placement_test_results.csv"))
message("Saved p-value report to ", output_dir)
