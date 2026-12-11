library(tidyverse)
library(readxl)

# ── User-adjustable settings ────────────────────────────────────────────────
data_dir   <- "data_v2/cell-counts"
output_dir <- file.path("results", "cell_cdfs", "EDU-only")

# EdU cells pooled across counting batches. The EdU Type differs per batch, so each batch
# names its own workbooks and EdU Type id (EdU14 and EdU14.5 are treated as the same population).
batches <- list(
  ID2_EdU14.5_SOX5 = list(
    edu_type = 4,                       # "EdU14.5"
    files    = c(WT = "P7_WT_ID2_EdU14.5_SOX5_new.xlsx", cKO = "P7_cKO_ID2_EdU14.5_SOX5.xlsx")
  ),
  "EDU14-R_RORA-B_RORB-G" = list(
    edu_type = 2,                       # "EDU14"
    files    = c(WT = "P7_WT_EDU14-R_RORA-B_RORB-G.xlsx", cKO = "P7_cKO_EDU14-R_RORA-B_RORB-G.xlsx")
  )
)

plot_title <- "EdU (E14 + E14.5)"

wt_base_color  <- "#2166ac"   # hue for WT sample lines
cKO_base_color <- "#d7191c"   # hue for cKO sample lines

cdf_sample_alpha    <- 0.3    # opacity of individual sample lines
sample_line_width   <- 0.6    # line width for individual sample lines
combined_line_width <- 1.2    # line width for pooled genotype lines
# ────────────────────────────────────────────────────────────────────────────

# Run from project root: Rscript scripts/edu_cdf.R

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

genotypes <- c("WT", "cKO")

# Sheet names look like "P7_WT2_CUX1_..."; a missing number means replicate 1
sheet_to_sample_id <- function(sheet) {
  m <- str_match(sheet, "^P7_(WT|cKO)(\\d*)_")
  if (is.na(m[1, 1])) stop("Cannot parse mouse ID from sheet name: ", sheet)
  paste0(m[1, 2], if_else(m[1, 3] == "", "1", m[1, 3]))
}

read_edu_sheet <- function(path, sheet, genotype, batch, edu_type) {
  raw <- read_excel(path, sheet = sheet, .name_repair = "unique_quiet") %>%
    select(Type, Y) %>%
    drop_na(Type, Y)

  boundary_y <- raw %>% filter(Type == 1) %>% pull(Y)
  if (length(boundary_y) != 2) {
    stop("Sheet ", sheet, " has ", length(boundary_y), " Type-1 rows (expected 2)")
  }
  image_top    <- min(boundary_y)   # pia
  image_bottom <- max(boundary_y)   # subplate

  raw %>%
    filter(Type == edu_type) %>%
    mutate(
      norm_y   = (image_bottom - Y) / (image_bottom - image_top),
      # Mouse IDs restart in each batch, so a replicate line is one batch's sheet
      sample   = paste(batch, sheet_to_sample_id(sheet), sep = ":"),
      genotype = genotype
    ) %>%
    filter(between(norm_y, 0, 1)) %>%
    select(norm_y, sample, genotype)
}

cells <- imap_dfr(batches, function(b, batch) {
  map_dfr(genotypes, function(genotype) {
    path <- file.path(data_dir, b$files[[genotype]])
    sheets <- excel_sheets(path)
    is_replicate <- str_detect(sheets, "^P7_(WT|cKO)")
    for (s in sheets[!is_replicate]) message("Skipping non-replicate sheet '", s, "' in ", basename(path))
    map_dfr(sheets[is_replicate], function(sheet) read_edu_sheet(path, sheet, genotype, batch, b$edu_type))
  })
}) %>%
  mutate(genotype = factor(genotype, levels = genotypes))

cells %>% count(genotype, sample, name = "n_cells") %>% print(n = Inf)

color_map <- c("WT" = wt_base_color, "cKO" = cKO_base_color)

p <- ggplot(cells, aes(x = norm_y, color = genotype)) +
  stat_ecdf(aes(group = sample), alpha = cdf_sample_alpha, geom = "step",
            linewidth = sample_line_width) +
  stat_ecdf(aes(group = genotype), geom = "step", linewidth = combined_line_width) +
  scale_color_manual(values = color_map, name = NULL) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0, 1),
    labels = c("subplate", "pia"),
    name   = NULL
  ) +
  scale_y_continuous(
    breaks = c(0, 1),
    labels = c(0, 100),
    name   = NULL
  ) +
  coord_flip() +
  labs(title = plot_title) +
  theme_classic(base_size = 12) +
  theme(legend.position = "right")

out_base <- file.path(output_dir, "edu_cdf_combined")
ggsave(paste0(out_base, ".pdf"), p, width = 3.5, height = 10.5)
ggsave(paste0(out_base, ".png"), p, width = 3.5, height = 10.5, dpi = 300)
message("Saved: ", out_base, ".{pdf,png}")

# ── WT vs cKO comparison: two-sample Kolmogorov-Smirnov test (same tests as cell_cdfs.R) ──
#   naive-ks       - pools every cell as if independent (pseudoreplicated; reference only)
#   permutation-ks - same D statistic, with an exact null from every relabeling of genotype
#                    across replicate sheets (each batch's sheet is one unit, as in the plot)

ks_d_stat <- function(x, y) {
  pts    <- sort(unique(c(x, y)))
  ecdf_x <- ecdf(x)
  ecdf_y <- ecdf(y)
  max(abs(ecdf_x(pts) - ecdf_y(pts)))
}

wt_vec  <- cells %>% filter(genotype == "WT")  %>% pull(norm_y)
cKO_vec <- cells %>% filter(genotype == "cKO") %>% pull(norm_y)

d_obs   <- ks_d_stat(wt_vec, cKO_vec)
p_naive <- suppressWarnings(ks.test(wt_vec, cKO_vec)$p.value)

wt_ids    <- cells %>% filter(genotype == "WT")  %>% distinct(sample) %>% pull(sample)
cKO_ids   <- cells %>% filter(genotype == "cKO") %>% distinct(sample) %>% pull(sample)
sample_ids <- c(wt_ids, cKO_ids)

group_a_combos <- combn(length(sample_ids), length(wt_ids))
d_perm <- apply(group_a_combos, 2, function(idx) {
  in_a <- cells$sample %in% sample_ids[idx]
  ks_d_stat(cells$norm_y[in_a], cells$norm_y[!in_a])
})
p_perm <- mean(d_perm >= d_obs)

test_results <- tibble(
  cell_type_name = "EdU (EDU14 + EdU14.5)",
  D_statistic    = c(d_obs, d_obs),
  p_value        = c(p_naive, p_perm),
  test_id        = c("naive-ks", "permutation-ks"),
  description    = c(
    "Two-sample Kolmogorov-Smirnov test on pooled cell norm_y, treating every cell as an independent observation (pseudoreplicated across mice).",
    paste0("Two-sample Kolmogorov-Smirnov test on pooled cell norm_y, with an exact p-value from permuting genotype labels at the replicate-sheet level (",
           ncol(group_a_combos), " possible assignments; each batch's sheet counted as one unit).")
  )
)

write_csv(test_results, file.path(output_dir, "edu_cdf_test_results.csv"))
message("Saved p-value report to ", output_dir)
