library(tidyverse)
library(readxl)

# ── User-adjustable settings ────────────────────────────────────────────────
data_dir <- "data_v2/cell-counts"

# One entry per staining panel. Workbooks are data_dir/P7_<WT|cKO>_<panel>.xlsx, one sheet per replicate.
# cell_type_names: Type legend (Type 1 = Min/Max boundary points; pia = smaller Y, subplate = larger Y)
# selected_samples: replicates shown in the "_selected" CDF variant, per cell type
# files (optional): per-genotype workbook filename overriding the default, e.g. c(WT = "..._new.xlsx")
panels <- list(
  CUX1_CTIP2_FOG2 = list(
    cell_type_names  = c("2" = "CUX1", "3" = "CTIP2", "4" = "FOG2"),
    selected_samples = list(
      CUX1  = c("WT1", "cKO1"),
      CTIP2 = c("WT1", "cKO1"),
      FOG2  = c("WT1", "cKO1")
    )
  ),
  FOXP1_RORB = list(                   # cKO sheets contain no cells (Foxp1 knockout)
    cell_type_names  = c("2" = "FOXP1", "3" = "RORB"),
    selected_samples = list(
      FOXP1 = c("WT1"),
      RORB  = c("WT1")
    )
  ),
  ID2_EdU14.5_SOX5 = list(
    cell_type_names  = c("2" = "ID2", "3" = "SOX5", "4" = "EdU14.5", "5" = "ID2+EdU14.5",
                         "6" = "SOX5+EdU14.5", "7" = "SOX5+ID2+EdU14.5"),
    selected_samples = list(
      "ID2"              = c("WT2", "cKO1"),
      "SOX5"             = c("WT2", "cKO1"),
      "EdU14.5"          = c("WT2", "cKO1"),
      "ID2+EdU14.5"      = c("WT2", "cKO1"),
      "SOX5+EdU14.5"     = c("WT2", "cKO1"),
      "SOX5+ID2+EdU14.5" = c("WT2", "cKO1")
    ),
    files = c(WT = "P7_WT_ID2_EdU14.5_SOX5_new.xlsx")
  ),
  "EDU14-R_RORA-B_RORB-G" = list(      # cKO sheets contain almost no RORA/RORB cells
    cell_type_names  = c("2" = "EDU14", "3" = "RORA", "4" = "RORB", "5" = "EDU14+RORA",
                         "6" = "EDU14+RORB", "7" = "EDU14+RORA+RORB", "8" = "RORA+RORB"),
    selected_samples = list(
      "EDU14"           = c("WT1", "cKO1"),
      "RORA"            = c("WT1", "cKO1"),
      "RORB"            = c("WT1", "cKO1"),
      "EDU14+RORA"      = c("WT1", "cKO1"),
      "EDU14+RORB"      = c("WT1", "cKO1"),
      "EDU14+RORA+RORB" = c("WT1", "cKO1"),
      "RORA+RORB"       = c("WT1", "cKO1")
    )
  )
)

wt_base_color  <- "#2166ac"   # hue for WT sample lines
cKO_base_color <- "#d7191c"   # hue for cKO sample lines

cdf_sample_alpha    <- 0.3    # opacity of individual sample lines in the "all" CDF plots
sample_line_width   <- 0.6    # line width for individual sample lines
combined_line_width <- 1.2    # line width for pooled genotype lines (and selected samples)
# ────────────────────────────────────────────────────────────────────────────

# Run from project root: Rscript scripts/cell_cdfs.R <panel>
# (or run every panel with: bash scripts/run_cell_cdfs.sh)

panel <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(panel) || !panel %in% names(panels)) {
  stop("Usage: Rscript scripts/cell_cdfs.R <panel>, where <panel> is one of: ",
       paste(names(panels), collapse = ", "))
}
cell_type_names  <- panels[[panel]]$cell_type_names
selected_samples <- panels[[panel]]$selected_samples

output_dir <- file.path("results", "cell_cdfs", panel)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

genotypes <- c("WT", "cKO")

# Sheet names look like "P7_WT2_CUX1_..."; a missing number means replicate 1
sheet_to_sample_id <- function(sheet) {
  m <- str_match(sheet, "^P7_(WT|cKO)(\\d*)_")
  if (is.na(m[1, 1])) stop("Cannot parse mouse ID from sheet name: ", sheet)
  paste0(m[1, 2], if_else(m[1, 3] == "", "1", m[1, 3]))
}

read_cell_sheet <- function(path, sheet, genotype) {
  sample_id <- sheet_to_sample_id(sheet)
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
    filter(Type != 1) %>%
    mutate(
      norm_y    = (image_bottom - Y) / (image_bottom - image_top),
      sample_id = sample_id,
      genotype  = genotype
    ) %>%
    filter(between(norm_y, 0, 1)) %>%
    select(Type, norm_y, sample_id, genotype)
}

cells <- map_dfr(genotypes, function(genotype) {
  file_name <- panels[[panel]]$files[genotype]
  if (is.null(file_name) || is.na(file_name)) file_name <- paste0("P7_", genotype, "_", panel, ".xlsx")
  path <- file.path(data_dir, file_name)

  # Skip stray sheets that aren't replicates (e.g. an empty "Sheet1")
  sheets <- excel_sheets(path)
  is_replicate <- str_detect(sheets, "^P7_(WT|cKO)")
  for (s in sheets[!is_replicate]) message("Skipping non-replicate sheet '", s, "' in ", file_name)
  map_dfr(sheets[is_replicate], function(sheet) read_cell_sheet(path, sheet, genotype))
})

# Genotypes with no cells (e.g. FOXP1_RORB cKO) are plotted without and skip the KS test
present_genotypes <- intersect(genotypes, unique(cells$genotype))
for (g in setdiff(genotypes, present_genotypes)) message("No cells for genotype ", g, " in ", panel)
cells <- cells %>% mutate(genotype = factor(genotype, levels = present_genotypes))

unknown_ids <- setdiff(unlist(selected_samples), unique(cells$sample_id))
if (length(unknown_ids) > 0) {
  stop("selected_samples contains unknown mouse IDs: ", paste(unknown_ids, collapse = ", "))
}

color_map <- c("WT" = wt_base_color, "cKO" = cKO_base_color)

cdf_base <- function(p, title) {
  p +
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
    labs(title = title) +
    theme_classic(base_size = 12) +
    theme(legend.position = "right")
}

save_cdf <- function(p, file_stem) {
  out_base <- file.path(output_dir, file_stem)
  ggsave(paste0(out_base, ".pdf"), p, width = 3.5, height = 10.5)
  ggsave(paste0(out_base, ".png"), p, width = 3.5, height = 10.5, dpi = 300)
  message("Saved: ", file_stem)
}

for (type_id in names(cell_type_names)) {
  type_name  <- cell_type_names[[type_id]]
  type_cells <- cells %>% filter(Type == as.integer(type_id))
  title      <- paste0(type_id, " - ", type_name)
  file_stem  <- paste0("cell_cdf_", type_id, "_", str_replace_all(type_name, "\\+", "_"))

  # All: individual replicates + pooled genotype line
  p_all <- ggplot(type_cells, aes(x = norm_y, color = genotype)) +
    stat_ecdf(aes(group = sample_id), alpha = cdf_sample_alpha, geom = "step",
              linewidth = sample_line_width) +
    stat_ecdf(aes(group = genotype), geom = "step", linewidth = combined_line_width)
  save_cdf(cdf_base(p_all, title), file_stem)

  # Average: pooled genotype line only
  p_avg <- ggplot(type_cells, aes(x = norm_y, color = genotype)) +
    stat_ecdf(aes(group = genotype), geom = "step", linewidth = combined_line_width)
  save_cdf(cdf_base(p_avg, title), paste0(file_stem, "_average"))

  # Selected: chosen replicates only
  sel_cells <- type_cells %>% filter(sample_id %in% selected_samples[[type_name]])
  p_sel <- ggplot(sel_cells, aes(x = norm_y, color = genotype)) +
    stat_ecdf(aes(group = sample_id), geom = "step", linewidth = combined_line_width)
  save_cdf(cdf_base(p_sel, title), paste0(file_stem, "_selected"))
}

# ── WT vs cKO comparison per cell type: two-sample Kolmogorov-Smirnov test ──
# KS D-statistic = max absolute distance between the two genotypes' pooled ECDFs of norm_y.
# Reported two ways per cell type, mirroring barrel_placement.R's approach:
#   naive-ks       - pools every cell from every mouse as if independent (pseudoreplicated
#                    across mice -> anti-conservative, reported for reference only)
#   permutation-ks - same D statistic, but the null distribution comes from exactly enumerating
#                    every way to relabel genotype at the mouse level (respects mouse as the
#                    true independent unit)

if (length(present_genotypes) < 2) {
  message("Skipping KS test for ", panel, ": only ", present_genotypes, " data")
  quit(save = "no")
}

ks_d_stat <- function(x, y) {
  pts    <- sort(unique(c(x, y)))
  ecdf_x <- ecdf(x)
  ecdf_y <- ecdf(y)
  max(abs(ecdf_x(pts) - ecdf_y(pts)))
}

wt_ids    <- cells %>% filter(genotype == "WT")  %>% distinct(sample_id) %>% pull(sample_id)
cKO_ids   <- cells %>% filter(genotype == "cKO") %>% distinct(sample_id) %>% pull(sample_id)
mouse_ids <- c(wt_ids, cKO_ids)

group_a_combos <- combn(length(mouse_ids), length(wt_ids))

test_results <- map_dfr(names(cell_type_names), function(type_id) {
  type_name  <- cell_type_names[[type_id]]
  type_cells <- cells %>% filter(Type == as.integer(type_id))

  wt_vec  <- type_cells %>% filter(genotype == "WT")  %>% pull(norm_y)
  cKO_vec <- type_cells %>% filter(genotype == "cKO") %>% pull(norm_y)

  # A genotype with no cells of this type (e.g. RORB in cKO) leaves nothing to compare
  if (length(wt_vec) == 0 || length(cKO_vec) == 0) {
    missing_g <- if (length(wt_vec) == 0) "WT" else "cKO"
    message("Skipping KS test for ", type_name, ": no ", missing_g, " cells")
    return(tibble(
      cell_type_id   = type_id,
      cell_type_name = type_name,
      D_statistic    = NA_real_,
      p_value        = NA_real_,
      test_id        = c("naive-ks", "permutation-ks"),
      description    = paste0("Skipped: no ", missing_g, " cells of this type.")
    ))
  }

  d_obs   <- ks_d_stat(wt_vec, cKO_vec)

  p_naive <- suppressWarnings(ks.test(wt_vec, cKO_vec)$p.value)

  d_perm <- apply(group_a_combos, 2, function(idx) {
    group_a_ids <- mouse_ids[idx]
    x <- type_cells %>% filter(sample_id %in% group_a_ids)  %>% pull(norm_y)
    y <- type_cells %>% filter(!sample_id %in% group_a_ids) %>% pull(norm_y)
    ks_d_stat(x, y)
  })
  p_perm <- mean(d_perm >= d_obs)

  tibble(
    cell_type_id   = type_id,
    cell_type_name = type_name,
    D_statistic    = c(d_obs, d_obs),
    p_value        = c(p_naive, p_perm),
    test_id        = c("naive-ks", "permutation-ks"),
    description    = c(
      "Two-sample Kolmogorov-Smirnov test on pooled cell norm_y, treating every cell as an independent observation (pseudoreplicated across mice).",
      paste0("Two-sample Kolmogorov-Smirnov test on pooled cell norm_y, with an exact p-value from permuting genotype labels at the mouse level (", ncol(group_a_combos), " possible assignments).")
    )
  )
})

write_csv(test_results, file.path(output_dir, "cell_cdf_test_results.csv"))
message("Saved p-value report to ", output_dir)
