#!/usr/bin/env Rscript
# =============================================================================
# Step 5: ggtree phylogenies (PNG 300 dpi + vector EPS) with Country, Host
#         and Mean % Identity to Irish isolates side heatmaps.
#
#   Figure 1: Tier 1 Broad Simbu / ICTV Species Placement (L, M, S AA ML trees)
#   Figure 2: Tier 2 High-Resolution 2026 European Outbreak Phylogeny
#             (Panel A: Concatenated L+M+S NT ML tree, all EU-2026 + Ireland;
#              Panel B: SHAV-EU2 fine-scale zoom with SNP/support detail)
# =============================================================================

suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
  library(ggplot2)
  library(patchwork)
  library(ggnewscale)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
workdir <- if (length(args) >= 1) normalizePath(args[1]) else getwd()
phylo_dir <- file.path(workdir, "results", "phylo")
demar_dir <- file.path(workdir, "results", "demarcation")
diag_dir  <- file.path(workdir, "results", "diagnostics")
fig_dir   <- file.path(workdir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

iso_meta <- read_tsv(file.path(phylo_dir, "isolates_metadata.tsv"), show_col_types = FALSE)
pw_all   <- read_tsv(file.path(demar_dir, "pairwise_identity_all_segments.tsv"), show_col_types = FALSE)
eu2_snps <- read_tsv(file.path(diag_dir, "eu2026_pairwise_snps.tsv"), show_col_types = FALSE)

QUERY_IDS <- iso_meta %>%
  filter(status_group == "Query") %>%
  pull(isolate_key)

TIER1_OUTGROUP <- iso_meta %>%
  filter(status_group == "Outgroup") %>%
  pull(isolate_key) %>%
  head(1)
if (length(TIER1_OUTGROUP) == 0) TIER1_OUTGROUP <- "BUNV_UG_RefSeq"

TIER2_OUTGROUP <- iso_meta %>%
  filter(clade_group == "Shamonda (Historical)", grepl("RefSeq", isolate, fixed = TRUE)) %>%
  pull(isolate_key) %>%
  head(1)
if (length(TIER2_OUTGROUP) == 0) {
  TIER2_OUTGROUP <- iso_meta %>%
    filter(clade_group == "Shamonda (Historical)") %>%
    pull(isolate_key) %>%
    head(1)
}
if (length(TIER2_OUTGROUP) == 0) TIER2_OUTGROUP <- "SHAV_NG_IbAn5550"

# =============================================================================
# Colour Schemes (Clade, Country, Host, and Sequential Forest Green % ID)
# =============================================================================
CLADE_COLOURS <- c(
  "Ireland 2026 (Waterford / Kildare)" = "#DE350B",
  "SHAV-EU2 (Europe 2026)"             = "#0052CC",
  "SHAV-EU1 (Europe 2026)"             = "#5243AA",
  "Shamonda (Historical)"              = "#00A3BF",
  "Schmallenberg virus"                = "#FF991F",
  "Sathuperi / Douglas"                = "#00875A",
  "Other Simbu serogroup"              = "#CD519D",
  "Simbu basal / Outgroup"             = "#42526E"
)

COUNTRY_COLOURS <- c(
  "Ireland"      = "#FF5555",
  "Germany"      = "#3B82F6",
  "Netherlands"  = "#F59E0B",
  "Belgium"      = "#06B6D4",
  "France"       = "#8B5CF6",
  "Switzerland"  = "#10B981",
  "Italy"        = "#EC4899",
  "Japan"        = "#6366F1",
  "Nigeria"      = "#D97706",
  "India"        = "#14B8A6",
  "Australia"    = "#0EA5E9",
  "South Africa" = "#A855F7",
  "Trinidad"     = "#F97316",
  "Uganda"       = "#64748B",
  "Europe"       = "#94A3B8"
)

HOST_COLOURS <- c(
  "Bovine / Buffalo" = "#3C5488",
  "Small ruminant"   = "#91D1C2",
  "Culicoides midge" = "#F39B7F",
  "Mosquito"         = "#8491B4",
  "Equine"           = "#7E6148",
  "Human"            = "#DC0000",
  "Other / Unknown"  = "#D5D8DC"
)

ID_GRADIENT <- c("#F7FCF5", "#C7E9C0", "#74C476", "#238B45", "#00441B")

SHARED_LEGEND_THEME <- theme(
  legend.position = "bottom",
  legend.box = "horizontal",
  legend.box.just = "top",
  legend.box.background = element_rect(color = "#CBD5E1", fill = "#F8FAFC", linewidth = 0.6),
  legend.box.margin = margin(8, 10, 8, 10),
  legend.background = element_rect(color = "#DCE3EA", fill = "white", linewidth = 0.45),
  legend.margin = margin(6, 10, 6, 10),
  legend.spacing.x = unit(0.28, "in"),
  legend.title = element_text(size = 8.8, face = "bold", color = "#172B4D"),
  legend.text = element_text(size = 8.0, color = "#253858"),
  legend.key.size = unit(0.16, "in")
)

safe_root <- function(tr, og) {
  if (og %in% tr$tip.label) {
    tr <- root(tr, outgroup = og, resolve.root = TRUE)
  }
  tr$edge.length[tr$edge.length < 0] <- 0
  ladderize(tr, right = FALSE)
}

parse_support_df <- function(p_data) {
  p_data %>%
    mutate(
      alrt = ifelse(!isTip & grepl("/", label), suppressWarnings(as.numeric(sub("/.*", "", label))), NA_real_),
      ufb  = ifelse(!isTip & grepl("/", label), suppressWarnings(as.numeric(sub(".*/", "", label))), NA_real_),
      support_tier = case_when(
        !isTip & !is.na(alrt) & !is.na(ufb) & alrt >= 90 & ufb >= 70 ~ "Strong (SH-aLRT>=90 & UFB>=70)",
        !isTip & ((!is.na(ufb) & ufb >= 70) | (!is.na(alrt) & alrt >= 80)) ~ "Moderate (UFB>=70 or SH-aLRT>=80)",
        TRUE ~ "Weak / Tip"
      )
    )
}

mean_id_to_ireland <- function(seg_name) {
  # Mean NT and AA % identity of each taxon to the Irish query isolates
  ref_means <- pw_all %>%
    filter(segment == seg_name, query %in% QUERY_IDS) %>%
    group_by(isolate_key = reference_id) %>%
    summarise(
      mean_nt_id = mean(nt_identity_pct, na.rm = TRUE),
      mean_aa_id = mean(aa_identity_pct, na.rm = TRUE),
      .groups = "drop"
    )
  # For query isolates themselves, average identity against the other query isolates
  ie_means <- pw_all %>%
    filter(segment == seg_name, query %in% QUERY_IDS, reference_id %in% QUERY_IDS) %>%
    group_by(isolate_key = query) %>%
    summarise(
      mean_nt_id = mean(nt_identity_pct, na.rm = TRUE),
      mean_aa_id = mean(aa_identity_pct, na.rm = TRUE),
      .groups = "drop"
    )
  missing_ie <- setdiff(QUERY_IDS, ie_means$isolate_key)
  if (length(missing_ie) > 0) {
    ie_means <- bind_rows(
      ie_means,
      tibble(isolate_key = missing_ie, mean_nt_id = 100.0, mean_aa_id = 100.0)
    )
  }
  bind_rows(
    ref_means %>% filter(!(isolate_key %in% QUERY_IDS)),
    ie_means
  )
}

mean_lms_id_to_ireland <- function() {
  res <- eu2_snps %>%
    filter(taxon_a %in% QUERY_IDS, taxon_a != taxon_b) %>%
    group_by(isolate_key = taxon_b) %>%
    summarise(
      mean_lms_nt_id = mean(nt_identity_LMS_pct, na.rm = TRUE),
      mean_lms_snps  = mean(snps_LMS, na.rm = TRUE),
      .groups = "drop"
    )
  missing_q <- setdiff(QUERY_IDS, res$isolate_key)
  if (length(missing_q) > 0) {
    res <- bind_rows(
      res,
      tibble(isolate_key = missing_q, mean_lms_nt_id = 100.0, mean_lms_snps = 0.0)
    )
  }
  res
}

save_png_eps <- function(plot_obj, stem, width, height) {
  png_path <- file.path(fig_dir, paste0(stem, ".png"))
  eps_path <- file.path(fig_dir, paste0(stem, ".eps"))
  ggsave(png_path, plot_obj, width = width, height = height, units = "in", dpi = 300, bg = "white", limitsize = FALSE)
  tryCatch(
    ggsave(eps_path, plot_obj, width = width, height = height, units = "in", device = cairo_ps, bg = "white", limitsize = FALSE),
    error = function(e) {
      ggsave(eps_path, plot_obj, width = width, height = height, units = "in", device = "eps", bg = "white", limitsize = FALSE)
    }
  )
  message("Saved ", stem, " (.png, .eps)")
}

# =============================================================================
# FIGURE 1: Tier 1 Broad Simbu / ICTV Species Placement (L, M, S AA ML trees)
# =============================================================================
build_tier1_panel <- function(seg, title_txt, show_legend = FALSE) {
  tr <- safe_root(
    read.tree(file.path(phylo_dir, paste0("tier1_", seg), "ml_tree.aa.newick")),
    TIER1_OUTGROUP
  )
  id_df <- mean_id_to_ireland(seg)

  meta <- iso_meta %>%
    filter(isolate_key %in% tr$tip.label) %>%
    left_join(id_df, by = "isolate_key") %>%
    mutate(
      taxon_id   = isolate_key,
      virus_abbr = ifelse(virus == "Shamonda virus", "SHAV", gsub(" virus", "", virus)),
      iso_clean  = gsub(" \\(RefSeq\\)| \\(Mapping Ref\\)", "", isolate),
      short_tip  = case_when(
        status_group == "Query" ~ sprintf("%s (%s, %s)", isolate, country, year),
        status_group == "Mapping_Ref" ~ sprintf("%s | %s (%s)*", virus_abbr, iso_clean, year),
        TRUE ~ sprintf("%s | %s (%s)", virus_abbr, iso_clean, year)
      )
    ) %>%
    select(taxon_id, everything())

  p <- ggtree(tr, linewidth = 0.50, color = "#253858") %<+% meta
  p$data <- parse_support_df(p$data)
  mx <- max(p$data$x, na.rm = TRUE)

  x_country <- mx * 1.98
  x_host    <- mx * 2.12
  x_id      <- mx * 2.27
  tile_w    <- mx * 0.12

  tip_df <- subset(p$data, isTip)
  id_label_df <- subset(tip_df, !is.na(mean_aa_id))

  clade_guide <- if (show_legend) {
    guide_legend(order = 1, ncol = 2, title.position = "top", override.aes = list(shape = 21, size = 3.0))
  } else {
    "none"
  }
  country_guide <- if (show_legend) guide_legend(order = 2, ncol = 3, title.position = "top") else "none"
  host_guide    <- if (show_legend) guide_legend(order = 3, ncol = 2, title.position = "top") else "none"
  id_guide      <- if (show_legend) {
    guide_colorbar(
      order = 4, title.position = "top", direction = "horizontal",
      barwidth = unit(1.7, "in"), barheight = unit(0.16, "in")
    )
  } else {
    "none"
  }

  p <- p +
    geom_point(
      data = subset(p$data, support_tier == "Strong (SH-aLRT>=90 & UFB>=70)"),
      aes(x = x, y = y), shape = 21, size = 1.95, fill = "#172B4D", color = "white", stroke = 0.25
    ) +
    geom_point(
      data = subset(p$data, support_tier == "Moderate (UFB>=70 or SH-aLRT>=80)"),
      aes(x = x, y = y), shape = 21, size = 1.65, fill = "white", color = "#5E6C84", stroke = 0.45
    ) +
    geom_tippoint(
      aes(fill = clade_group, shape = status_group == "Query"),
      size = 2.4, color = "#172B4D", stroke = 0.32
    ) +
    scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 23), guide = "none") +
    scale_fill_manual(values = CLADE_COLOURS, name = "Lineage / Clade", guide = clade_guide) +
    geom_tiplab(
      aes(
        label = short_tip,
        fontface = ifelse(status_group == "Query", "bold", "plain"),
        color = ifelse(status_group == "Query", "query", "ref")
      ),
      size = 2.55, offset = mx * 0.03, align = TRUE, linesize = 0.22, linetype = "dotted"
    ) +
    scale_color_manual(values = c("query" = "#BF2600", "ref" = "#172B4D"), guide = "none") +
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_country, y = y, fill = country),
      width = tile_w, height = 0.80, color = "white", linewidth = 0.25
    ) +
    scale_fill_manual(values = COUNTRY_COLOURS, name = "Country", guide = country_guide) +
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_host, y = y, fill = host_group),
      width = tile_w, height = 0.80, color = "white", linewidth = 0.25
    ) +
    scale_fill_manual(values = HOST_COLOURS, name = "Host", guide = host_guide) +
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_id, y = y, fill = mean_aa_id),
      width = tile_w * 1.15, height = 0.80, color = "white", linewidth = 0.25
    ) +
    geom_text(
      data = id_label_df,
      aes(x = x_id, y = y, label = sprintf("%.0f", mean_aa_id)),
      size = 2.05,
      fontface = ifelse(id_label_df$status_group == "Query", "bold", "plain"),
      color = ifelse(id_label_df$mean_aa_id >= 82, "white", "#172B4D")
    ) +
    scale_fill_gradientn(
      colours = ID_GRADIENT,
      limits = c(40, 100),
      oob = scales::squish,
      name = "Mean AA % ID to Ireland",
      guide = id_guide
    ) +
    annotate("text", x = x_country, y = Ntip(tr) + 0.95, label = "Country",  size = 2.45, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    annotate("text", x = x_host,    y = Ntip(tr) + 0.95, label = "Host",     size = 2.45, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    annotate("text", x = x_id,      y = Ntip(tr) + 0.95, label = "%ID (AA)", size = 2.45, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    geom_treescale(x = mx * 0.03, y = 1.2, width = 0.2, fontsize = 2.45, linesize = 0.50, color = "#172B4D") +
    coord_cartesian(xlim = c(0, x_id + tile_w * 0.95), ylim = c(0.4, Ntip(tr) + 2.0), clip = "off") +
    labs(title = title_txt) +
    theme_tree() +
    SHARED_LEGEND_THEME +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0, color = "#172B4D"),
      plot.margin = margin(6, 12, 6, 6)
    )
  p
}

p1_L <- build_tier1_panel("L", "A", show_legend = FALSE)
p1_M <- build_tier1_panel("M", "B", show_legend = TRUE)
p1_S <- build_tier1_panel("S", "C", show_legend = FALSE)

fig1 <- (p1_L | p1_M | p1_S) +
  plot_layout(guides = "collect") &
  SHARED_LEGEND_THEME

save_png_eps(fig1, "fig1_simbu_species_and_segments", width = 22.0, height = 9.4)

# =============================================================================
# FIGURE 2: Tier 2 High-Resolution 2026 European Outbreak Phylogeny
# =============================================================================
tr_lms <- safe_root(
  read.tree(file.path(phylo_dir, "tier2_LMS", "ml_tree.nt.newick")),
  TIER2_OUTGROUP
)
hist_tips <- iso_meta %>% filter(clade_group == "Shamonda (Historical)") %>% pull(isolate_key)
tr_eu <- ladderize(drop.tip(tr_lms, intersect(hist_tips, tr_lms$tip.label)), right = FALSE)

lms_id_df <- mean_lms_id_to_ireland()

meta_eu <- iso_meta %>%
  filter(isolate_key %in% tr_eu$tip.label) %>%
  left_join(lms_id_df, by = "isolate_key") %>%
  mutate(
    taxon_id  = isolate_key,
    iso_clean = gsub(" \\(Mapping Ref\\)| \\[UNVERIFIED\\]", "", isolate),
    short_tip = ifelse(
      status_group == "Query",
      sprintf("%s — %s (%s)", isolate, country, region),
      sprintf("%s (%s, %s)", iso_clean, country, year)
    )
  ) %>%
  select(taxon_id, everything())

build_tier2_panel <- function(
  tr_obj,
  meta_df,
  title_txt,
  id_limits,
  id_fmt,
  id_title = "Mean NT % ID to Ireland",
  show_node_txt = FALSE,
  show_cat_legends = FALSE,
  colorbar_order = 4
) {
  p <- ggtree(tr_obj, linewidth = 0.58, color = "#253858") %<+% meta_df
  p$data <- parse_support_df(p$data)
  mx <- max(p$data$x, na.rm = TRUE)
  if (!is.finite(mx) || mx <= 0) mx <- 0.005

  x_country <- mx * 1.92
  x_host    <- mx * 2.06
  x_id      <- mx * 2.22
  tile_w    <- mx * 0.12

  tip_df <- subset(p$data, isTip)
  id_label_df <- subset(tip_df, !is.na(mean_lms_nt_id))
  mid_id <- mean(id_limits)

  clade_guide <- if (show_cat_legends) {
    guide_legend(order = 1, ncol = 1, title.position = "top", override.aes = list(shape = 21, size = 3.0))
  } else {
    "none"
  }
  country_guide <- if (show_cat_legends) guide_legend(order = 2, ncol = 2, title.position = "top") else "none"
  host_guide    <- if (show_cat_legends) guide_legend(order = 3, ncol = 1, title.position = "top") else "none"

  p <- p +
    geom_point(
      data = subset(p$data, support_tier == "Strong (SH-aLRT>=90 & UFB>=70)"),
      aes(x = x, y = y), shape = 21, size = 2.05, fill = "#172B4D", color = "white", stroke = 0.25
    ) +
    geom_point(
      data = subset(p$data, support_tier == "Moderate (UFB>=70 or SH-aLRT>=80)"),
      aes(x = x, y = y), shape = 21, size = 1.70, fill = "white", color = "#5E6C84", stroke = 0.45
    )

  if (show_node_txt) {
    p <- p + geom_nodelab(
      data = subset(p$data, !isTip & (!is.na(ufb) & ufb >= 70)),
      aes(label = label),
      size = 2.25, hjust = 1.15, vjust = -0.45, color = "#42526E"
    )
  }

  p <- p +
    geom_tippoint(
      aes(fill = clade_group, shape = status_group == "Query"),
      size = 2.6, color = "#172B4D", stroke = 0.35
    ) +
    scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 23), guide = "none") +
    scale_fill_manual(values = CLADE_COLOURS, name = "2026 European Clade", guide = clade_guide) +
    geom_tiplab(
      aes(
        label = short_tip,
        fontface = ifelse(status_group == "Query", "bold", "plain"),
        color = ifelse(status_group == "Query", "query", "ref")
      ),
      size = 2.75, offset = mx * 0.028, align = TRUE, linesize = 0.22, linetype = "dotted"
    ) +
    scale_color_manual(values = c("query" = "#BF2600", "ref" = "#172B4D"), guide = "none") +
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_country, y = y, fill = country),
      width = tile_w, height = 0.80, color = "white", linewidth = 0.25
    ) +
    scale_fill_manual(values = COUNTRY_COLOURS, name = "Country", guide = country_guide) +
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_host, y = y, fill = host_group),
      width = tile_w, height = 0.80, color = "white", linewidth = 0.25
    ) +
    scale_fill_manual(values = HOST_COLOURS, name = "Host", guide = host_guide) +
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_id, y = y, fill = mean_lms_nt_id),
      width = tile_w * 1.45, height = 0.80, color = "white", linewidth = 0.25
    ) +
    geom_text(
      data = id_label_df,
      aes(x = x_id, y = y, label = sprintf(id_fmt, mean_lms_nt_id)),
      size = 2.15,
      fontface = ifelse(id_label_df$status_group == "Query", "bold", "plain"),
      color = ifelse(id_label_df$mean_lms_nt_id >= mid_id, "white", "#172B4D")
    ) +
    scale_fill_gradientn(
      colours = ID_GRADIENT,
      limits = id_limits,
      oob = scales::squish,
      name = id_title,
      guide = guide_colorbar(
        order = colorbar_order, title.position = "top", direction = "horizontal",
        barwidth = unit(1.5, "in"), barheight = unit(0.16, "in")
      )
    ) +
    annotate("text", x = x_country, y = Ntip(tr_obj) + 0.95, label = "Country",  size = 2.55, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    annotate("text", x = x_host,    y = Ntip(tr_obj) + 0.95, label = "Host",     size = 2.55, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    annotate("text", x = x_id,      y = Ntip(tr_obj) + 0.95, label = "%ID (NT)", size = 2.55, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    geom_treescale(x = mx * 0.03, y = 1.2, fontsize = 2.55, linesize = 0.50, color = "#172B4D") +
    coord_cartesian(xlim = c(0, x_id + tile_w * 1.15), ylim = c(0.4, Ntip(tr_obj) + 2.2), clip = "off") +
    labs(title = title_txt) +
    theme_tree() +
    SHARED_LEGEND_THEME +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0, color = "#172B4D"),
      plot.margin = margin(6, 14, 6, 6)
    )
  p
}

p2_A <- build_tier2_panel(
  tr_eu, meta_eu,
  "A",
  id_limits = c(86, 100), id_fmt = "%.1f",
  id_title = "Mean NT % ID (Panel A: All EU-2026)",
  show_node_txt = FALSE, show_cat_legends = TRUE, colorbar_order = 4
)

eu1_tips <- iso_meta %>% filter(clade_group == "SHAV-EU1 (Europe 2026)") %>% pull(isolate_key)
tr_eu2 <- ladderize(drop.tip(tr_eu, intersect(eu1_tips, tr_eu$tip.label)), right = FALSE)
meta_eu2 <- meta_eu %>% filter(isolate_key %in% tr_eu2$tip.label)

p2_B <- build_tier2_panel(
  tr_eu2, meta_eu2,
  "B",
  id_limits = c(99.0, 100.0), id_fmt = "%.2f",
  id_title = "Mean NT % ID (Panel B: SHAV-EU2)",
  show_node_txt = TRUE, show_cat_legends = FALSE, colorbar_order = 5
)

fig2 <- (p2_A | p2_B) +
  plot_layout(widths = c(1.08, 1.0), guides = "collect") &
  SHARED_LEGEND_THEME

save_png_eps(fig2, "fig2_eu2026_highres_phylogeny", width = 20.5, height = 10.6)
