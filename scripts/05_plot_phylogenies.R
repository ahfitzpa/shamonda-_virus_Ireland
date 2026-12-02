#!/usr/bin/env Rscript
# =============================================================================
# Step 5: Publication-Ready ggtree Phylogenies (PNG 300 dpi + vector EPS)
#         with Country, Host, and Mean % Identity to Irish Isolates side heatmaps
#         styled with the ggsci Atlassian Design System colour palette.
#
#   Figure 1: Tier 1 Broad Simbu / ICTV Species Placement (L, M, S AA ML trees)
#   Figure 2: Tier 2 High-Resolution 2026 European Outbreak Phylogeny
#             (Panel A: Concatenated L+M+S NT ML tree, all 31 EU-2026 + Ireland;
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

QUERY_IDS <- c("NF1180", "SB2", "SB3")

# =============================================================================
# Three Distinct Colour Schemes (ggsci Atlassian / iTerm / NPG + Botanical Green)
#   - Clade (tree tips):  ggsci Atlassian Design System
#   - Country (Strip 1):  ggsci iTerm vibrant categorical
#   - Host    (Strip 2):  ggsci NPG earthy/muted categorical
#   - % ID    (Strip 3):  Sequential Forest Green ramp (zero overlap w/ blue/red)
# =============================================================================
CLADE_COLOURS <- c(
  "Ireland 2026 (Waterford / Kildare)" = "#DE350B",  # Atlassian Red
  "SHAV-EU2 (Europe 2026)"             = "#0052CC",  # Atlassian Blue
  "SHAV-EU1 (Europe 2026)"             = "#5243AA",  # Atlassian Purple
  "Shamonda (Historical)"              = "#00A3BF",  # Atlassian Teal
  "Schmallenberg virus"                = "#FF991F",  # Atlassian Amber
  "Sathuperi / Douglas"                = "#00875A",  # Atlassian Green
  "Other Simbu serogroup"              = "#CD519D",  # Atlassian Magenta
  "Simbu basal / Outgroup"             = "#42526E"   # Atlassian Slate
)

# Strip 1: Country — ggsci iTerm vibrant palette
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

# Strip 2: Host — ggsci NPG distinct muted/earthy palette
HOST_COLOURS <- c(
  "Bovine / Buffalo" = "#3C5488",  # NPG Dark Slate Blue
  "Small ruminant"   = "#91D1C2",  # NPG Mint
  "Culicoides midge" = "#F39B7F",  # NPG Peach Coral
  "Mosquito"         = "#8491B4",  # NPG Dusty Lavender
  "Equine"           = "#7E6148",  # NPG Chestnut Brown
  "Human"            = "#DC0000",  # NPG Crimson
  "Other / Unknown"  = "#D5D8DC"   # Neutral Light Grey
)

# Strip 3: Mean % Identity — Sequential Forest Green gradient
ID_GRADIENT <- c("#F7FCF5", "#C7E9C0", "#74C476", "#238B45", "#00441B")

# =============================================================================
# Helpers
# =============================================================================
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
  # Mean NT and AA % identity of each taxon to the 3 Irish isolates (NF1180, SB2, SB3)
  ref_means <- pw_all %>%
    filter(segment == seg_name, query %in% QUERY_IDS) %>%
    group_by(isolate_key = reference_id) %>%
    summarise(
      mean_nt_id = mean(nt_identity_pct, na.rm = TRUE),
      mean_aa_id = mean(aa_identity_pct, na.rm = TRUE),
      .groups = "drop"
    )
  # For Irish isolates themselves, compute mean identity to the other two Irish isolates (or 100.0)
  ie_means <- pw_all %>%
    filter(segment == seg_name, query %in% QUERY_IDS, reference_id %in% QUERY_IDS) %>%
    group_by(isolate_key = query) %>%
    summarise(
      mean_nt_id = mean(nt_identity_pct, na.rm = TRUE),
      mean_aa_id = mean(aa_identity_pct, na.rm = TRUE),
      .groups = "drop"
    )
  bind_rows(
    ref_means %>% filter(!(isolate_key %in% QUERY_IDS)),
    ie_means
  )
}

mean_lms_id_to_ireland <- function() {
  eu2_snps %>%
    filter(taxon_a %in% QUERY_IDS, taxon_a != taxon_b) %>%
    group_by(isolate_key = taxon_b) %>%
    summarise(
      mean_lms_nt_id = mean(nt_identity_LMS_pct, na.rm = TRUE),
      mean_lms_snps  = mean(snps_LMS, na.rm = TRUE),
      .groups = "drop"
    )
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
#           with Country, Host, and Mean AA % ID to Irish isolates side heatmap
# =============================================================================
build_tier1_panel <- function(seg, title_txt, subtitle_txt, show_legend = FALSE) {
  tr <- safe_root(read.tree(file.path(phylo_dir, paste0("tier1_", seg), "ml_tree.aa.newick")), "BUNV_UG_RefSeq")
  id_df <- mean_id_to_ireland(seg)

  meta <- iso_meta %>%
    filter(isolate_key %in% tr$tip.label) %>%
    left_join(id_df, by = "isolate_key") %>%
    mutate(
      taxon_id   = isolate_key,
      virus_abbr = ifelse(virus == "Shamonda virus", "SHAV", gsub(" virus", "", virus)),
      iso_clean  = gsub(" \\(RefSeq\\)| \\(Mapping Ref\\)", "", isolate),
      short_tip  = case_when(
        status_group == "Query" ~ sprintf("%s (Ireland, 2026)", isolate),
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
    scale_fill_manual(
      values = CLADE_COLOURS,
      name = "Lineage / Clade",
      guide = guide_legend(order = 1, ncol = 2, title.position = "top", override.aes = list(shape = 21, size = 3.0))
    ) +
    geom_tiplab(
      aes(
        label = short_tip,
        fontface = ifelse(status_group == "Query", "bold", "plain"),
        color = ifelse(status_group == "Query", "query", "ref")
      ),
      size = 2.55, offset = mx * 0.03, align = TRUE, linesize = 0.22, linetype = "dotted"
    ) +
    scale_color_manual(values = c("query" = "#BF2600", "ref" = "#172B4D"), guide = "none") +
    # Heatmap Strip 1: Country
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_country, y = y, fill = country),
      width = tile_w, height = 0.80, color = "white", linewidth = 0.25
    ) +
    scale_fill_manual(
      values = COUNTRY_COLOURS,
      name = "Country",
      guide = guide_legend(order = 2, ncol = 3, title.position = "top")
    ) +
    # Heatmap Strip 2: Host
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_host, y = y, fill = host_group),
      width = tile_w, height = 0.80, color = "white", linewidth = 0.25
    ) +
    scale_fill_manual(
      values = HOST_COLOURS,
      name = "Host",
      guide = guide_legend(order = 3, ncol = 2, title.position = "top")
    ) +
    # Heatmap Strip 3: Mean AA % Identity to Irish Isolates
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_id, y = y, fill = mean_aa_id),
      width = tile_w * 1.15, height = 0.80, color = "white", linewidth = 0.25
    ) +
    geom_text(
      data = subset(tip_df, !is.na(mean_aa_id)),
      aes(x = x_id, y = y, label = sprintf("%.0f", mean_aa_id)),
      size = 2.05,
      fontface = ifelse(subset(tip_df, !is.na(mean_aa_id))$status_group == "Query", "bold", "plain"),
      color = ifelse(subset(tip_df, !is.na(mean_aa_id))$mean_aa_id >= 82, "white", "#172B4D")
    ) +
    scale_fill_gradientn(
      colours = ID_GRADIENT,
      limits = c(40, 100),
      oob = scales::squish,
      name = "Mean AA % ID to Ireland",
      guide = guide_colorbar(order = 4, title.position = "top", direction = "horizontal",
                             barwidth = unit(1.7, "in"), barheight = unit(0.16, "in"))
    ) +
    annotate("text", x = x_country, y = Ntip(tr) + 0.95, label = "Country", size = 2.45, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    annotate("text", x = x_host,    y = Ntip(tr) + 0.95, label = "Host",    size = 2.45, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    annotate("text", x = x_id,      y = Ntip(tr) + 0.95, label = "%ID (AA)",size = 2.45, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    geom_treescale(x = mx * 0.03, y = 1.2, width = 0.2, fontsize = 2.45, linesize = 0.50, color = "#172B4D") +
    coord_cartesian(xlim = c(0, x_id + tile_w * 0.95), ylim = c(0.4, Ntip(tr) + 2.0), clip = "off") +
    labs(title = title_txt) +
    theme_tree() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0, color = "#172B4D"),
      legend.position = if (show_legend) "bottom" else "none",
      legend.box = "horizontal",
      legend.box.just = "top",
      legend.box.background = element_rect(color = "#CBD5E1", fill = "#F8FAFC", linewidth = 0.6),
      legend.box.margin = margin(8, 10, 8, 10),
      legend.background = element_rect(color = "#DCE3EA", fill = "white", linewidth = 0.45),
      legend.margin = margin(6, 10, 6, 10),
      legend.spacing.x = unit(0.28, "in"),
      legend.title = element_text(size = 8.8, face = "bold", color = "#172B4D"),
      legend.text = element_text(size = 8.0, color = "#253858"),
      legend.key.size = unit(0.16, "in"),
      plot.margin = margin(6, 12, 6, 6)
    )
  p
}

p1_L <- build_tier1_panel("L", "A", NULL, show_legend = FALSE)
p1_M <- build_tier1_panel("M", "B", NULL, show_legend = TRUE)
p1_S <- build_tier1_panel("S", "C", NULL, show_legend = FALSE)

fig1 <- (p1_L | p1_M | p1_S) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.box.just = "top",
    legend.box.background = element_rect(color = "#CBD5E1", fill = "#F8FAFC", linewidth = 0.6),
    legend.box.margin = margin(8, 10, 8, 10),
    legend.background = element_rect(color = "#DCE3EA", fill = "white", linewidth = 0.45),
    legend.margin = margin(6, 10, 6, 10),
    legend.spacing.x = unit(0.28, "in")
  )

save_png_eps(fig1, "fig1_simbu_species_and_segments", width = 22.0, height = 9.4)

# =============================================================================
# FIGURE 2: Tier 2 High-Resolution 2026 European Outbreak Phylogeny
#   Panel A: Concatenated L+M+S NT ML tree (all 31 EU-2026 + Ireland isolates)
#   Panel B: SHAV-EU2 Fine-Scale Subtree (Ireland + DE / NL / BE)
#   Both accompanied by Country, Host, and Mean Whole-Genome NT % ID to Ireland
# =============================================================================
tr_lms <- safe_root(read.tree(file.path(phylo_dir, "tier2_LMS", "ml_tree.nt.newick")), "SHAV_NG_IbAn5550")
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
      sprintf("%s — Ireland (Waterford/Kildare)", isolate),
      sprintf("%s (%s, %s)", iso_clean, country, year)
    )
  ) %>%
  select(taxon_id, everything())

build_tier2_panel <- function(tr_obj, meta_df, title_txt, subtitle_txt, id_limits, id_fmt, show_node_txt = FALSE, show_legend = FALSE) {
  p <- ggtree(tr_obj, linewidth = 0.58, color = "#253858") %<+% meta_df
  p$data <- parse_support_df(p$data)
  mx <- max(p$data$x, na.rm = TRUE)
  if (!is.finite(mx) || mx <= 0) mx <- 0.005

  x_country <- mx * 1.92
  x_host    <- mx * 2.06
  x_id      <- mx * 2.22
  tile_w    <- mx * 0.12

  tip_df <- subset(p$data, isTip)
  mid_id <- mean(id_limits)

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
    scale_fill_manual(
      values = CLADE_COLOURS,
      name = "2026 European Clade",
      guide = guide_legend(order = 1, ncol = 1, title.position = "top", override.aes = list(shape = 21, size = 3.0))
    ) +
    geom_tiplab(
      aes(
        label = short_tip,
        fontface = ifelse(status_group == "Query", "bold", "plain"),
        color = ifelse(status_group == "Query", "query", "ref")
      ),
      size = 2.75, offset = mx * 0.028, align = TRUE, linesize = 0.22, linetype = "dotted"
    ) +
    scale_color_manual(values = c("query" = "#BF2600", "ref" = "#172B4D"), guide = "none") +
    # Heatmap Strip 1: Country
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_country, y = y, fill = country),
      width = tile_w, height = 0.80, color = "white", linewidth = 0.25
    ) +
    scale_fill_manual(
      values = COUNTRY_COLOURS,
      name = "Country",
      guide = guide_legend(order = 2, ncol = 2, title.position = "top")
    ) +
    # Heatmap Strip 2: Host
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_host, y = y, fill = host_group),
      width = tile_w, height = 0.80, color = "white", linewidth = 0.25
    ) +
    scale_fill_manual(
      values = HOST_COLOURS,
      name = "Host",
      guide = guide_legend(order = 3, ncol = 1, title.position = "top")
    ) +
    # Heatmap Strip 3: Mean Whole-Genome NT % ID to Irish Isolates
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = tip_df,
      aes(x = x_id, y = y, fill = mean_lms_nt_id),
      width = tile_w * 1.45, height = 0.80, color = "white", linewidth = 0.25
    ) +
    geom_text(
      data = subset(tip_df, !is.na(mean_lms_nt_id)),
      aes(x = x_id, y = y, label = sprintf(id_fmt, mean_lms_nt_id)),
      size = 2.15,
      fontface = ifelse(subset(tip_df, !is.na(mean_lms_nt_id))$status_group == "Query", "bold", "plain"),
      color = ifelse(subset(tip_df, !is.na(mean_lms_nt_id))$mean_lms_nt_id >= mid_id, "white", "#172B4D")
    ) +
    scale_fill_gradientn(
      colours = ID_GRADIENT,
      limits = id_limits,
      oob = scales::squish,
      name = "Mean NT % ID to Ireland",
      guide = guide_colorbar(order = 4, title.position = "top", direction = "horizontal",
                             barwidth = unit(1.7, "in"), barheight = unit(0.16, "in"))
    ) +
    annotate("text", x = x_country, y = Ntip(tr_obj) + 0.95, label = "Country",  size = 2.55, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    annotate("text", x = x_host,    y = Ntip(tr_obj) + 0.95, label = "Host",     size = 2.55, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    annotate("text", x = x_id,      y = Ntip(tr_obj) + 0.95, label = "%ID (NT)", size = 2.55, fontface = "bold", color = "#172B4D", angle = 35, hjust = 0) +
    geom_treescale(x = mx * 0.03, y = 1.2, fontsize = 2.55, linesize = 0.50, color = "#172B4D") +
    coord_cartesian(xlim = c(0, x_id + tile_w * 1.15), ylim = c(0.4, Ntip(tr_obj) + 2.2), clip = "off") +
    labs(title = title_txt) +
    theme_tree() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0, color = "#172B4D"),
      legend.position = if (show_legend) "bottom" else "none",
      legend.box = "horizontal",
      legend.box.just = "top",
      legend.box.background = element_rect(color = "#CBD5E1", fill = "#F8FAFC", linewidth = 0.6),
      legend.box.margin = margin(8, 10, 8, 10),
      legend.background = element_rect(color = "#DCE3EA", fill = "white", linewidth = 0.45),
      legend.margin = margin(6, 10, 6, 10),
      legend.spacing.x = unit(0.28, "in"),
      legend.title = element_text(size = 8.8, face = "bold", color = "#172B4D"),
      legend.text = element_text(size = 8.0, color = "#253858"),
      legend.key.size = unit(0.16, "in"),
      plot.margin = margin(6, 14, 6, 6)
    )
  p
}

p2_A <- build_tier2_panel(
  tr_eu, meta_eu,
  "A", NULL,
  id_limits = c(86, 100), id_fmt = "%.1f", show_node_txt = FALSE, show_legend = TRUE
)

eu1_tips <- iso_meta %>% filter(clade_group == "SHAV-EU1 (Europe 2026)") %>% pull(isolate_key)
tr_eu2 <- ladderize(drop.tip(tr_eu, intersect(eu1_tips, tr_eu$tip.label)), right = FALSE)
meta_eu2 <- meta_eu %>% filter(isolate_key %in% tr_eu2$tip.label)

p2_B <- build_tier2_panel(
  tr_eu2, meta_eu2,
  "B", NULL,
  id_limits = c(99.0, 100.0), id_fmt = "%.2f", show_node_txt = TRUE, show_legend = FALSE
)

fig2 <- (p2_A | p2_B) +
  plot_layout(widths = c(1.08, 1.0), guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.box.just = "top",
    legend.box.background = element_rect(color = "#CBD5E1", fill = "#F8FAFC", linewidth = 0.6),
    legend.box.margin = margin(8, 10, 8, 10),
    legend.background = element_rect(color = "#DCE3EA", fill = "white", linewidth = 0.45),
    legend.margin = margin(6, 10, 6, 10),
    legend.spacing.x = unit(0.28, "in")
  )

save_png_eps(fig2, "fig2_eu2026_highres_phylogeny", width = 20.5, height = 10.6)
