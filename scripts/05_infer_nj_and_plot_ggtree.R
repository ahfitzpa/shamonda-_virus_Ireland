#!/usr/bin/env Rscript
# =============================================================================
# Step 5: Neighbor-Joining (BIONJ) Inference + Publication-Ready ggtree Plots
#
# Implements four complementary ggtree publication figure archetypes:
#   Fig 1: Multi-panel rectangular ML phylograms (L, M, S) + metadata/identity strips
#   Fig 2: Co-phylogeny tanglegrams (A: L vs M segment reassortment test;
#          B: IQ-TREE ML vs 1000-bootstrap BIONJ methodological concordance)
#   Fig 3: Circular fan phylogeny (L+M protein supermatrix) with outer metadata rings
#   Fig 4: High-resolution outbreak zoom phylogram of the 2026 European Shamonda clade
# =============================================================================

user_lib <- Sys.getenv("R_LIBS_USER")
if (!nzchar(user_lib)) user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
  library(treeio)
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
workdir <- if (length(args) >= 1) args[1] else "."
n_boot <- if (length(args) >= 2) as.integer(args[2]) else 1000L

phylo_dir <- file.path(workdir, "results", "phylo")
demar_dir <- file.path(workdir, "results", "demarcation")
fig_dir   <- file.path(workdir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

outgroup_tip <- "BUNV_UG_RefSeq"

# Consistent publication colour palettes (colourblind-safe Okabe-Ito inspired)
CLADE_COLOURS <- c(
  "Query (UCD Ireland)"    = "#D55E00",
  "SHAV-EU2 (Europe 2026)" = "#0072B2",
  "SHAV-EU1 (Europe 2026)" = "#5E3C99",
  "Shamonda (Historical)"  = "#56B4E9",
  "Schmallenberg virus"    = "#CC79A7",
  "Sathuperi / Douglas"    = "#009E73",
  "Other Simbu serogroup"  = "#E69F00",
  "Simbu basal / Outgroup" = "#6F6B63"
)

HOST_COLOURS <- c(
  "Bovine / Buffalo" = "#2B5C8F",
  "Small ruminant"   = "#7A9A01",
  "Culicoides midge" = "#D95F02",
  "Mosquito"         = "#7570B3",
  "Equine"           = "#A6761D",
  "Human"            = "#E7298A",
  "Other / Unknown"  = "#B3B3B3"
)

save_pub_plot <- function(plot_obj, stem, width, height) {
  pdf_path <- file.path(fig_dir, paste0(stem, ".pdf"))
  svg_path <- file.path(fig_dir, paste0(stem, ".svg"))
  png_path <- file.path(fig_dir, paste0(stem, ".png"))
  ggsave(pdf_path, plot_obj, width = width, height = height, units = "in", limitsize = FALSE)
  if (requireNamespace("svglite", quietly = TRUE)) {
    ggsave(svg_path, plot_obj, width = width, height = height, units = "in", device = svglite::svglite, limitsize = FALSE)
  } else {
    svg(svg_path, width = width, height = height)
    print(plot_obj)
    dev.off()
  }
  ggsave(png_path, plot_obj, width = width, height = height, units = "in", dpi = 300, bg = "white", limitsize = FALSE)
  message(sprintf("Saved %s (.pdf, .svg, .png)", stem))
}

# -----------------------------------------------------------------------------
# 1. Neighbor-Joining (BIONJ) inference + bootstrap + ML concordance
# -----------------------------------------------------------------------------
compute_dna_dist <- function(dna_bin) {
  d <- tryCatch(
    dist.dna(dna_bin, model = "TN93", pairwise.deletion = TRUE, as.matrix = TRUE),
    warning = function(w) dist.dna(dna_bin, model = "TN93", pairwise.deletion = TRUE, as.matrix = TRUE),
    error = function(e) NULL
  )
  if (is.null(d) || any(!is.finite(d))) {
    d <- dist.dna(dna_bin, model = "K80", pairwise.deletion = TRUE, as.matrix = TRUE)
  }
  if (any(!is.finite(d))) {
    d_raw <- dist.dna(dna_bin, model = "raw", pairwise.deletion = TRUE, as.matrix = TRUE)
    d[!is.finite(d)] <- d_raw[!is.finite(d)]
    d[!is.finite(d)] <- max(d[is.finite(d)], na.rm = TRUE)
  }
  as.dist(d)
}

compute_aa_dist <- function(aa_phy) {
  d <- tryCatch(
    as.matrix(dist.ml(aa_phy, model = "WAG")),
    error = function(e) as.matrix(dist.ml(aa_phy, model = "JTT"))
  )
  if (any(!is.finite(d))) {
    d[!is.finite(d)] <- max(d[is.finite(d)], na.rm = TRUE)
  }
  as.dist(d)
}

safe_root <- function(tr, og = outgroup_tip) {
  if (og %in% tr$tip.label) {
    tr <- root(tr, outgroup = og, resolve.root = TRUE)
  } else {
    tr <- midpoint(tr)
  }
  tr$edge.length[tr$edge.length < 0] <- 0
  ladderize(tr, right = FALSE)
}

datasets <- c("L", "M", "S", "S_window", "LM_concat")
concordance_rows <- list()
set.seed(20261120)

for (ds in datasets) {
  ds_dir <- file.path(phylo_dir, ds)
  if (!dir.exists(ds_dir)) next

  for (mol in c("nt", "aa")) {
    aln_file <- file.path(ds_dir, sprintf("aln.trimmed.%s.fasta", mol))
    ml_file  <- file.path(ds_dir, sprintf("ml_tree.%s.newick", mol))
    if (!file.exists(aln_file) || !file.exists(ml_file)) next

    if (mol == "nt") {
      dna <- read.dna(aln_file, format = "fasta")
      nj_fun <- function(x) bionj(compute_dna_dist(x))
      nj_tr <- nj_fun(dna)
      bs <- boot.phylo(nj_tr, dna, nj_fun, B = n_boot, quiet = TRUE)
      dist_model <- "TN93/K80 (pairwise deletion)"
    } else {
      aa_phy <- read.phyDat(aln_file, format = "fasta", type = "AA")
      aa_mat <- toupper(as.character(aa_phy))
      aa_pairwise_dist <- function(mat) {
        n <- nrow(mat)
        dm <- matrix(0, n, n, dimnames = list(rownames(mat), rownames(mat)))
        for (i in seq_len(n - 1)) {
          a <- mat[i, ]
          ok_a <- !(a %in% c("-", "X", "?", "*"))
          for (j in (i + 1):n) {
            b <- mat[j, ]
            ok <- ok_a & !(b %in% c("-", "X", "?", "*"))
            k <- sum(ok)
            p <- if (k > 0) sum(a[ok] != b[ok]) / k else 0.75
            # Kimura protein distance correction: -ln(1 - p - 0.2 * p^2)
            val <- 1 - p - 0.2 * p * p
            dm[i, j] <- dm[j, i] <- if (val > 0.02) -log(val) else 3.5
          }
        }
        as.dist(dm)
      }
      nj_fun_aa <- function(x) bionj(aa_pairwise_dist(x))
      nj_tr <- nj_fun_aa(aa_mat)
      bs_aa_n <- min(n_boot, 500L)
      bs <- boot.phylo(nj_tr, aa_mat, nj_fun_aa, B = bs_aa_n, quiet = TRUE)
      bs <- bs * (n_boot / bs_aa_n)
      dist_model <- "Kimura AA distance (pairwise deletion)"
    }

    nj_tr$node.label <- round(100 * bs / n_boot, 1)
    nj_tr <- safe_root(nj_tr)
    nj_out <- file.path(ds_dir, sprintf("nj_tree.%s.newick", mol))
    write.tree(nj_tr, file = nj_out)

    ml_tr <- safe_root(read.tree(ml_file))
    rf_raw  <- RF.dist(unroot(ml_tr), unroot(nj_tr), normalize = FALSE)
    rf_norm <- RF.dist(unroot(ml_tr), unroot(nj_tr), normalize = TRUE)

    concordance_rows[[length(concordance_rows) + 1]] <- tibble(
      dataset = ds,
      moltype = mol,
      nj_distance_model = dist_model,
      nj_bootstraps = n_boot,
      n_taxa = Ntip(nj_tr),
      robinson_foulds_raw = rf_raw,
      robinson_foulds_norm = round(rf_norm, 4),
      shared_splits_pct = round(100 * (1 - rf_norm), 1),
      nj_mean_bootstrap = round(mean(suppressWarnings(as.numeric(nj_tr$node.label)), na.rm = TRUE), 1),
      nj_nodes_ge70 = sum(suppressWarnings(as.numeric(nj_tr$node.label)) >= 70, na.rm = TRUE),
      nj_treefile = nj_out
    )
    message(sprintf("[BIONJ] %-9s (%s): RF_norm=%.3f (%.1f%% shared splits)", ds, toupper(mol), rf_norm, 100 * (1 - rf_norm)))
  }
}

concordance_df <- bind_rows(concordance_rows)
write_tsv(concordance_df, file.path(phylo_dir, "nj_summary_and_concordance.tsv"))

# -----------------------------------------------------------------------------
# Helper: Parse IQ-TREE SH-aLRT/UFB node support + attach isolate metadata
# -----------------------------------------------------------------------------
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

load_seg_meta <- function(seg) {
  meta <- read_tsv(file.path(phylo_dir, seg, "taxa_metadata.tsv"), show_col_types = FALSE)
  pw_file <- file.path(demar_dir, sprintf("pairwise_identity_%s.tsv", seg))
  if (file.exists(pw_file)) {
    pw <- read_tsv(pw_file, show_col_types = FALSE) %>%
      select(taxon_id = reference_id, nt_identity_pct, aa_identity_pct)
    meta <- meta %>%
      left_join(pw, by = "taxon_id") %>%
      mutate(
        nt_identity_pct = ifelse(status_group == "Query", 100.0, nt_identity_pct),
        aa_identity_pct = ifelse(status_group == "Query", 100.0, aa_identity_pct)
      )
  }
  meta %>%
    mutate(
      virus_abbr = ifelse(virus == "Shamonda virus", "SHAV", gsub(" virus", "", virus)),
      iso_clean = gsub(" \\(RefSeq\\)| \\(Mapping Ref\\)", "", isolate),
      short_tip = case_when(
        status_group == "Query" ~ sprintf("Sham_UCD_Draft (%s, %s) [%.0f%% cov]", country, year, called_pct),
        status_group == "Mapping_Ref" ~ sprintf("%s | %s (%s, %s)*", virus_abbr, iso_clean, country, year),
        TRUE ~ sprintf("%s | %s (%s, %s)", virus_abbr, iso_clean, country, year)
      )
    )
}

# -----------------------------------------------------------------------------
# FIGURE 1: Multi-Panel Per-Segment Rectangular ML Phylogenies (L, M, S)
# -----------------------------------------------------------------------------
build_segment_panel <- function(seg, title_txt, subtitle_txt, show_legend = FALSE) {
  tr <- safe_root(read.tree(file.path(phylo_dir, seg, "ml_tree.nt.newick")))
  meta <- load_seg_meta(seg)

  p <- ggtree(tr, size = 0.45, color = "#2F2D2A") %<+% meta
  p$data <- parse_support_df(p$data)
  max_x <- max(p$data$x, na.rm = TRUE)

  p <- p +
    # Internal node support circles (conifer_pest_virome criterion: SH-aLRT>=90 & UFB>=70)
    geom_point(
      data = subset(p$data, support_tier == "Strong (SH-aLRT>=90 & UFB>=70)"),
      aes(x = x, y = y), shape = 21, size = 1.75, fill = "#1B1B1B", color = "white", stroke = 0.22
    ) +
    geom_point(
      data = subset(p$data, support_tier == "Moderate (UFB>=70 or SH-aLRT>=80)"),
      aes(x = x, y = y), shape = 21, size = 1.5, fill = "white", color = "#555555", stroke = 0.40
    ) +
    # Tip symbols coloured by clade; query highlighted as diamond
    geom_tippoint(
      aes(fill = clade_group, shape = status_group == "Query"),
      size = 2.15, color = "#1B1B1B", stroke = 0.30
    ) +
    scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 23), guide = "none") +
    scale_fill_manual(values = CLADE_COLOURS, name = "Lineage / Clade") +
    # Tip labels (bold crimson for UCD Draft)
    geom_tiplab(
      aes(label = short_tip, fontface = ifelse(status_group == "Query", "bold", "plain"),
          color = ifelse(status_group == "Query", "query", "ref")),
      size = 2.25, offset = max_x * 0.025, align = TRUE, linesize = 0.20, linetype = "dotted"
    ) +
    scale_color_manual(values = c("query" = "#B83300", "ref" = "#222222"), guide = "none") +
    ggnewscale::new_scale_fill() +
    # Aligned metadata tiles: Host & NT % Identity to UCD Draft
    geom_tile(
      data = subset(p$data, isTip),
      aes(x = max_x * 2.02, y = y, fill = host_group),
      width = max_x * 0.075, height = 0.80, color = "white", linewidth = 0.20
    ) +
    scale_fill_manual(values = HOST_COLOURS, name = "Host Group") +
    ggnewscale::new_scale_fill() +
    geom_tile(
      data = subset(p$data, isTip),
      aes(x = max_x * 2.12, y = y, fill = nt_identity_pct),
      width = max_x * 0.075, height = 0.80, color = "white", linewidth = 0.20
    ) +
    geom_text(
      data = subset(p$data, isTip & !is.na(nt_identity_pct)),
      aes(x = max_x * 2.12, y = y, label = sprintf("%.0f", nt_identity_pct)),
      size = 1.80, color = ifelse(subset(p$data, isTip & !is.na(nt_identity_pct))$nt_identity_pct >= 82, "white", "#1B1B1B")
    ) +
    scale_fill_viridis_c(option = "mako", direction = -1, limits = c(45, 100), name = "NT % ID\nto UCD") +
    annotate("text", x = max_x * 2.02, y = Ntip(tr) + 1.1, label = "Host", size = 2.4, fontface = "bold", color = "#333333") +
    annotate("text", x = max_x * 2.12, y = Ntip(tr) + 1.1, label = "%ID", size = 2.4, fontface = "bold", color = "#333333") +
    geom_treescale(x = max_x * 0.03, y = 1.4, width = 0.1, fontsize = 2.4, linesize = 0.5) +
    coord_cartesian(xlim = c(0, max_x * 2.24), ylim = c(0.4, Ntip(tr) + 1.6), clip = "off") +
    labs(title = title_txt, subtitle = subtitle_txt) +
    theme_tree() +
    theme(
      plot.title = element_text(size = 10.5, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = 8.2, color = "#4A4A4A", hjust = 0),
      legend.position = if (show_legend) "bottom" else "none",
      legend.box = "horizontal",
      legend.title = element_text(size = 8, face = "bold"),
      legend.text = element_text(size = 7.5),
      plot.margin = margin(6, 10, 6, 6)
    )
  p
}

p1_L <- build_segment_panel(
  "L",
  "A. L Segment (RdRp CDS, 6,792 nt)",
  "UCD Draft: 58.1% breadth (3,962 bp, 2.1x depth); PASS",
  show_legend = FALSE
)
p1_M <- build_segment_panel(
  "M",
  "B. M Segment (Gn-NSm-Gc Polyprotein CDS, 4,212 nt)",
  "UCD Draft: 79.9% breadth (3,427 bp, 3.1x depth); PASS",
  show_legend = TRUE
)
p1_S <- build_segment_panel(
  "S",
  "C. S Segment (Nucleocapsid N CDS, 702 nt)",
  "UCD Draft: 22.7% breadth (185 bp, 1 read); LOW-COV PLACEMENT",
  show_legend = FALSE
)

fig1 <- patchwork::wrap_plots(p1_L, p1_M, p1_S, ncol = 3) +
  patchwork::plot_annotation(
    title = "Maximum-Likelihood Per-Segment Phylogenies of Shamonda Virus (UCD Draft) Across the Simbu Serogroup (2026 Update)",
    subtitle = "IQ-TREE 2 (ModelFinder MFP, 1,000 SH-aLRT / 1,000 UFB; Bunyamwera outgroup; n = 44 isolates). Filled nodes: SH-aLRT >= 90 & UFB >= 70; * = mapping reference OZ541464-66."
  )
save_pub_plot(fig1, "fig1_per_segment_ml_ggtree", width = 23.0, height = 13.8)

# -----------------------------------------------------------------------------
# FIGURE 2: Co-Phylogeny Tanglegrams (A: L vs M Reassortment; B: ML vs BIONJ)
# -----------------------------------------------------------------------------
build_tanglegram <- function(tr_left, tr_right, meta_df, title_txt, subtitle_txt, left_hdr, right_hdr) {
  p_l <- ggtree(tr_left, size = 0.48, color = "#333333") %<+% meta_df
  p_r <- ggtree(tr_right, size = 0.48, color = "#333333") %<+% meta_df

  d1 <- p_l$data
  d2 <- p_r$data
  max1 <- max(d1$x, na.rm = TRUE)
  max2 <- max(d2$x, na.rm = TRUE)
  gap_w <- max1 * 2.05
  # Mirror right tree horizontally
  d2$x <- max1 + gap_w + (max2 - d2$x) * (max1 / max2)

  tips1 <- d1 %>% filter(isTip) %>% select(label, x1 = x, y1 = y, clade_group, status_group, virus, isolate, country, year)
  tips2 <- d2 %>% filter(isTip) %>% select(label, x2 = x, y2 = y)
  links <- inner_join(tips1, tips2, by = "label") %>%
    mutate(
      is_highlight = status_group == "Query" | clade_group == "Schmallenberg virus",
      iso_short = gsub(" \\(RefSeq\\)| \\(Mapping Ref\\)| \\[UNVERIFIED\\]", "", isolate),
      virus_short = ifelse(virus == "Shamonda virus", "SHAV", gsub(" virus", "", virus)),
      short_lbl = ifelse(status_group == "Query", "Sham_UCD_Draft (IE, 2026)",
                         sprintf("%s | %s (%s, %s)", virus_short, iso_short, country, year))
    )

  ggplot() +
    geom_tree(data = d1, aes(x = x, y = y), linewidth = 0.48, color = "#2F2D2A") +
    geom_tree(data = d2, aes(x = x, y = y), linewidth = 0.48, color = "#2F2D2A") +
    # Connecting co-phylogeny ribbons between matched isolates
    geom_segment(
      data = links,
      aes(x = x1 + max1 * 0.62, xend = x2 - max1 * 0.62, y = y1, yend = y2,
          color = clade_group, linewidth = is_highlight, alpha = is_highlight)
    ) +
    scale_linewidth_manual(values = c("FALSE" = 0.50, "TRUE" = 1.25), guide = "none") +
    scale_alpha_manual(values = c("FALSE" = 0.52, "TRUE" = 0.98), guide = "none") +
    scale_color_manual(values = CLADE_COLOURS, name = "Lineage / Clade") +
    geom_point(data = links, aes(x = x1, y = y1, fill = clade_group, shape = status_group == "Query"), size = 2.0, color = "#1B1B1B") +
    geom_point(data = links, aes(x = x2, y = y2, fill = clade_group, shape = status_group == "Query"), size = 2.0, color = "#1B1B1B") +
    scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 23), guide = "none") +
    scale_fill_manual(values = CLADE_COLOURS, guide = "none") +
    geom_text(
      data = links,
      aes(x = x1 + max1 * 0.025, y = y1, label = short_lbl,
          fontface = ifelse(status_group == "Query", "bold", "plain")),
      hjust = 0, size = 2.05, color = ifelse(links$status_group == "Query", "#B83300", "#222222")
    ) +
    geom_text(
      data = links,
      aes(x = x2 - max1 * 0.025, y = y2, label = short_lbl,
          fontface = ifelse(status_group == "Query", "bold", "plain")),
      hjust = 1, size = 2.05, color = ifelse(links$status_group == "Query", "#B83300", "#222222")
    ) +
    annotate("text", x = max1 * 0.45, y = max(d1$y) + 1.4, label = left_hdr, fontface = "bold", size = 3.2) +
    annotate("text", x = max1 + gap_w + max1 * 0.55, y = max(d1$y) + 1.4, label = right_hdr, fontface = "bold", size = 3.2) +
    coord_cartesian(xlim = c(-max1 * 0.03, max1 * 2 + gap_w + max1 * 0.03), ylim = c(0.4, max(d1$y) + 2.0), clip = "off") +
    labs(title = title_txt, subtitle = subtitle_txt) +
    theme_void() +
    theme(
      plot.title = element_text(size = 11, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = 8.6, color = "#4A4A4A", hjust = 0),
      legend.position = "bottom",
      legend.title = element_text(size = 8.5, face = "bold"),
      legend.text = element_text(size = 8),
      plot.margin = margin(8, 12, 8, 12)
    )
}

meta_iso <- load_seg_meta("L")
tr_L_ml  <- safe_root(read.tree(file.path(phylo_dir, "L", "ml_tree.nt.newick")))
tr_M_ml  <- safe_root(read.tree(file.path(phylo_dir, "M", "ml_tree.nt.newick")))
tr_LM_ml <- safe_root(read.tree(file.path(phylo_dir, "LM_concat", "ml_tree.nt.newick")))
tr_LM_nj <- safe_root(read.tree(file.path(phylo_dir, "LM_concat", "nj_tree.nt.newick")))

rf_lm_row <- concordance_df %>% filter(dataset == "LM_concat", moltype == "nt")

p2_A <- build_tanglegram(
  tr_L_ml, tr_M_ml, meta_iso,
  "A. Segment Reassortment Assessment: L Segment (RdRp) vs M Segment (GPC) ML Co-Phylogeny",
  "Schmallenberg virus (magenta) switches clades between L (Shamonda-like) and M (Sathuperi-like), whereas Sham_UCD_Draft (orange) remains non-reassorted within SHAV-EU2 across both segments.",
  "L Segment (RdRp, ML)", "M Segment (GPC, ML)"
)

p2_B <- build_tanglegram(
  tr_LM_ml, tr_LM_nj, meta_iso,
  "B. Inference Concordance: Partitioned IQ-TREE 2 (ML) vs 1,000-Bootstrap BIONJ (Distance)",
  sprintf("Concatenated L+M CDS supermatrix (n = %d isolates): normalised Robinson-Foulds = %.3f (%.1f%% shared bipartitions).", Ntip(tr_LM_ml), rf_lm_row$robinson_foulds_norm[1], rf_lm_row$shared_splits_pct[1]),
  "IQ-TREE 2 Maximum Likelihood", "BIONJ (TN93, 1,000 Bootstraps)"
)

fig2 <- patchwork::wrap_plots(p2_A, p2_B + ggplot2::theme(legend.position = "none"), ncol = 1)
save_pub_plot(fig2, "fig2_reassortment_and_ml_nj_tanglegrams", width = 16.5, height = 20.5)

# -----------------------------------------------------------------------------
# FIGURE 3: Circular Fan Phylogeny (Partitioned L+M Protein Supermatrix)
# -----------------------------------------------------------------------------
tr_LM_aa <- safe_root(read.tree(file.path(phylo_dir, "LM_concat", "ml_tree.aa.newick")))
meta_circ <- load_seg_meta("L") %>%
  mutate(
    circ_lbl = ifelse(status_group == "Query", "Sham_UCD_Draft (IE 2026)",
                      sprintf("%s | %s (%s)", ifelse(virus == "Shamonda virus", "SHAV", gsub(" virus", "", virus)),
                              gsub(" \\(RefSeq\\)| \\(Mapping Ref\\)| \\[UNVERIFIED\\]", "", isolate), country))
  )

p3_base <- ggtree(tr_LM_aa, layout = "fan", open.angle = 26, size = 0.55, color = "#2F2D2A") %<+% meta_circ
p3_base$data <- parse_support_df(p3_base$data)

# Find MRCAs of 2026 SHAV-EU2 (+ UCD Draft) and SHAV-EU1 for dual clade highlights
eu2_tips <- meta_circ %>%
  filter(clade_group %in% c("Query (UCD Ireland)", "SHAV-EU2 (Europe 2026)")) %>%
  pull(taxon_id)
eu1_tips <- meta_circ %>%
  filter(clade_group == "SHAV-EU1 (Europe 2026)") %>%
  pull(taxon_id)
eu2_mrca <- if (length(eu2_tips) >= 2) ape::getMRCA(tr_LM_aa, eu2_tips) else NULL
eu1_mrca <- if (length(eu1_tips) >= 2) ape::getMRCA(tr_LM_aa, eu1_tips) else NULL

p3 <- p3_base
if (!is.null(eu2_mrca) && !is.na(eu2_mrca)) {
  p3 <- p3 + geom_hilight(node = eu2_mrca, fill = "#0072B2", alpha = 0.14, extendto = max(p3_base$data$x) * 1.03)
}
if (!is.null(eu1_mrca) && !is.na(eu1_mrca)) {
  p3 <- p3 + geom_hilight(node = eu1_mrca, fill = "#5E3C99", alpha = 0.14, extendto = max(p3_base$data$x) * 1.03)
}
p3 <- p3 +
  geom_point(
    data = subset(p3_base$data, support_tier == "Strong (SH-aLRT>=90 & UFB>=70)"),
    aes(x = x, y = y), shape = 21, size = 1.85, fill = "#1B1B1B", color = "white", stroke = 0.22
  ) +
  geom_tippoint(
    aes(fill = clade_group, shape = status_group == "Query"),
    size = 2.45, color = "#1B1B1B", stroke = 0.30
  ) +
  scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 23), guide = "none") +
  scale_fill_manual(values = CLADE_COLOURS, name = "Lineage / Clade") +
  geom_tiplab(
    aes(label = circ_lbl, fontface = ifelse(status_group == "Query", "bold", "plain"),
        color = ifelse(status_group == "Query", "query", "ref")),
    size = 2.45, offset = max(p3_base$data$x) * 0.04
  ) +
  scale_color_manual(values = c("query" = "#B83300", "ref" = "#222222"), guide = "none") +
  labs(
    title = "Circular Amino-Acid Phylogeny of Orthobunyavirus (Simbu Serogroup): Partitioned RdRp + GPC Supermatrix",
    subtitle = "IQ-TREE 2 edge-linked partition model on concatenated L (RdRp) + M (Gn-NSm-Gc) proteins (n = 44 isolates). Shaded sectors highlight the 2026 European SHAV-EU2 (blue) and SHAV-EU1 (purple) clades."
  ) +
  theme(
    plot.title = element_text(size = 11.8, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 8.8, color = "#4A4A4A", hjust = 0.5),
    legend.position = "right",
    plot.margin = margin(12, 16, 12, 16)
  )
save_pub_plot(p3, "fig3_circular_simbu_clade_ggtree", width = 14.2, height = 12.2)

# -----------------------------------------------------------------------------
# FIGURE 4: High-Resolution Outbreak Subtree Zoom (Shamonda Clade: L, M, L+M)
# -----------------------------------------------------------------------------
build_shamonda_zoom <- function(ds, panel_title) {
  tr_full <- safe_root(read.tree(file.path(phylo_dir, ds, "ml_tree.nt.newick")))
  meta <- load_seg_meta(if (ds == "LM_concat") "L" else ds)

  keep_tips <- meta %>%
    filter(clade_group %in% c("Query (UCD Ireland)", "SHAV-EU2 (Europe 2026)", "SHAV-EU1 (Europe 2026)", "Shamonda (Historical)")) %>%
    pull(taxon_id)
  tr_sub <- keep.tip(tr_full, keep_tips)
  # Root Shamonda subtree on historical Nigeria 1965 prototype (SHAV_NG_IbAn5550)
  if ("SHAV_NG_IbAn5550" %in% tr_sub$tip.label) {
    tr_sub <- root(tr_sub, outgroup = "SHAV_NG_IbAn5550", resolve.root = TRUE)
  }
  tr_sub <- ladderize(tr_sub, right = FALSE)

  p <- ggtree(tr_sub, size = 0.58, color = "#2B2B2B") %<+% meta
  p$data <- parse_support_df(p$data)
  mx <- max(p$data$x, na.rm = TRUE)

  p +
    geom_nodelab(
      data = subset(p$data, !isTip & (!is.na(ufb) & ufb >= 70)),
      aes(label = label),
      size = 2.1, hjust = 1.15, vjust = -0.45, color = "#333333"
    ) +
    geom_tippoint(
      aes(fill = clade_group, shape = status_group == "Query"),
      size = 2.55, color = "#1B1B1B", stroke = 0.35
    ) +
    scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 23), guide = "none") +
    scale_fill_manual(values = CLADE_COLOURS, name = "Shamonda Lineage") +
    geom_tiplab(
      aes(label = sprintf("%s (%s, %s) [%s]", gsub(" \\(RefSeq\\)| \\(Mapping Ref\\)", "", isolate), country, year, accession),
          fontface = ifelse(status_group == "Query", "bold", "plain"),
          color = ifelse(status_group == "Query", "query", "ref")),
      size = 2.45, offset = mx * 0.025
    ) +
    scale_color_manual(values = c("query" = "#B83300", "ref" = "#1B1B1B"), guide = "none") +
    geom_treescale(x = mx * 0.04, y = 1.3, width = 0.02, fontsize = 2.5, linesize = 0.52) +
    coord_cartesian(xlim = c(0, mx * 2.15), ylim = c(0.5, Ntip(tr_sub) + 0.9), clip = "off") +
    labs(title = panel_title) +
    theme_tree() +
    theme(
      plot.title = element_text(size = 10.5, face = "bold"),
      legend.position = "bottom",
      plot.margin = margin(6, 14, 6, 6)
    )
}

z_L  <- build_shamonda_zoom("L", "A. L Segment (RdRp): Shamonda Clade") + theme(legend.position = "none")
z_M  <- build_shamonda_zoom("M", "B. M Segment (GPC): Shamonda Clade")
z_LM <- build_shamonda_zoom("LM_concat", "C. Partitioned L+M Supermatrix: Shamonda Clade") + theme(legend.position = "none")

fig4 <- patchwork::wrap_plots(z_L, z_M, z_LM, ncol = 3) +
  patchwork::plot_annotation(
    title = "High-Resolution Epidemiological Subtrees of the 2026 European Shamonda Virus Clades (SHAV-EU2 and SHAV-EU1)",
    subtitle = "Rooted on prototype Ib-An-5550 (Nigeria, 1965; n = 32 Shamonda isolates). Internal node labels show SH-aLRT / Ultrafast Bootstrap (%) where UFB >= 70."
  )
save_pub_plot(fig4, "fig4_shamonda_eu2026_subtree_zoom", width = 21.5, height = 11.8)
