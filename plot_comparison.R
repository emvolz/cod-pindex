library(ape)
library(cod)
library(stringr)
library(ggplot2)
library(cowplot)
library(ggtree)
library(lubridate)

BASEDIR <- local({ a <- commandArgs(trailingOnly=FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)]); if (length(f)) dirname(normalizePath(f)) else getwd() })  # repo root = directory of this script (portable across machines)
source(file.path(BASEDIR, '2_Functions/2_1_Index_computation_20240909.R'))

PARAMS <- list(
  `SARS-CoV-2` = list(
    tree_file = '1_Data/1_1_SARS_CoV_2/Tree_SARSCoV2_global_alltime_nextstrain_20230414.nexus',
    csv_file = '1_Data/1_1_SARS_CoV_2/List_all_isolates_SARSCoV2_global_20230414.csv',
    reader = 'nexus',
    genome_length = 29903, mutation_rate = 8.1e-4, timescale = 0.15, wind = 15/365,
    time_from_tiplabel = function(tl) as.numeric(sapply(tl, function(x) tail(str_split(x, '/')[[1]], 2)[1])),
    clade_from_tiplabel = function(tl) sapply(tl, function(x) tail(strsplit(x, '/')[[1]], 1)),
    clade_col = NULL
  ),
  H3N2 = list(
    tree_file = '1_Data/1_2_H3N2/Tree_H3N2_ha_global_12y_nextstrain_20230414.nexus',
    csv_file = '1_Data/1_2_H3N2/List_all_isolates_H3N2_global_20230414.csv',
    reader = 'nexus',
    genome_length = 1701, mutation_rate = 3.6e-3, timescale = 0.4, wind = 0.25,
    time_from_tiplabel = function(tl) as.numeric(sapply(tl, function(x) tail(str_split(x, '/')[[1]], 2)[1])),
    clade_from_tiplabel = function(tl) {
      sapply(tl, function(x) {
        last <- tail(strsplit(x, '/')[[1]], 1)
        if (!is.na(suppressWarnings(as.numeric(last)))) NA_character_ else last
      })
    },
    clade_col = NULL
  ),
  `B. pertussis` = list(
    tree_file = '1_Data/1_3_Pertussis/Tree_Bpertussis_France_20230901.tree',
    csv_file = '1_Data/1_3_Pertussis/List_all_isolates_Bpertussis_France.csv',
    reader = 'nexus',
    genome_length = 4132631, mutation_rate = 3.2e-7, timescale = 2, wind = 1,
    time_from_tiplabel = function(tl) as.numeric(sapply(tl, function(x) strsplit(x, '\\|')[[1]][2])),
    clade_from_tiplabel = NULL,
    clade_col = 'Genotype'
  )
)

# --- Process all datasets (use cache if available) ---
cache_file <- file.path(BASEDIR, 'all_data_for_plots.rds')
if (file.exists(cache_file)) {
  cat("Loading cached data from", cache_file, "\n")
  all_data <- readRDS(cache_file)
} else {
all_data <- list()

for (pathogen in names(PARAMS)) {
  cat("Processing:", pathogen, "\n")
  p <- PARAMS[[pathogen]]

  tree_path <- file.path(BASEDIR, p$tree_file)
  tr <- if (p$reader == 'nexus') read.nexus(tree_path) else read.tree(tree_path)
  tr <- collapse.singles(ladderize(multi2di(tr, random = FALSE), right = FALSE))
  n <- Ntip(tr)

  # Sampling times
  if (!is.null(p$time_from_tiplabel)) {
    times_seqs <- p$time_from_tiplabel(tr$tip.label)
  } else {
    csv <- read.csv(file.path(BASEDIR, p$csv_file))
    m <- match(tr$tip.label, csv$Isolate)
    if (any(is.na(m))) m <- match(tr$tip.label, csv$Accession_number)
    times_seqs <- csv$Collection_time[m]
  }
  names(times_seqs) <- tr$tip.label

  # Clade labels for tips
  if (!is.null(p$clade_from_tiplabel)) {
    tip_clades <- p$clade_from_tiplabel(tr$tip.label)
  } else {
    csv <- read.csv(file.path(BASEDIR, p$csv_file))
    tip_ids <- sapply(tr$tip.label, function(x) strsplit(x, '\\|')[[1]][1])
    m <- match(tip_ids, csv$Accession_number)
    still_na <- is.na(m)
    m[still_na] <- match(tip_ids[still_na], csv$Isolate)
    still_na <- is.na(m)
    m[still_na] <- match(tr$tip.label[still_na], csv$Isolate)
    still_na <- is.na(m)
    m[still_na] <- match(tr$tip.label[still_na], csv$Accession_number)
    tip_clades <- csv[[p$clade_col]][m]
  }

  # COD
  cat("  codls...\n")
  f <- codls(tr, ncpu = 8)
  psi <- coef(f)

  # Pindex
  cat("  pindex...\n")
  genetic_distance_mat <- dist.nodes.with.names(tr)
  nroot <- n + 1
  distance_to_root <- genetic_distance_mat[nroot, ]
  root_height <- times_seqs[which(tr$tip.label == names(distance_to_root[1]))] - distance_to_root[1]
  nodes_height <- root_height + distance_to_root[n + (1:(n - 1))]

  dataset_with_nodes <- data.frame(
    ID = c(1:n, n + (1:(n - 1))),
    name_seq = c(tr$tip.label, n + (1:(n - 1))),
    time = c(times_seqs, nodes_height),
    is.node = c(rep('no', n), rep('yes', (n - 1)))
  )

  wind <<- p$wind
  pindex <- compute.index(
    time_distance_mat = genetic_distance_mat, timed_tree = tr,
    time_window = p$wind, metadata = dataset_with_nodes,
    mutation_rate = p$mutation_rate, timescale = p$timescale,
    genome_length = p$genome_length
  )

  # Node times for all nodes
  M <- length(psi)
  node_times <- c(times_seqs, nodes_height)
  is_tip <- 1:M <= n

  # Clade for internal nodes: NA
  all_clades <- c(tip_clades, rep(NA_character_, n - 1))

  all_data[[pathogen]] <- list(
    tr = tr, f = f, n = n, M = M,
    psi = psi, pindex = pindex,
    node_times = node_times, is_tip = is_tip,
    clades = all_clades, tip_clades = tip_clades,
    root_height = root_height,
    max_tip_time = max(times_seqs, na.rm = TRUE)
  )
  cat("  done.\n")
}

saveRDS(all_data, cache_file)
} # end if !cache

# =========================================================================
# PLOT 1: 2x4 grid — row 1 = log coalescent odds, row 2 = phylowave index
# =========================================================================
cat("Generating Plot 1: 2x4 grid...\n")

plot_panels <- list()

legend_theme <- theme(
  legend.position = "inside",
  legend.position.inside = c(0.02, 0.98),
  legend.justification = c(0, 1),
  legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
  legend.key.size = unit(0.35, "cm"),
  legend.text = element_text(size = 8),
  legend.title = element_blank(),
  legend.margin = margin(1, 2, 1, 2),
  plot.title = element_text(size = 10, face = "bold")
)

pathogen_names <- names(all_data)
for (i in seq_along(pathogen_names)) {
  pathogen <- pathogen_names[i]
  d <- all_data[[pathogen]]
  n <- d$n
  is_first_col <- (i == 1)

  top_n <- 8
  clade_tab <- sort(table(d$tip_clades), decreasing = TRUE)
  top_clades <- names(clade_tab)[1:min(top_n, length(clade_tab))]

  clade_display <- d$tip_clades
  clade_display[!is.na(clade_display) & !(clade_display %in% top_clades)] <- "Other"
  clade_display[clade_display %in% c("Other", "Others") & !is.na(clade_display)] <- NA_character_

  df <- data.frame(
    time = d$node_times[1:n],
    psi = d$psi[1:n],
    pindex = d$pindex[1:n],
    clade = clade_display,
    stringsAsFactors = FALSE
  )
  df <- df[!is.na(df$clade), ]

  is_pertussis <- grepl("pertussis", pathogen, ignore.case = TRUE)

  tip_times <- d$node_times[1:n]
  if (is_pertussis) {
    xlim_lo <- 1980
  } else {
    q_lo <- quantile(tip_times, 0.005, na.rm = TRUE)
    tip_range <- diff(range(tip_times, na.rm = TRUE))
    xlim_lo <- if ((max(tip_times, na.rm=TRUE) - q_lo) < 0.5 * tip_range) min(tip_times, na.rm=TRUE) - 0.02 * tip_range else q_lo - 0.02 * tip_range
  }
  xlim_hi <- max(d$node_times[1:n], na.rm = TRUE)

  # Horizontal mean lines per clade, bounded by data range
  clade_means <- do.call(rbind, lapply(split(df, df$clade), function(cd) {
    data.frame(clade = cd$clade[1],
               ymin_psi = mean(cd$psi, na.rm = TRUE),
               xmin = min(cd$time, na.rm = TRUE),
               xmax = max(cd$time, na.rm = TRUE))
  }))

  p_psi <- ggplot(df, aes(x = time, y = psi, color = clade)) +
    geom_point(size = 0.4, alpha = 0.6) +
    coord_cartesian(xlim = c(xlim_lo, xlim_hi)) +
    labs(x = NULL,
         y = if (is_first_col) "Log coalescent odds" else NULL,
         title = pathogen) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "none",
          plot.title = element_text(size = 10, face = "bold"))
  if (!is_pertussis) {
    p_psi <- p_psi +
      geom_segment(data = clade_means,
                   aes(x = xmin, xend = xmax, y = ymin_psi, yend = ymin_psi, color = clade),
                   linewidth = 0.7, inherit.aes = FALSE)
  }

  p_pindex <- ggplot(df, aes(x = time, y = pindex, color = clade)) +
    geom_point(size = 0.4, alpha = 0.6) +
    coord_cartesian(xlim = c(xlim_lo, xlim_hi)) +
    labs(x = NULL,
         y = if (is_first_col) "Phylowave index" else NULL,
         title = NULL) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom",
          legend.key.size = unit(0.35, "cm"),
          legend.text = element_text(size = 8),
          legend.title = element_blank(),
          legend.margin = margin(0, 0, 0, 0),
          plot.title = element_text(size = 10, face = "bold")) +
    guides(color = guide_legend(nrow = 2, override.aes = list(size = 2, alpha = 1)))
  if (!is_pertussis) {
    p_pindex <- p_pindex +
      geom_smooth(method = "loess", se = FALSE, linewidth = 0.7)
  }

  plot_panels[[paste0(pathogen, "_psi")]] <- p_psi
  plot_panels[[paste0(pathogen, "_pindex")]] <- p_pindex
}

# 2x3: row 1 = log coalescent odds, row 2 = phylowave index; columns = pathogens
row_psi <- plot_grid(
  plot_panels[["SARS-CoV-2_psi"]], plot_panels[["H3N2_psi"]],
  plot_panels[["B. pertussis_psi"]],
  ncol = 3, align = "hv", axis = "tblr"
)
row_pindex <- plot_grid(
  plot_panels[["SARS-CoV-2_pindex"]], plot_panels[["H3N2_pindex"]],
  plot_panels[["B. pertussis_pindex"]],
  ncol = 3, align = "hv", axis = "tblr"
)
grid_2x3 <- plot_grid(row_psi, row_pindex, ncol = 1, rel_heights = c(1, 1.1))

ggsave(file.path(BASEDIR, 'fig_2x3_psi_pindex.pdf'), grid_2x3,
       width = 10, height = 7)
cat("Saved fig_2x3_psi_pindex.pdf\n")


# =========================================================================
# PLOT 2: For each pathogen — tree + psi + pindex vertically aligned
# =========================================================================
cat("Generating Plot 2: tree + psi + pindex panels...\n")

for (pathogen in names(all_data)) {
  cat("  ", pathogen, "...\n")
  d <- all_data[[pathogen]]
  tr <- d$tr
  f <- d$f
  n <- d$n

  # Clade labels — top clades
  top_n <- 8
  clade_tab <- sort(table(d$tip_clades), decreasing = TRUE)
  top_clades <- names(clade_tab)[1:min(top_n, length(clade_tab))]
  clade_display <- d$tip_clades
  clade_display[!is.na(clade_display) & !(clade_display %in% top_clades)] <- "Other"
  clade_display[clade_display %in% c("Other", "Others") & !is.na(clade_display)] <- NA_character_

  # --- Tree panel using ggtree ---
  fdf <- data.frame(node = 1:d$M, theta = d$psi)
  class(tr) <- 'phylo'
  mrsd_date <- lubridate::date_decimal(d$max_tip_time)
  pl_tree <- ggtree(tr, mrsd = mrsd_date, size = 0.25) %<+% fdf +
    aes(color = theta) +
    scale_color_gradient2(low = 'blue', mid = 'lightblue', high = 'red',
                          midpoint = 0, name = "Log coalescent odds") +
    theme_tree2() +
    theme(legend.position = "inside",
          legend.position.inside = c(0.02, 0.98),
          legend.justification = c(0, 1),
          legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
          plot.title = element_text(size = 10, face = "bold"),
          legend.text = element_text(size = 8)) +
    ggtitle(pathogen)

  # --- Tips-only data frame (exclude NA and Other clades) ---
  tip_df <- data.frame(
    time = date_decimal(d$node_times[1:n]),
    psi = d$psi[1:n],
    pindex = d$pindex[1:n],
    clade = clade_display,
    stringsAsFactors = FALSE
  )
  tip_df <- tip_df[!is.na(tip_df$clade), ]

  is_pertussis2 <- grepl("pertussis", pathogen, ignore.case = TRUE)

  tip_times <- d$node_times[1:n]
  if (is_pertussis2) {
    xlim_lo <- 1980
  } else {
    q_lo <- quantile(tip_times, 0.005, na.rm = TRUE)
    tip_range <- diff(range(tip_times, na.rm = TRUE))
    xlim_lo <- if ((max(tip_times, na.rm=TRUE) - q_lo) < 0.5 * tip_range) min(tip_times, na.rm=TRUE) - 0.02 * tip_range else q_lo - 0.02 * tip_range
  }
  xlim_hi <- max(d$node_times[1:n], na.rm = TRUE)
  xlim_dates <- date_decimal(c(xlim_lo, xlim_hi))

  tree_legend_theme <- theme(
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    legend.key.size = unit(0.35, "cm"),
    legend.text = element_text(size = 8),
    legend.title = element_blank(),
    legend.margin = margin(1, 2, 1, 2)
  )

  # Horizontal mean lines per clade (Date x-axis)
  clade_means2 <- do.call(rbind, lapply(split(tip_df, tip_df$clade), function(cd) {
    data.frame(clade = cd$clade[1],
               ymean = mean(cd$psi, na.rm = TRUE),
               xmin = min(cd$time, na.rm = TRUE),
               xmax = max(cd$time, na.rm = TRUE))
  }))

  pl_psi <- ggplot(tip_df, aes(x = time, y = psi, color = clade)) +
    geom_point(size = 0.5, alpha = 0.7) +
    coord_cartesian(xlim = xlim_dates) +
    labs(x = NULL, y = "Log coalescent odds") +
    theme_minimal(base_size = 10) +
    tree_legend_theme +
    guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))
  if (!is_pertussis2) {
    pl_psi <- pl_psi +
      geom_segment(data = clade_means2,
                   aes(x = xmin, xend = xmax, y = ymean, yend = ymean, color = clade),
                   linewidth = 0.7, inherit.aes = FALSE)
  }

  pl_pindex <- ggplot(tip_df, aes(x = time, y = pindex, color = clade)) +
    geom_point(size = 0.5, alpha = 0.7) +
    coord_cartesian(xlim = xlim_dates) +
    labs(x = NULL, y = "Phylowave index") +
    theme_minimal(base_size = 10) +
    theme(legend.position = "none")
  if (!is_pertussis2) {
    pl_pindex <- pl_pindex +
      geom_smooth(method = "loess", se = FALSE, linewidth = 0.7)
  }

  # Stack vertically
  combined <- plot_grid(
    pl_tree, pl_psi, pl_pindex,
    ncol = 1, align = "v", axis = "lr",
    rel_heights = c(1.2, 0.8, 0.68)
  )

  fname <- paste0('fig_tree_psi_pindex_', gsub('[. ]', '_', pathogen), '.pdf')
  ggsave(file.path(BASEDIR, fname), combined,
         width = 7, height = 6.5)
  cat("  Saved", fname, "\n")
}

cat("\nAll plots complete.\n")
