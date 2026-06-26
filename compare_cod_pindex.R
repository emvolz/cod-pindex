library(ape)
library(cod)
library(stringr)

BASEDIR <- local({ a <- commandArgs(trailingOnly=FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)]); if (length(f)) dirname(normalizePath(f)) else getwd() })  # repo root = directory of this script (portable across machines)
source(file.path(BASEDIR, '2_Functions/2_1_Index_computation_20240909.R'))

# Pathogen-specific parameters from Lefrancq et al. (2025) Nature
PARAMS <- list(
  SARS_CoV_2 = list(
    tree_file = '1_Data/1_1_SARS_CoV_2/Tree_SARSCoV2_global_alltime_nextstrain_20230414.nexus',
    csv_file = '1_Data/1_1_SARS_CoV_2/List_all_isolates_SARSCoV2_global_20230414.csv',
    reader = 'nexus',
    genome_length = 29903,
    mutation_rate = 8.1e-4,
    timescale = 0.15,
    wind = 15/365,
    time_from_tiplabel = function(tl) as.numeric(sapply(tl, function(x) tail(str_split(x, '/')[[1]], 2)[1]))
  ),
  H3N2 = list(
    tree_file = '1_Data/1_2_H3N2/Tree_H3N2_ha_global_12y_nextstrain_20230414.nexus',
    csv_file = '1_Data/1_2_H3N2/List_all_isolates_H3N2_global_20230414.csv',
    reader = 'nexus',
    genome_length = 1701,
    mutation_rate = 3.6e-3,
    timescale = 0.4,
    wind = 0.25,
    time_from_tiplabel = function(tl) as.numeric(sapply(tl, function(x) tail(str_split(x, '/')[[1]], 2)[1]))
  ),
  Pertussis = list(
    tree_file = '1_Data/1_3_Pertussis/Tree_Bpertussis_France_20230901.tree',
    csv_file = '1_Data/1_3_Pertussis/List_all_isolates_Bpertussis_France.csv',
    reader = 'nexus',
    genome_length = 4132631,
    mutation_rate = 3.2e-7,
    timescale = 2,
    wind = 1,
    time_from_tiplabel = function(tl) as.numeric(sapply(tl, function(x) strsplit(x, '\\|')[[1]][2]))
  ),
  TB = list(
    tree_file = '1_Data/1_4_TB/Tree_Mtuberculosis_Samara_Russia_20230901.tree',
    csv_file = '1_Data/1_4_TB/List_all_isolates_TB_Samara_Russia_20231216.csv',
    reader = 'newick',
    genome_length = 4411532,
    mutation_rate = 4.6e-8,
    timescale = 30,
    wind = 15,
    time_from_tiplabel = NULL  # need CSV lookup
  )
)

results <- list()

# pathogen <- names(PARAMS)[1]; print(pathogen)

for (pathogen in names(PARAMS)) 
{

  cat("\n========================================\n")
  cat("Processing:", pathogen, "\n")
  cat("========================================\n")
  p <- PARAMS[[pathogen]]

  # --- Load tree ---
  tree_path <- file.path(BASEDIR, p$tree_file)
  if (p$reader == 'nexus') {
    tr <- read.nexus(tree_path)
  } else {
    tr <- read.tree(tree_path)
  }
  tr <- collapse.singles(ladderize(multi2di(tr, random = FALSE), right = FALSE))
  n <- Ntip(tr)
  cat("Tips:", n, "\n")

  # --- Get sampling times ---
  if (!is.null(p$time_from_tiplabel)) {
    times_seqs <- p$time_from_tiplabel(tr$tip.label)
  } else {
    csv <- read.csv(file.path(BASEDIR, p$csv_file))
    m <- match(tr$tip.label, csv$Isolate)
    if (any(is.na(m))) m <- match(tr$tip.label, csv$Accession_number)
    times_seqs <- csv$Collection_time[m]
  }
  names(times_seqs) <- tr$tip.label
  cat("Time range:", range(times_seqs, na.rm = TRUE), "\n")

  # --- COD (codls with default tau optimisation) ---
  cat("Fitting codls...\n")
  st <- Sys.time()
  f <- codls(tr, ncpu = 8)
  elapsed_cod <- Sys.time() - st
  cat("codls done in", format(elapsed_cod), "\n")
  psi <- coef(f)
  cat("RMSCLO:", rmsclo(f), "  Neff:", neffextant(f), "\n")

  # manual inspection 
  if (FALSE){
      stop('cp')

      library( ggtree ) ; 
        pl = plot( f ) 
        pl$layers <- Filter(function(x) !inherits(x$geom, "GeomText"), pl$layers)
        plot(pl)

      fcl <- computeclusters( f ) 
      plfcl <- plotclusters( f, fcl )
      plfcl$layers <- Filter(function(x) !inherits(x$geom, "GeomText"), plfcl$layers)
        plot( plfcl )
  }

  # --- Phylowave pindex ---
  cat("Computing pindex...\n")
  st <- Sys.time()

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

  # matrices.computation uses 'wind' as a global variable (bug in phylowave code)
  wind <<- p$wind
  pindex <- compute.index(
    time_distance_mat = genetic_distance_mat,
    timed_tree = tr,
    time_window = p$wind,
    metadata = dataset_with_nodes,
    mutation_rate = p$mutation_rate,
    timescale = p$timescale,
    genome_length = p$genome_length
  )
  elapsed_pindex <- Sys.time() - st
  cat("pindex done in", format(elapsed_pindex), "\n")

  # --- Store results ---
  M <- length(psi)
  is_tip <- 1:M <= n

  results[[pathogen]] <- list(
    n = n,
    psi = psi,
    pindex = pindex,
    is_tip = is_tip,
    times = dataset_with_nodes$time,
    rmsclo = rmsclo(f),
    neff = neffextant(f),
    logtau = f$logtau
  )

  # --- Summary stats ---
  cat("\n--- COD psi ---\n")
  cat("Tips:     mean =", round(mean(psi[is_tip]), 4), " sd =", round(sd(psi[is_tip]), 4), "\n")
  cat("Internal: mean =", round(mean(psi[!is_tip]), 4), " sd =", round(sd(psi[!is_tip]), 4), "\n")

  cat("\n--- Pindex ---\n")
  cat("Tips:     mean =", round(mean(pindex[1:n], na.rm = TRUE), 4), " sd =", round(sd(pindex[1:n], na.rm = TRUE), 4), "\n")
  cat("Internal: mean =", round(mean(pindex[(n+1):length(pindex)], na.rm = TRUE), 4),
      " sd =", round(sd(pindex[(n+1):length(pindex)], na.rm = TRUE), 4), "\n")

  cat("\n--- Correlation (tips) ---\n")
  cat("Pearson r:", round(cor(psi[1:n], pindex[1:n], use = "complete.obs"), 4), "\n")
  cat("Spearman rho:", round(cor(psi[1:n], pindex[1:n], use = "complete.obs", method = "spearman"), 4), "\n")

  cat("\n--- Correlation (all nodes) ---\n")
  nall <- min(length(psi), length(pindex))
  cat("Pearson r:", round(cor(psi[1:nall], pindex[1:nall], use = "complete.obs"), 4), "\n")
  cat("Spearman rho:", round(cor(psi[1:nall], pindex[1:nall], use = "complete.obs", method = "spearman"), 4), "\n")
}

# --- Save results ---
saveRDS(results, file.path(BASEDIR, 'cod_pindex_results.rds'))
cat("\n\nResults saved to cod_pindex_results.rds\n")

# --- Summary table ---
cat("\n\n========================================\n")
cat("SUMMARY TABLE\n")
cat("========================================\n")
cat(sprintf("%-12s %5s %8s %6s %8s %8s %8s %8s\n",
    "Pathogen", "n", "RMSCLO", "Neff", "logtau",
    "r_tips", "rho_tips", "rho_all"))
for (pathogen in names(results)) {
  r <- results[[pathogen]]
  n <- r$n
  nall <- min(length(r$psi), length(r$pindex))
  rt <- cor(r$psi[1:n], r$pindex[1:n], use = "complete.obs")
  rhot <- cor(r$psi[1:n], r$pindex[1:n], use = "complete.obs", method = "spearman")
  rhoa <- cor(r$psi[1:nall], r$pindex[1:nall], use = "complete.obs", method = "spearman")
  cat(sprintf("%-12s %5d %8.4f %6.1f %8.2f %8.4f %8.4f %8.4f\n",
      pathogen, n, r$rmsclo, r$neff, r$logtau, rt, rhot, rhoa))
}

# --- Plots ---
pdf(file.path(BASEDIR, 'cod_vs_pindex.pdf'), width = 12, height = 10)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))

for (pathogen in names(results)) {
  r <- results[[pathogen]]
  n <- r$n
  nall <- min(length(r$psi), length(r$pindex))

  col_tip <- adjustcolor('steelblue', 0.4)
  col_int <- adjustcolor('tomato', 0.4)
  cols <- ifelse(1:nall <= n, col_tip, col_int)

  plot(r$psi[1:nall], r$pindex[1:nall],
       col = cols, pch = 16, cex = 0.5,
       xlab = expression(paste("COD ", psi)),
       ylab = "Phylowave pindex",
       main = pathogen)
  rho <- cor(r$psi[1:nall], r$pindex[1:nall], use = "complete.obs", method = "spearman")
  legend("topright", legend = c(
    paste0("rho = ", round(rho, 3)),
    "tips", "internal"),
    col = c(NA, 'steelblue', 'tomato'),
    pch = c(NA, 16, 16), bty = 'n', cex = 0.8)
}
dev.off()

# --- Distribution comparison plots ---
pdf(file.path(BASEDIR, 'distributions_tip_vs_internal.pdf'), width = 14, height = 10)
par(mfrow = c(2, 4), mar = c(4, 4, 3, 1))

for (pathogen in names(results)) {
  r <- results[[pathogen]]
  n <- r$n
  nall <- min(length(r$psi), length(r$pindex))

  psi_tips <- r$psi[1:n]
  psi_int <- r$psi[(n+1):nall]

  boxplot(list(Tips = psi_tips, Internal = psi_int),
          col = c('steelblue', 'tomato'),
          main = paste(pathogen, "- COD psi"),
          ylab = expression(psi), outline = FALSE)

  pindex_tips <- r$pindex[1:n]
  pindex_int <- r$pindex[(n+1):length(r$pindex)]

  boxplot(list(Tips = pindex_tips, Internal = pindex_int),
          col = c('steelblue', 'tomato'),
          main = paste(pathogen, "- Pindex"),
          ylab = "Pindex", outline = FALSE)
}
dev.off()

cat("\nPlots saved to cod_vs_pindex.pdf and distributions_tip_vs_internal.pdf\n")
cat("Done.\n")
