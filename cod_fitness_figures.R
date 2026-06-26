#!/usr/bin/env Rscript
###############################################################################
## COD vs fitness -- SARS-CoV-2 analysis and combined figure
## ---------------------------------------------------------------------------
## Compares the coalescent-odds statistic (psi = log coalescent odds, "COD")
## and the phylowave index (pindex, an LBI-derived statistic) against an
## external per-variant fitness reference for SARS-CoV-2, and renders the
## full-page combined figure.
##
## OUTPUT (written to BASEDIR):
##   fig_tree_psi_pindex_SARS-CoV-2_fitness_portrait_v2.pdf   (full-page portrait)
##   - panel letters are intentionally omitted (added by hand downstream).
##
## INPUT:
##   all_data_for_plots.rds -- cached per-pathogen objects from the phylowave
##     comparison pipeline. Its "SARS-CoV-2" element provides the time-scaled
##     tree (tr), per-node coalescent log-odds (psi), phylowave index (pindex),
##     node times, Nextstrain clade labels and tree metadata.
##
## REFERENCE FITNESS:
##   PyR0 relative reproduction number R/R_A (each lineage relative to the
##   ancestral A). Method: Obermeyer et al. 2022, Science (doi:10.1126/science.abm1208).
##   VALUES are from the lineage table paper/strains.tsv in the pyro-cov repo
##   (github.com/broadinstitute/pyro-cov) at commit 10bb7d5 -- the "9/19 run" of
##   20 Sep 2022 (lineage birthdays to Aug 2022), i.e. a LATER run than the
##   published Science analysis / the archived v0.2.1 (doi:10.5281/zenodo.6399987).
##   Each variant group is matched to its base PANGO lineage (hard-coded in `ref`).
##   R_A cancels in ratios, so R_i/R_{i-1} = (R/R_A)_i/(R/R_A)_{i-1}.
##
## KEY DEFINITIONS:
##   level fitness axis            : ln(R/R_A)        (log scale, matches log-odds psi)
##   per-sweep selection coeff.    : s = R_i/R_{i-1} - 1   (incoming variant over
##                                   the one it replaces, along the dominant chain)
##   co-circulation window         : [0.5%, 99.5%] quantiles of a variant's tip
##                                   times (trims straggler outliers); two
##                                   variants co-circulate iff windows overlap.
###############################################################################

suppressMessages({
  library(ape); library(ggplot2); library(cowplot); library(ggtree); library(lubridate)
})

BASEDIR <- local({ a <- commandArgs(trailingOnly=FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)]); if (length(f)) dirname(normalizePath(f)) else getwd() })  # repo root = directory of this script (portable across machines)
set.seed(42)            # reproducible permutation tests
NPERM   <- 5000         # permutations for the de-trending p-values (raise for finer p)

## ===========================================================================
## 1. Load cached SARS-CoV-2 objects
## ===========================================================================
d   <- readRDS(file.path(BASEDIR, 'all_data_for_plots.rds'))[["SARS-CoV-2"]]
tr  <- d$tr; class(tr) <- 'phylo'
n   <- d$n                       # number of tips (3129)
psi <- d$psi[1:n]                # per-TIP log coalescent odds
pin <- d$pindex[1:n]             # per-TIP phylowave index
tt  <- d$node_times[1:n]         # tip times (decimal years)
tipclade <- d$tip_clades         # Nextstrain clade per tip

## ===========================================================================
## 2. Map Nextstrain clades -> major variant groups (Omicron sub-lineages split)
##    Minor VOIs (Epsilon/Eta/Iota/Kappa/Lambda/Mu) and XBB* have no PyR0
##    reference here and map to NA (excluded from the fitness comparison).
## ===========================================================================
clade2variant <- c(
  "19A"="Ancestral","19B"="Ancestral","20A"="Ancestral","20B"="Ancestral",
  "20C"="Ancestral","20D"="Ancestral","20E(EU1)"="Ancestral","20F"="Ancestral",
  "20G"="Ancestral","20I(AlphaV1)"="Alpha","20H(BetaV2)"="Beta",
  "20J(GammaV3)"="Gamma","21A(Delta)"="Delta","21I(Delta)"="Delta",
  "21J(Delta)"="Delta","21K(Omicron)"="Omicron BA.1","21L(Omicron)"="Omicron BA.2",
  "22C(Omicron)"="Omicron BA.2.12.1","22D(Omicron)"="Omicron BA.2.75",
  "22A(Omicron)"="Omicron BA.4","22B(Omicron)"="Omicron BA.5",
  "22E(Omicron)"="Omicron BQ.1")
tipvariant <- clade2variant[tipclade]

## ===========================================================================
## 3. PyR0 reference fitness: R/R_A per variant (matched base PANGO lineage)
##    Source: pyro-cov paper/strains.tsv @ commit 10bb7d5 ("9/19" run); see header.
## ===========================================================================
ref <- data.frame(
  variant = c("Ancestral","Alpha","Beta","Gamma","Delta","Omicron BA.1",
              "Omicron BA.2","Omicron BA.2.12.1","Omicron BA.2.75",
              "Omicron BA.4","Omicron BA.5","Omicron BQ.1"),
  pango   = c("B.1","B.1.1.7","B.1.351","P.1","B.1.617.2","BA.1","BA.2",
              "BA.2.12.1","BA.2.75","BA.4","BA.5","BQ.1"),
  RRA     = c(1.21011,1.63187,1.52862,1.77705,2.39934,6.03007,11.1389,
              12.582,20.5631,16.636,17.5307,19.096),
  stringsAsFactors = FALSE)

## ===========================================================================
## 4. Per-variant summaries: median psi, median/max pindex, time-window quantiles
## ===========================================================================
V <- data.frame(variant = ref$variant, stringsAsFactors = FALSE)
g <- function(f, x) sapply(V$variant, function(v) f(x[tipvariant == v], na.rm = TRUE))
V$median_psi    <- g(median, psi)
V$pindex_median <- g(median, pin)
V$pindex_max    <- g(max,    pin)
V$t_med         <- g(median, tt)
V$q005 <- sapply(V$variant, function(v) quantile(tt[tipvariant==v], 0.005, na.rm=TRUE, names=FALSE))
V$q995 <- sapply(V$variant, function(v) quantile(tt[tipvariant==v], 0.995, na.rm=TRUE, names=FALSE))
V <- merge(V, ref, by = "variant"); V$lnf <- log(V$RRA)
V <- V[order(V$t_med), ]

## ===========================================================================
## 5. LEVEL correlations (n = 12): statistic vs ln(R/R_A)
## ===========================================================================
rr <- function(x, y) sprintf("r=% .3f  rho=% .3f  p=% .3f", cor(x, y), cor(x, y, method = "spearman"), cor.test( x, y )$p.value)
cat(sprintf("\n## LEVEL vs ln(R/R_A)  (n=%d)\n", nrow(V)))
for (nm in c("median_psi", "pindex_median", "pindex_max"))
  cat(sprintf("  %-14s %s\n", nm, rr(V$lnf, V[[nm]])))

## ===========================================================================
## 6. PER-SWEEP selection coefficient s = R_i/R_{i-1} - 1 (dominant succession)
## ===========================================================================
chain <- c("Ancestral","Alpha","Delta","Omicron BA.1","Omicron BA.2",
           "Omicron BA.5","Omicron BQ.1")
C  <- V[match(chain, V$variant), ]
sw <- data.frame(transition = paste0(head(chain,-1), " -> ", tail(chain,-1)),
                 s = C$RRA[-1] / C$RRA[-nrow(C)] - 1, dpsi = diff(C$median_psi))
cat(sprintf("\n## PER-SWEEP  dpsi vs s  (n=%d)\n  %s\n", nrow(sw), rr(sw$s, sw$dpsi)))

sw$pindex_max <- V$pindex_max[ match(chain[-1], V$variant) ]
sw$pindex_median <- V$pindex_median[ match(chain[-1], V$variant) ]
cat(sprintf("\n## PER-SWEEP  pindex max vs s  (n=%d)\n  %s\n", nrow(sw), rr(sw$s, sw$pindex_max)))
cat(sprintf("\n## PER-SWEEP  pindex max vs s  (n=%d)\n  %s\n", nrow(sw), rr(sw$s, sw$pindex_median)))

## ===========================================================================
## 7. DE-TRENDING (both psi and ln(R/R_A) rise with variant age)
## ===========================================================================
## contemporaneous pairwise contrasts over co-circulating variant pairs
pairs <- t(combn(nrow(V), 2))
P <- pairs[apply(pairs, 1, function(ij)
       V$q005[ij[1]] <= V$q995[ij[2]] & V$q005[ij[2]] <= V$q995[ij[1]]), ]
ctr  <- function(z) c(z[P[,1]] - z[P[,2]], z[P[,2]] - z[P[,1]])   # both orientations
dlnf <- ctr(V$lnf)
contrast <- function(z) {
  dz <- ctr(z); obs <- cor(dz, dlnf)
  nul <- replicate(NPERM, { lp <- sample(V$lnf); cor(dz, ctr(lp)) })
  c(r = obs, rho = cor(dz, dlnf, method = "spearman"), p = mean(abs(nul) >= abs(obs)))
}
cat(sprintf("\n## CONTEMPORANEOUS contrasts (%d co-circulating pairs)\n", nrow(P)))
for (nm in c("median_psi", "pindex_median", "pindex_max")) {
  cp <- contrast(V[[nm]]); cat(sprintf("  %-14s r=% .3f  rho=% .3f  perm p=%.4f\n", nm, cp["r"], cp["rho"], cp["p"])) }
pc <- contrast(V$median_psi)                              # for panel annotation
plab <- ifelse(pc["p"] == 0, "< 2e-4", sprintf("%.4f", pc["p"]))
dpsi_c <- ctr(V$median_psi)

## ===========================================================================
## 8. FIGURE PANELS
## ===========================================================================
ab <- function(v) sub("Omicron ", "", v)              # short variant labels

## --- 8a. tree, coloured by psi ---
fdf <- data.frame(node = 1:d$M, theta = d$psi)
pl_tree <- ggtree(tr, mrsd = date_decimal(d$max_tip_time), size = 0.18) %<+% fdf + aes(color = theta) +
  scale_color_gradient2(low='blue', mid='lightblue', high='red', midpoint=0, name=expression(psi)) +
  theme_tree2() + ggtitle("SARS-CoV-2") +
  theme(legend.position="inside", legend.position.inside=c(0.06,0.9), legend.justification=c(0,1),
        legend.key.size=unit(0.3,"cm"), legend.title=element_text(size=9),
        legend.text=element_text(size=7), plot.title=element_text(size=11, face="bold"))

## --- 8b. time-series panels (coloured by the 8 most frequent clades) ---
top8 <- names(sort(table(tipclade), decreasing=TRUE))[1:8]
cl   <- tipclade; cl[!is.na(cl) & !(cl %in% top8)] <- NA_character_
tdf  <- data.frame(time=date_decimal(tt), psi=psi, pindex=pin, clade=cl)
tdf  <- tdf[!is.na(tdf$clade), ]
qlo  <- quantile(tt, .005, na.rm=TRUE); rng <- diff(range(tt, na.rm=TRUE))
xlo  <- if ((max(tt,na.rm=TRUE)-qlo) < 0.5*rng) min(tt,na.rm=TRUE)-0.02*rng else qlo-0.02*rng
xd   <- date_decimal(c(xlo, max(tt, na.rm=TRUE)))
cm   <- do.call(rbind, lapply(split(tdf, tdf$clade), function(c) data.frame(
          clade=c$clade[1], ym=mean(c$psi,na.rm=TRUE), xmin=min(c$time,na.rm=TRUE), xmax=max(c$time,na.rm=TRUE))))
pl_psi_t <- ggplot(tdf, aes(time, psi, color=clade)) + geom_point(size=.4, alpha=.6) +
  geom_segment(data=cm, aes(x=xmin, xend=xmax, y=ym, yend=ym, color=clade), linewidth=.6, inherit.aes=FALSE) +
  coord_cartesian(xlim=xd) + labs(x=NULL, y=expression(psi), title="coalescent odds vs time") +
  theme_minimal(base_size=9) + theme(legend.position="none", plot.title=element_text(size=10, face="bold"))
pl_pin_t <- ggplot(tdf, aes(time, pindex, color=clade)) + geom_point(size=.4, alpha=.6) +
  geom_smooth(method="loess", se=FALSE, linewidth=.6) + coord_cartesian(xlim=xd) +
  labs(x=NULL, y="pindex (LBI)", title="phylowave index vs time") +
  theme_minimal(base_size=9) + theme(legend.position="bottom", legend.title=element_blank(),
    legend.text=element_text(size=7), legend.key.size=unit(.3,"cm"), plot.title=element_text(size=10, face="bold")) +
  guides(color=guide_legend(nrow=2, override.aes=list(size=2, alpha=1)))

## --- 8c. fitness panels (no panel letters; add downstream) ---
## COD level vs fitness: median psi vs ln(R/R_A)
pl_level <- ggplot(data.frame(lnf=V$lnf, psi=V$median_psi, lab=ab(V$variant)), aes(lnf, psi)) +
  geom_smooth(method="lm", se=FALSE, color="tomato", linewidth=.8) + geom_point(color="steelblue", size=1.7) +
  geom_text(aes(label=lab), size=1.9, vjust=-.7, color="grey40") +
  annotate("text", Inf, -Inf, hjust=1.1, vjust=-.8, size=3, label=sprintf("r=%.2f", cor(V$lnf, V$median_psi))) +
  labs(x="ln(R / R_A)", y=expression("median "*psi), title="COD level vs fitness") +
  theme_minimal(base_size=9) + theme(plot.title=element_text(size=10, face="bold"))
## de-trended COD contrast: delta psi vs delta ln(R/R_A) over co-circulating pairs
pl_contrast <- ggplot(data.frame(dlnf, dpsi_c), aes(dlnf, dpsi_c)) +
  geom_point(color="steelblue", alpha=.5, size=1) +
  geom_smooth(method="lm", formula=y~x+0, se=FALSE, color="tomato", linewidth=.9) +
  geom_hline(yintercept=0, linetype=3, color="grey70") + geom_vline(xintercept=0, linetype=3, color="grey70") +
  annotate("text", -Inf, Inf, hjust=-.08, vjust=1.5, size=3, label=sprintf("r=%.2f, p %s", pc["r"], plab)) +
  labs(x=expression(Delta*" ln(R/R_A)  (co-circulating pair)"), y=expression(Delta*psi),
       title="COD contrast (de-trended)") +
  theme_minimal(base_size=9) + theme(plot.title=element_text(size=10, face="bold"))
## LBI level vs fitness: pindex max & median vs ln(R/R_A), two series
dA <- rbind(data.frame(lnf=V$lnf, y=V$pindex_median, series="median"),
            data.frame(lnf=V$lnf, y=V$pindex_max,    series="max"))
pl_lbi <- ggplot(dA, aes(lnf, y, color=series, shape=series)) + geom_point(size=1.7) +
  geom_smooth(method="lm", se=FALSE, linewidth=.8) +
  scale_color_manual(values=c(median="steelblue", max="darkorange")) +
  labs(x="ln(R / R_A)", y="pindex (LBI)", title="LBI level vs fitness") +
  theme_minimal(base_size=9) + theme(legend.position=c(.78,.9), legend.title=element_blank(),
    legend.text=element_text(size=7), legend.key.size=unit(.3,"cm"), plot.title=element_text(size=10, face="bold"))


## ===========================================================================
## 9. ASSEMBLE  (portrait, full page: tree | stacked time-series on top,
##    fitness row L->R = level, contrast, LBI across the bottom)
## ===========================================================================
ts   <- plot_grid(pl_psi_t, pl_pin_t, ncol = 1, rel_heights = c(1, 1.3))
top  <- plot_grid(pl_tree, ts, ncol = 2, rel_widths = c(1.2, 1.5))   # tree ~ 44% width
bot  <- plot_grid(pl_level, pl_contrast, pl_lbi, ncol = 3)
full <- plot_grid(top, bot, ncol = 1, rel_heights = c(2.05, 1))

outfile <- file.path(BASEDIR, 'fig_tree_psi_pindex_SARS-CoV-2_fitness_portrait_v2.pdf')
ggsave(outfile, full, width = 7.5, height = 9.5, limitsize = FALSE)
cat(sprintf("\nSaved: %s  (%d KB)\n", basename(outfile), round(file.size(outfile)/1024)))

## Optional: the three fitness panels on their own (uncomment to emit)
## ggsave(file.path(BASEDIR,'fig_cod_fitness_3panel.pdf'),
##        plot_grid(pl_level, pl_contrast, pl_lbi, ncol=3), width=13, height=4.6)


