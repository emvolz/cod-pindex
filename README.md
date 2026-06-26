# cod-pindex

Analysis comparing the **coalescent odds** statistic (ψ = log coalescent odds; the `cod` R package) with the **phylowave index** (`pindex`, an LBI-derived statistic), and relating both to an external per-variant fitness reference, using the SARS-CoV-2 (and H3N2 / *B. pertussis*) phylogenies from the phylowave study.

## AI usage 

First version of plotting code and methods summary (`cod_fitness_methods.md`) generated using Claude Opus 4.8 under.  Revised by Erik Volz <e.volz@imperial.ac.uk>. Erik Volz directed and conceived all aspects of the analysis. 

## Layout

- **`cod_fitness_figures.R`** — main script: self-contained SARS-CoV-2 ψ/pindex-vs-fitness analysis (level, per-sweep, and de-trended comparisons) plus the combined figure. Reads only `all_data_for_plots.rds`.
- `compare_cod_pindex.R`, `plot_comparison.R` — upstream: compute ψ and `pindex` from the raw trees and build `all_data_for_plots.rds` and the comparison figures (these need the raw data in `1_Data/` and `2_Functions/`).
- `cod_fitness_methods.md` — methods write-up with references and BibTeX.
- `*.pdf` — figures produced by the scripts; `*.csv` — produced per-variant summaries / merged tables.

Each script auto-detects the repo root as the directory it lives in, so the repo runs from any path or machine (no hard-coded paths).

## Data

- **Raw data (linked, kept in place):** `1_Data/` and `2_Functions/` are symlinks to a local checkout of the phylowave Zenodo release (Lefrancq et al. 2025). These absolute symlinks will not resolve on another machine — replace them with that dataset (the upstream scripts need it; the main figure script does not).
- **Cached / produced data (copied in, travel with the repo):** `all_data_for_plots.rds` (ψ + `pindex` for all pathogens — the only input the main script needs), `cod_pindex_results.rds`, and the `cod_*.csv` summaries.
- **PyR0 fitness reference:** `strains.tsv` — per-lineage relative reproduction numbers `R/R_A` from the pyro-cov repository (Obermeyer et al. 2022), commit `10bb7d5` ("9/19 run", 20 Sep 2022). These values are also hard-coded in `cod_fitness_figures.R`. See `cod_fitness_methods.md` for full provenance.

## Reproduce

```sh
Rscript cod_fitness_figures.R     # main analysis + combined figure (needs only all_data_for_plots.rds)
Rscript plot_comparison.R         # (optional) rebuild all_data_for_plots.rds from the raw trees in 1_Data/
```

Requires R with `cod`, `ape`, `ggtree`, `ggplot2`, `cowplot`, and the phylowave index code in `2_Functions/`.
