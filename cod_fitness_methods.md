# Methods — comparison of coalescent odds and the phylowave index against variant fitness (SARS-CoV-2)

## Data

We used the global, time-scaled SARS-CoV-2 phylogeny (n = 3,129 tips, sampled 2020–2023) and its Nextstrain clade annotations from the phylowave study [@lefrancq2025]. Tip dates were taken as decimal years.

## Coalescent odds (ψ) and the phylowave index

For every node of the tree we estimated the **log coalescent odds** ψ (with the coalescent odds being ρ = exp(ψ)) using the `cod` R package [@cod], run under default settings: the weighted-least-squares estimator with the single smoothing (precision) hyperparameter selected automatically by time-ordered cross-validation. No manual tuning was required.

For the same tree we computed the **phylowave index** (`pindex`) using the index code released with the phylowave study [@lefrancq2025], with the published SARS-CoV-2 hyperparameters (genome length 29,903 bp; clock rate 8.1 × 10⁻⁴ substitutions·site⁻¹·year⁻¹; kernel timescale 0.15 years; time window 15 days). The phylowave index is a calibrated variant of the local branching index [@neher2014].

## Variant grouping

Nextstrain clades were collapsed into major lineages, keeping the Omicron sub-lineages separate, giving twelve variant groups with a matched fitness reference: Ancestral (B.1), Alpha, Beta, Gamma, Delta, and Omicron BA.1, BA.2, BA.2.12.1, BA.2.75, BA.4, BA.5 and BQ.1 [@hadfield2018]. For each variant we summarised its tips by the **median ψ** and by the **median and maximum** phylowave index.

## Reference fitness

As an external fitness reference we used the **relative reproduction number** R/R_A — each lineage's reproduction number relative to the ancestral lineage A — estimated by the PyR0 hierarchical multinomial-logistic model [@obermeyer2022]. We took the per-lineage values from the model's lineage table `paper/strains.tsv` in the pyro-cov repository [@pyrocov], at commit `10bb7d5` (the "9/19 run" of 20 September 2022, whose lineages span birthdays to August 2022). This run is substantially later than, and not identical to, the analysis in the published *Science* report [@obermeyer2022] or the archived v0.2.1 release; we therefore cite the specific data file and commit rather than the paper's tables. Each variant group was matched to the R/R_A of its base PANGO lineage (e.g. B.1.1.7 for Alpha, B.1.617.2 for Delta, BA.5 for Omicron BA.5); the matched values and their 95% credible intervals are listed in Supplementary Table&nbsp;Sx. Because R_A cancels in a ratio, R_i / R_{i−1} = (R/R_A)_i / (R/R_A)_{i−1}.

Two derived quantities were used:

- **Level fitness**: ln(R/R_A). The log scale matches ψ, which is itself a log-odds.
- **Per-sweep selection coefficient**: along the dominant global succession (Ancestral → Alpha → Delta → BA.1 → BA.2 → BA.5 → BQ.1), the coefficient of each sweep is `s = R_i / R_{i−1} − 1`, the relative fitness of the incoming variant over the one it replaced.

## Statistical comparison

**Level.** Pearson and Spearman correlations of median ψ, and of the median and maximum phylowave index, with ln(R/R_A) across the twelve variants (n = 12).

**Per-sweep.** The change in median ψ between successive dominant variants, Δψ, against the per-sweep selection coefficient s, across the six transitions of the succession (n = 6).

**De-trending.** Because both ψ and ln(R/R_A) increase monotonically with a variant's age, a raw level correlation is inflated by their shared time trend. We therefore computed *contemporaneous pairwise contrasts*: Each variant's circulation window was defined as the [0.5%, 99.5%] quantile interval of its tip times, which trims straggler outliers; two variants were taken to co-circulate when their windows overlap. For every co-circulating pair we formed the contrasts Δψ (and Δ phylowave index) against Δ ln(R/R_A), using both orientations of each pair, and quantified the association by correlation through the origin (29 co-circulating pairs). Significance was assessed by permuting the fitness labels across variants (5,000 permutations); the permutation null preserves the (non-independent) pair structure.

## Software

Analyses used R with the `cod` [@cod], `ape` [@paradis2019], `ggtree` [@yu2017], `ggplot2` [@wickham2016] and `cowplot` packages, together with the phylowave index code [@lefrancq2025]. The analysis and figure are reproduced by `cod_fitness_figures.R`.

## Figure

The combined figure shows the time-scaled tree coloured by ψ; ψ and the phylowave index against sampling time; and three fitness panels — median ψ versus ln(R/R_A) (COD level), the de-trended contemporaneous Δψ contrast, and the maximum/median phylowave index versus ln(R/R_A) (LBI level).

---

## References

1. Lefrancq N, Duret L, Bouchez V, Brisse S, Parkhill J, Salje H. **Learning the fitness dynamics of pathogens from phylogenies.** *Nature.* 2025;637(8046):683–690. doi:10.1038/s41586-024-08309-9
2. Neher RA, Russell CA, Shraiman BI. **Predicting evolution from the shape of genealogical trees.** *eLife.* 2014;3:e03568. doi:10.7554/eLife.03568
3. Obermeyer F, Jankowiak M, Barkas N, Schaffner SF, Pyle JD, Yurkovetskiy L, Bosso M, Park DJ, Babadi M, MacInnis BL, Luban J, Sabeti PC, Lemieux JE. **Analysis of 6.4 million SARS-CoV-2 genomes identifies mutations associated with fitness.** *Science.* 2022;376(6599):1327–1332. doi:10.1126/science.abm1208
4. Obermeyer F, Barkas N, Jankowiak M, Lemieux JE, Roemer C. **pyro-cov: PyR0 SARS-CoV-2 lineage fitness estimates.** GitHub repository, file `paper/strains.tsv`, commit `10bb7d5` ("9/19 run", 20 September 2022); archived release v0.2.1 at doi:10.5281/zenodo.6399987. Accessed June 2026. https://github.com/broadinstitute/pyro-cov
5. Volz E. **cod: Inference of Coalescent Odds in Phylogenetic Trees.** R package version 0.8.1; 2025. https://github.com/emvolz/cod
6. Hadfield J, Megill C, Bell SM, Huddleston J, Potter B, Callender C, Sagulenko P, Bedford T, Neher RA. **Nextstrain: real-time tracking of pathogen evolution.** *Bioinformatics.* 2018;34(23):4121–4123. doi:10.1093/bioinformatics/bty407
7. Paradis E, Schliep K. **ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R.** *Bioinformatics.* 2019;35(3):526–528. doi:10.1093/bioinformatics/bty633
8. Yu G, Smith DK, Zhu H, Guan Y, Lam TT-Y. **ggtree: an R package for visualization and annotation of phylogenetic trees with their covariates and other associated data.** *Methods in Ecology and Evolution.* 2017;8(1):28–36. doi:10.1111/2041-210X.12628
9. Wickham H. **ggplot2: Elegant Graphics for Data Analysis.** Springer-Verlag New York; 2016. doi:10.1007/978-3-319-24277-4

## BibTeX

```bibtex
@article{lefrancq2025,
  author  = {Lefrancq, N. and Duret, L. and Bouchez, V. and Brisse, S. and Parkhill, J. and Salje, H.},
  title   = {Learning the fitness dynamics of pathogens from phylogenies},
  journal = {Nature},
  year    = {2025},
  volume  = {637},
  number  = {8046},
  pages   = {683--690},
  doi     = {10.1038/s41586-024-08309-9}
}

@article{neher2014,
  author  = {Neher, R. A. and Russell, C. A. and Shraiman, B. I.},
  title   = {Predicting evolution from the shape of genealogical trees},
  journal = {eLife},
  year    = {2014},
  volume  = {3},
  pages   = {e03568},
  doi     = {10.7554/eLife.03568}
}

@article{obermeyer2022,
  author  = {Obermeyer, F. and Jankowiak, M. and Barkas, N. and Schaffner, S. F. and Pyle, J. D. and Yurkovetskiy, L. and Bosso, M. and Park, D. J. and Babadi, M. and MacInnis, B. L. and Luban, J. and Sabeti, P. C. and Lemieux, J. E.},
  title   = {Analysis of 6.4 million {SARS-CoV-2} genomes identifies mutations associated with fitness},
  journal = {Science},
  year    = {2022},
  volume  = {376},
  number  = {6599},
  pages   = {1327--1332},
  doi     = {10.1126/science.abm1208}
}

@misc{pyrocov,
  author       = {Obermeyer, F. and Barkas, N. and Jankowiak, M. and Lemieux, J. E. and Roemer, C.},
  title        = {{pyro-cov}: {PyR0} {SARS-CoV-2} lineage fitness estimates},
  year         = {2022},
  howpublished = {\url{https://github.com/broadinstitute/pyro-cov}},
  note         = {Lineage table \texttt{paper/strains.tsv}, commit 10bb7d5 (``9/19 run'', 20 Sep 2022); archived release v0.2.1 at \url{https://doi.org/10.5281/zenodo.6399987}; accessed June 2026}
}

@misc{cod,
  author       = {Volz, E. M.},
  title        = {{cod}: Inference of Coalescent Odds in Phylogenetic Trees},
  year         = {2025},
  note         = {R package version 0.8.1},
  howpublished = {\url{https://github.com/emvolz/cod}}
}

@article{hadfield2018,
  author  = {Hadfield, J. and Megill, C. and Bell, S. M. and Huddleston, J. and Potter, B. and Callender, C. and Sagulenko, P. and Bedford, T. and Neher, R. A.},
  title   = {Nextstrain: real-time tracking of pathogen evolution},
  journal = {Bioinformatics},
  year    = {2018},
  volume  = {34},
  number  = {23},
  pages   = {4121--4123},
  doi     = {10.1093/bioinformatics/bty407}
}

@article{paradis2019,
  author  = {Paradis, E. and Schliep, K.},
  title   = {ape 5.0: an environment for modern phylogenetics and evolutionary analyses in {R}},
  journal = {Bioinformatics},
  year    = {2019},
  volume  = {35},
  number  = {3},
  pages   = {526--528},
  doi     = {10.1093/bioinformatics/bty633}
}

@article{yu2017,
  author  = {Yu, G. and Smith, D. K. and Zhu, H. and Guan, Y. and Lam, T. T.-Y.},
  title   = {ggtree: an {R} package for visualization and annotation of phylogenetic trees with their covariates and other associated data},
  journal = {Methods in Ecology and Evolution},
  year    = {2017},
  volume  = {8},
  number  = {1},
  pages   = {28--36},
  doi     = {10.1111/2041-210X.12628}
}

@book{wickham2016,
  author    = {Wickham, H.},
  title     = {ggplot2: Elegant Graphics for Data Analysis},
  publisher = {Springer-Verlag New York},
  year      = {2016},
  doi       = {10.1007/978-3-319-24277-4}
}
```
