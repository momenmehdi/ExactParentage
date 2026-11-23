# Pairwise-Exact: code for the manuscript

Compares **CERVUS**, **Pairwise** and **Pairwise-Exact** (R re-implementations of CERVUS and
Pairwise; Pairwise-Exact as described in the manuscript).

## Folder

| Path | What it is |
| --- | --- |
| `R/core.R` | genotype probabilities, LOD per locus, exact convolution of LOD distributions |
| `R/exact_assign.R` | Pairwise-Exact: relatedness classes, mixture EM, posteriors, Bayesian FDR |
| `R/error_em.R` | EM for locus error rates and wrong-sire rate (pairs, trios); Pairwise heuristic |
| `R/comparators.R` | Pairwise (2025) and CERVUS-style re-implementations |
| `R/simpop.R` | simulated breeding population, marker panels, genotyping error |
| `R/plink_io.R`, `R/pipeline.R` | HS mouse data: PLINK reading, SNP selection, masked-trio batches |
| `run_pool_marker_sim.R` | **Simulation experiment 2**: 15-480 candidate sires x STR 6/10/15/20, SNP 48/96/192 x dam typed/untyped (84 scenarios x 3 replicates x 100 offspring) |
| `make_pool_marker_figures.R` | figures for experiment 2 (8 x 4 in PDF, bold text) |
| `run_parentage.R` | **HS mouse trios**: number of SNPs, extra missing data, parents in pool |
| `results_pool_marker/` | results of experiment 2 used in the manuscript (raw counts and summary) |
| `figures/` | `sim_fa_vs_loci.pdf`, `sim_fa_vs_pool.pdf`, `sim_power_vs_pool.pdf` |

## Run

Set the working directory to this folder, then:

```r
# Simulation experiment 2 (about 50 min on 2 cores; ~15 min on an 8-core iMac).
# Resumable: finished replicates are kept in results_pool_marker/raw/.
# Set QUICK <- TRUE at the top for a 2-minute check.
source("run_pool_marker_sim.R")
source("make_pool_marker_figures.R")

# HS mouse trios (about 70 min on 8 cores). data_dir in the SETTINGS block points to
# Parent_Assignemnt/HSmice/1_QTL_data. Set quick_test = FALSE for the full run.
source("run_parentage.R")
```

Packages: `ggplot2`, `dplyr`, `scales` (figures); `parallel` (base R). `genio` optional for the mouse data.

## Notes

- Experiment 2 delete `results_pool_marker/raw/` before rerunning with changed settings,
  otherwise finished replicates are reused.
- The simulation scripts of experiment 1 (24 scenarios, ablations, PIT validation) were written
  in an earlier session and are not in this folder; the method code they used is the same `R/` code.
- CERVUS and Pairwise are R re-implementations, not the original programs.
