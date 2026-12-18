# Proteomics–lipidomics analysis

## System requirements

Tested on Windows x64 (build 26200), R 4.3.1, Intel Core i7-12700 and 64 GB RAM. No specialized hardware is required for the demo.

| R package | Tested version |
|---|---|
| lme4 | 1.1-35.5 |
| limma | 3.58.1 |
| MEGENA | 1.6 |
| igraph | 2.0.3 |
| KDA | 0.2.2 |
| WGCNA | 1.73 |
| Hmisc | 5.2-0 |

See `sessionInfo.txt` for the full R environment.

## Installation

```r
install.packages(c("lme4", "igraph", "WGCNA", "Hmisc", "BiocManager", "remotes"))
BiocManager::install("limma", ask = FALSE, update = FALSE)
remotes::install_github("songw01/MEGENA@8f4f98e4d46fe79dedfe8efa3d0b0dc4859f5e32", upgrade = "never")
```

KDA 0.2.2 is installed from the source package available in [mnml-public](https://github.com/mw201608/mnml-public/tree/master/pkgs).

```r
kda_tar <- file.path(tempdir(), "KDA_0.2.2.tar.gz")
download.file("https://raw.githubusercontent.com/mw201608/mnml-public/master/pkgs/KDA_0.2.2.tar.gz",
              kda_tar, mode = "wb")
install.packages(kda_tar, repos = NULL, type = "source")
```

Estimated installation time: approximately 10 minutes on the tested Windows computer. The package versions installed by these commands may differ from the tested versions listed above.

## Demo

The `demo_data/` directory contains synthetic data for 120 samples, 120 proteins, 60 lipids and three lipid module eigengenes. To regenerate the inputs, run `source("generate_demo_data.R")`.This demo dataset is for demo testing the codes only, not the actual lipidomics or proteomics matrix.

From the `Proteomics-code` directory, run:

```r
dir.create("demo_run", showWarnings = FALSE)
file.copy(list.files("demo_data", full.names = TRUE), "demo_run", overwrite = TRUE)
Sys.setenv(PROTEOMICS_DEMO = "1")
setwd("demo_run")
source("../Proteomics-code.R")
setwd("..")
Sys.unsetenv("PROTEOMICS_DEMO")
```

Demo runtime: approximately 10 seconds (single CPU core).

## Expected output

| File | Result in the tested demo |
|---|---|
| MEG.adj.meta.Rdata | Adjusted protein matrix (120 × 120) |
| DEP.limma.rds | 13 differential abundance contrasts |
| MEGENA_output.RData | Protein network and seven modules |
| kda_demo.rds | Three key drivers in module c2_2 |
| all_modules_MEs.rds | Protein module eigengenes (120 × 7) |
| cor_analysis_results.rds | Four categories of cross-omics correlations |

## Instructions for use

Place `Proteomics-code.R` and the following files in the working directory:

- `Norm.data.meta.Rdata`: normalized protein abundance matrix (`MEG.data`) and sample metadata (`MEG.meta`).
- `lipidData.csv`: lipid abundance matrix.
- `lipidME.csv`: precomputed lipid module eigengenes.

Matrices contain samples in rows and features in columns. Sample identifiers must match across inputs. Metadata must contain `Mayo.ID`, `Diagnosis` (AD/Normal), `Group` (E2/E3/E4), `Sex` (F/M), `Age`, `new.PMI` and `Final_Braak`.

```r
Sys.unsetenv("PROTEOMICS_DEMO")
source("Proteomics-code.R")
```

The study analysis uses 20 CPU cores and targets module c1_400 for KDA. For other datasets, change the target module as appropriate.

The original study data are confidential and are not included. Synthetic data are provided for demonstration only.

## License

MIT License (see the repository root). Third-party packages retain their respective licenses.
