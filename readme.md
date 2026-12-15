MSE for ple.27.7e – comparison of full and shortcut MSE
================

## Introduction

This branch
[`shortcut`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/tree/shortcut/)
of the repository contains the data and code for a comparison of a full
and shortcut MSE. The results of this analysis are published in:

> Fischer, S. H., de Moor, C. L., Pace, M. C., Kell, L. T., Bergès, B.
> J. P. and De Oliveira, J. A. A. (2027). Shortcut management strategy
> evaluation: a shortcut to efficiency or a shortfall in reliability?
> Fish and Fisheries. <https://doi.org/10.1111/faf.70139>

The analysis is based on a stock-specific MSE for the ICES category 3
data-limited stock

- plaice (*Pleuronectes platessa*) in Division 7.e (western English
  Channel)

which was originally developed as part of the ICES WKBPLAICE 2024
benchmark.

The management strategy is the standard ICES category 1 data-rich with
the ICES MSY rule, based on conducting an age-structured stock
assessment (SAM, or an emulator in the shortcut) and a short-term
forecast.

The branch
[`paper`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/tree/paper)
of this repository contains the code for the publication:

> Fischer, S. H. (2026). Empirical management strategies can simplify
> fisheries management in ICES. ICES Journal of Marine Science 83(7):
> 14pp. <https://doi.org/10.1093/icesjms/fsag129>

The MSE framework and code is based on this publication:

> Fischer, S. H., De Oliveira, J. A. A., Mumford, J. D., and Kell, L. T.
> (2023). Risk equivalence in data-limited and data-rich fisheries
> management: an example based on the ICES advice framework. Fish and
> Fisheries 24(2): 231-247. <https://doi.org/10.1111/faf.12722>

which included ple.27.7e as a case study. The original code for the
above publication is available from
[`shfischer/MSE_risk_comparison`](https://github.com/shfischer/MSE_risk_comparison).

The operating models (OMs) are created using the SAM
[`stockassessment`](https://github.com/fishfollower/SAM/) R package and
follow the principles developed during the ICES Workshop on North Sea
stocks management strategy evaluation
([WKNSMSE](https://doi.org/10.17895/ices.pub.5090)).

The simulation is based on the Fisheries Library in R
([FLR](http://www.flr-project.org/)) and its
[`mse`](https://github.com/flr/mse) package.

For exact reproducibility, R packages versions are recorded with
[renv](https://rstudio.github.io/renv/) in a
[renv.lock](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/paper/renv.lock)
file.

## Repository structure

- `funs_*`: Function libraries, defining the functions used in the other
  scripts

  - [`funs.R`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/funs.R):
    generic function library, including definition of data-limited
    management procedures (MPs)

  - [`funs_analysis.R`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/funs_analysis.R):
    for analysis of results

  - [`funs_GA.R`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/funs_GA.R):
    functions used in the optimisation with the genetic algorithm (GA,
    not used in the shortcut vs full comparison)

  - [`funs_OM.R`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/funs_OM.R):
    functions for generating the operating models

  - [`funs_WKNSMSE.R`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/funs_WKNSMSE.R):
    functions required for the ICES MSY rule (full) and the shortcut
    emulator

- `OM_*`: Scripts for operating models (OMs, including alternative OMs)

  - [`OM_ple.27.7e.R`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/OM_ple.27.7e.R)
    create the OMs for plaice

  - [`OM_MSY.R`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/OM_MSY.R):
    script for estimating MSY reference points

  - [`OM_shortcut.R`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/OM_shortcut.R):
    preparation for the shortcut MSE

- `MP_*`: Script for running and analysing the MSE

  - [`MP_analysis_shortcut.R`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/MP_analysis.R):
    script for analysing shortcut MSE results (summarising, exporting,
    visualisation, …)

  - [`MP_run.R`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/MP_run.R):
    script for running any MP in the MSE and optimising MPs

  - `MP_*.pbs`: job submission scripts, used for running MP_run.R on a
    high-performance computing cluster

  - \[`MP_run_local.R`\]((<https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/MP_run_local.R>):
    Script for running some MPs locally (e.g. optimised solutions)

[`input/`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/tree/shortcut/input):
This directory contains all files required for generating the OMs
(`OM_*.R`)

- [`input/ple.27.7e/preparation/`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/tree/shortcut/input/ple.27.7e/preparation):
  data required to set up plaice OMs

- [`input/ple.27.7e/baseline/1000_100/`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/tree/shortcut/input/ple.27.7e/baseline/1000_100/):
  example OM input files for baseline OM

- [`input/OM_refpts.csv`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/input/OM_refpts.csv):
  summarised OM reference points

- [`input/OM_refpts_Blim.csv`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/input/OM_refpts_Blim.csv):
  alternative calculations for Blim

[`output/`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/tree/shortcut/output):
This directory contains some summarised results

- [`output/paper/`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/tree/shortcut/output):
  This directory contains some summarised results for the full MSE

- [`output/paper/`](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/tree/shortcut/output):
  This directory contains some summarised results for the shortcut MSE
  and comparison to the full MSE, including tables and figures

## R, R packages and version info

The MSE simulations were run with R:

``` r
> sessionInfo()
R version 4.4.0 (2024-04-24 ucrt)
Platform: x86_64-w64-mingw32/x64
Running under: Windows 10 x64 (build 19045)
```

The package versions and their dependencies are recorded with the R
package [renv](https://rstudio.github.io/renv/) and stored in the file
[renv.lock](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/shortcut/renv.lock).
The exact package version can be restored by cloning this repository,
navigating into this folder in R (or setting up a project), installing
the renv package

``` r
install.packages("renv")
```

and calling

``` r
renv::restore()
```

See [renv](https://rstudio.github.io/renv/) and the package
documentation for details.

The framework is based on the Fisheries Library in R (FLR) framework and
uses the [FLR packages](https://flr-project.org/)
[`FLCore`,](https://github.com/flr/FLCore)
[`FLasher`](https://github.com/flr/FLasher),
[`FLBRP`](https://github.com/flr/FLBRP),
[`FLAssess`](https://github.com/flr/FLAssess),
[`ggplotFL`](https://github.com/flr/ggplotFL),
[`mse`](https://github.com/flr/mse), and
[`FLfse`](https://github.com/shfischer/FLfse). See
[renv.lock](https://github.com/shfischer/WKBPLAICE2024_ple.27.7e_MSE/blob/paper/renv.lock)
for version details and sources.

Also, the R package
[`stockassessment`](https://github.com/fishfollower/SAM)is used.
