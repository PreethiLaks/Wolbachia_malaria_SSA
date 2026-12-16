# Mapping priority areas for _Wolbachia_-based malaria control across Sub-Saharan Africa

## Overview

This repository contains all R code and input data for the spatial analysis described in the paper. 

We develop a geospatial framework to map the eligibility of sub-Saharan African locations for _Wolbachia_-based malaria vector control across a demonstration trial and three programmatic use cases, covering five _Anopheles_ species.

## Repository contents

### R scripts

The /R folder contains six Shiny applications. Each app includes a Map tab, an Impact and Coverage tab, and a Sensitivity tab allowing users to explore how results change under different threshold assumptions.

* Demo_trial.R - Demonstration trial 1a: entomological feasibility
* Use_case_1.R - Use case 2: routine implementation
* Use_case_2.R - Use case 3: elimination support
* Use_case_3.R - Use case 4: prevention of An. stephensi re-emergence

### Data files

The /R/data folder contains all input raster files used in the analysis. See the Data sources section below for details of each file and its source.

## Data sources 

| File | Source | Description |
| --- | --- | --- |
| multispecies_abundance.tif | [Vector Atlas](https://vectoratlas.icipe.org/map) | Modelled human landing rate for three native species (An. arabiensis, An. coluzzii and An. gambiae) |
| An. stephensi.tif | [Sinka et al., and WHO threat map](https://www.pnas.org/doi/10.1073/pnas.2003976117) | _An. stephensi_  environmental suitability |
| PfPR_mean_2024.tif | [Malaria Atlas Project](https://malariaatlas.org/) | _P. falciparum_ parasite rate in children aged 2 to 10 years (PfPR2-10), 5 km |
| use_2025_mean.tif | [Tan et al.,](https://www.nature.com/articles/s41467-026-78456-2) | Proportion of the whole population sleeping under an ITN, 2025, 5 km |
| Incidence_2025.tif | [Malaria Atlas Project](https://malariaatlas.org/) | _P. falciparum_ clinical incidence, 2025, 5 km |
| Pop_2025.tif | [World Pop](https://hub.worldpop.org/geodata/listing?id=64) | Population count, 2025, 5 km |
| GHS_SMOD_2025.tif | [Global Human Settlement Layer](https://human-settlement.emergency.copernicus.eu/ghs_smod2023.php) | Urban/rural typology 2025 (1km) |
| gadm_ssa.gpkg | [GADMv4.1](https://gadm.org/) | Administrative boundaries (ADM0 and ADM1) cropped to sub-Saharan Africa |

## Analytical framework

Each pixel across sub-Saharan Africa is assigned a priority tier based on an additive scoring system. Each parameter is scored 1 (optimal) to 3 (suboptimal) and scores are summed to determine the final tier (Tier 1 = highest priority).

| Use case | Parameter scored | Tier 1 creiteria |
| --- | --- | --- |
| Demo Trial 1 | PfPR, ITN, Dominance | Low, Low, High |
| Use case 1 | PfPR, ITN, Dominance | High, High, Moderate |
| Use case 2 | PfPR, ITN, Dominance | Very low, High, Moderate |
| Use case 3 | PfPR, Stephensi occurence | Moderate, High |

Default scoring thresholds are described in Table 2 of the paper. All thresholds are adjustable within the Shiny applications.

## How to run

### Requirements

R version 4.3 or later. Install required packages:

` install.packages(c("terra", "sf", "shiny", "plotly", "ggplot2")) `

### Running the apps

setwd("path/to/Wolbachia_malaria_SSA")

## Interactive Shiny applications
| App | Description |
|---|---|
| Demo_trial_1a.R | [Demonstration trial 1a: Entomological feasibility](https://preethilaks.shinyapps.io/Demo_trial_1a/) | 
| Demo_trial_1b.R | [Demonstration trial 1b: Epidemiological evaluation](https://preethilaks.shinyapps.io/Demo_trial_1b/) |
| Use_case_2.R | [Use case 2: Routine implementation](https://preethilaks.shinyapps.io/Use_case_2/) |
| Use_case_3.R | [Use case 3: Elimination support](https://preethilaks.shinyapps.io/Use_case_3/) | 
| Use_case_4.R | [Use case 4: Prevention of re-emergence](https://preethilaks.shinyapps.io/Use_case_4/) |
