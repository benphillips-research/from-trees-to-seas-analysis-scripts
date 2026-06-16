# From Trees to Seas: analysis scripts

This repository contains the R scripts used to support the analyses in *From Trees to Seas: A spatial analysis of woodland cover, ecological condition and biodiversity across the estuaries of Great Britain*.

The report was prepared by Dr Benjamin Phillips and Dr Emily Duncan of Apex Science and Conservation LLP for the Woodland Trust. The study examined relationships between woodland cover, ecological condition and biodiversity across estuary catchments in Great Britain and England.

The scripts are provided to support transparency, interpretation and future follow-up research. They reflect the project workflow used during the analysis and have not been converted into a fully packaged or general-purpose reproducible workflow. Users may need to update local file paths, install required R packages, and obtain source datasets from the providers listed in the report.

The main processed spatial datasets produced for the study are provided alongside the report as GeoPackages.

## Suggested citation

Phillips, B. & Duncan, E. (2026). *From Trees to Seas: A spatial analysis of woodland cover, ecological condition and biodiversity across the estuaries of Great Britain*. Apex Science and Conservation LLP for the Woodland Trust.

## Repository structure

```text
scripts/
  00_supporting_data_preparation/   Optional scripts for harmonising source GIS datasets
  01_wfd_ecological_condition/      WFD ecological condition data preparation, figures and analysis
  02_biodiversity/                  Biodiversity data preparation, figures and analysis
  03_case_studies/                  Case-study data preparation, figures, maps and tables
```

Generated outputs are not intended to be stored in the repository. The `.gitignore` excludes common output folders, reports, figures, caches, R history files and large spatial data products.

## Suggested run order

### Optional supporting data preparation

These scripts prepare harmonised source layers used by the main workflows. They are included for transparency, but may not need to be re-run if the prepared source layers already exist.

1. `scripts/00_supporting_data_preparation/create_wfd_gb.R`
   Harmonises WFD transitional/coastal waterbody classification data for England, Wales and Scotland.
2. `scripts/00_supporting_data_preparation/create_ancientwoodland_gb.R`
   Harmonises ancient woodland inventory layers for England, Scotland and Wales into a Great Britain layer.
3. `scripts/00_supporting_data_preparation/create_ukseamap_raster.R`
   Converts the UKSeaMap predictive habitat map to GeoPackage/raster outputs used as marine habitat covariates.

### WFD ecological condition workflow

1. `scripts/01_wfd_ecological_condition/01_wfd_prepare_catchment_variables.R`
   Prepares catchment-scale raster variables and summaries used in the ecological condition analysis.
2. `scripts/01_wfd_ecological_condition/02_wfd_attach_landcover_variables.R`
   Attaches land-cover and woodland variables to WFD estuary waterbodies.
3. `scripts/01_wfd_ecological_condition/03_wfd_visualisation.R`
   Creates maps and summary figures for the WFD ecological condition analysis.
4. `scripts/01_wfd_ecological_condition/04_wfd_analysis.R`
   Runs the WFD ecological condition models and variable-importance analyses.

### Biodiversity workflow

1. `scripts/02_biodiversity/01_biodiversity_prepare_records.R`
   Prepares estuary biodiversity records and sample metadata for plankton, benthic invertebrates and fish.
2. `scripts/02_biodiversity/02_biodiversity_prepare_fish_traits.R`
   Adds fish trait/group classifications used for fish biodiversity response variables.
3. `scripts/02_biodiversity/03_biodiversity_prepare_covariates.R`
   Prepares spatial covariate rasters/layers for the biodiversity analysis.
4. `scripts/02_biodiversity/04_biodiversity_attach_covariates.R`
   Attaches spatial covariates to plankton, benthic invertebrate and fish sample metadata.
5. `scripts/02_biodiversity/05_biodiversity_visualisation.R`
   Creates maps and exploratory figures for the biodiversity analyses.
6. `scripts/02_biodiversity/06_biodiversity_analysis.R`
   Runs the biodiversity GAM analyses for plankton, benthic invertebrates and fish.

### Case-study workflow

1. `scripts/03_case_studies/01_case_studies_prepare_data.R`
   Combines WFD and biodiversity outputs for the Dart, Fowey, Helford and related case-study analyses.
2. `scripts/03_case_studies/02_case_studies_visualisation.R`
   Creates summary visualisations for the selected case-study estuaries.
3. `scripts/03_case_studies/03_case_studies_maps_and_tables.R`
   Creates detailed case-study maps, tables and template outputs for selected estuaries.

## Data and generated outputs

Large source datasets, intermediate files and generated spatial outputs are not included in this repository.

The main processed spatial datasets produced for the study are provided alongside the report as GeoPackages. Third-party source datasets should be obtained from the original providers listed in the report.

The scripts create reports, figures, model outputs and spatial products in local output folders depending on the path settings in each script. These generated outputs are not version-controlled here.

## Paths and source data

The scripts use local path settings near the start of each file, for example paths to the project GIS directory and output directory. These paths should be checked and updated before running the scripts on a different machine.

The repository does not include third-party source datasets. Users should obtain required source datasets from the original providers listed in the report, and then update the path settings in the relevant scripts.

## R packages

The workflow uses a mixture of spatial, modelling and plotting packages. Depending on which scripts are run, required packages may include:

```text
blockCV, cowplot, dials, dplyr, eunis.habitats, fs, future.apply, ggplot2, ggspatial,
ggtext, glmnet, gratia, janitor, lubridate, lwgeom, maptiles, mgcv,
openxlsx, parsnip, patchwork, purrr, readr, readxl, recipes, rfishbase,
rnaturalearth, rsample, scales, sf, stringr, terra, tibble, tidyr,
tidyverse, tune, units, workflows, yardstick
```

Package requirements differ by script. If a script fails because a package is missing, install that package and re-run the script.

## Notes on reproducibility

These scripts are shared to make the analytical workflow more transparent. They are not a turn-key reproducibility archive: some paths, source data locations and computing settings are machine-specific, and large intermediate spatial outputs are not version-controlled here.

The analytical logic of the uploaded scripts has been preserved. Repository preparation focused on file naming, folder structure, script headers, documentation and small consistency fixes needed for the final workflow.

The scripts and repository documentation were lightly cleaned and prepared with AI assistance from the authors’ working scripts. This preparation was intended to improve readability and transparency, but it does not constitute an independent code review, full reproducibility audit or re-analysis. Users should therefore treat the scripts as project analysis code and check paths, source data and settings before reuse.

## Contact

For questions about the analysis or potential follow-up work, please contact the report authors.
