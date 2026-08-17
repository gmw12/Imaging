# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project overview

This is an early-stage R/RStudio project (`Imaging.Rproj`) for processing imaging mass spectrometry (MS) data. The intent is to combine per-pixel/per-feature imaging data exported from Bruker instruments (timsTOF) with peptide/protein identification reports, as a step toward building a Shiny app (repo lives under `~/Shiny/`).

There is no package manifest (no `renv`, no `DESCRIPTION`), no test suite, and no build/lint tooling configured yet — this is greenfield exploratory analysis code.

## Running the code

Open `Imaging.Rproj` in RStudio (or run scripts with `Rscript`). Scripts assume `data.table` and `readxl` are installed:

```r
Rscript imagine_v1.R
```

Scripts currently reference absolute paths under `/mnt/RawData/Bruker/...` that are specific to the analysis machine — these will need to be updated per dataset/run rather than treated as fixed configuration.

## Architecture / data model

The core workflow (see `imagine_v1.R`) joins two data sources per run, both loaded with `data.table::fread`:

- **Image/feature data** (`image_dt`): a semicolon-separated CSV of imaging features exported from Bruker software (e.g. `*_features_*.csv`).
- **ID data** (`id_dt`): a tab-separated peptide/protein identification report (e.g. `*_Report.tsv`), keyed by search-engine run.

Each script defines a `working_dir` plus file names for these two inputs, builds full paths with `file.path()`, then reads both tables — the eventual goal is to link imaging features to their peptide identifications. When extending this, follow the existing pattern of a `# ---- CONFIG ----` / `# ---- READ ----` section split at the top of the script.

## Repo conventions

- `.gitignore` excludes RStudio/R session state (`.Rproj.user`, `.Rhistory`, `.RData`, `.Ruserdata`) — do not commit these.
- `Imaging.Rproj` sets 2-space indentation (`NumSpacesForTab: 2`, spaces not tabs) — match this in any R code you write.
