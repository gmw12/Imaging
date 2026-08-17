# Imaging

Matches MALDI imaging mass spectrometry features (Bruker/SCiLS) to peptide
identifications from a Spectronaut report, as a step toward a Shiny app for
imaging MS data.

## What it does

`imaging_v1.R` reads two inputs per run:

- **Image features** (`image_dt`) — a semicolon-separated CSV of features
  exported from SCiLS/Bruker (`m/z`, intensity, etc.).
- **Peptide IDs** (`id_dt`) — a tab-separated Spectronaut report, with
  per-sample intensity columns and modified peptide sequences
  (`EG.ModifiedSequence`).

It then:

1. Averages per-sample intensities in `id_dt` and computes the exact
   monoisotopic mass of each modified peptide sequence (residue masses +
   water + modification deltas).
2. Builds a peptide reference list, filtered to a minimum ID intensity and
   excluding Carbamidomethyl (C) peptides — imaging samples are not
   reduced/alkylated, so those peptides can't be present on tissue.
3. Generates candidate ion masses per peptide for the enabled adducts
   ([M+H]+, [M+Na]+, [M+K]+).
4. Filters image features to a minimum intensity, then matches each
   feature's `m/z` to candidate peptide ion masses within a configurable
   ppm tolerance.
5. Writes the labeled matches (one row per image feature × candidate
   peptide/adduct match, sorted by mass error) to a CSV.

## Running

Open `Imaging.Rproj` in RStudio, or run directly:

```r
Rscript imaging_v1.R
```

Requires `data.table` and `readxl`.

## Configuration

All run parameters live in the `# ---- CONFIG ----` block at the top of
`imaging_v1.R`:

| Variable | Purpose |
| --- | --- |
| `working_dir`, `image_file_name`, `id_file_name` | Input file locations (per-dataset, edit before each run) |
| `output_file_name` | Name of the output CSV written to `working_dir` |
| `mass_tol_ppm` | Matching tolerance between image `m/z` and candidate peptide ion mass |
| `min_intensity_id` | Minimum average intensity for a peptide ID to be considered |
| `min_intensity_image` | Minimum intensity for an image feature to be considered |
| `use_adduct_H` / `use_adduct_Na` / `use_adduct_K` | Toggle which adducts to search for |

There is no package manifest, test suite, or build tooling yet — this is
early-stage exploratory analysis code.
