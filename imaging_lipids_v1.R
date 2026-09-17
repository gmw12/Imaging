library(data.table)
library(readxl)

# ---- CONFIG ----
working_dir <- "/mnt/RawData/11493/"

# Positive-mode run. For negative mode, swap both file names for their
# "*_neg_*" counterparts.
image_file_name <- "lipid_neg_result.csv"    # detected imaging features: m/z + CCS (no name/intensity)
id_file_name    <- "lipid_neg_091526.csv"    # lipid library: name/adduct/formula + predicted m/z + CCS

output_file_name <- "image_lipid_neg_matches_gw.csv"

image_path <- file.path(working_dir, image_file_name)
id_path <- file.path(working_dir, id_file_name)
output_path <- file.path(working_dir, output_file_name)

mass_tol_ppm    <- 10   # tolerance for matching image m/z to candidate lipid m/z
css_tol_percent <- 2    # tolerance (%) for matching image CCS to candidate lipid CCS


# ---- READ ----
image_dt <- fread(image_path, sep = ",")
id_dt <- fread(id_path, sep = ",")


# ---- WRANGLE: id_dt lipid library ----
# id_dt columns are NAME, PRECURSORMZ, PRECURSORTYPE, FORMULA, CCS, COMPOUNDCLASS, shorthand.
# PRECURSORMZ is already the ion m/z for the listed adduct (PRECURSORTYPE), and CCS is the
# predicted collision cross section for that ion — unlike the peptide library, no neutral-mass +
# adduct-mass calculation is needed here.
setnames(id_dt,
         c("NAME", "PRECURSORMZ", "PRECURSORTYPE", "FORMULA", "CCS", "COMPOUNDCLASS", "shorthand"),
         c("lipid_name", "lib_mz", "adduct", "formula", "lib_ccs", "lipid_class", "shorthand"))

# data.table non-equi joins overwrite a column's output value with the probe table's boundary
# value whenever that column is used in an inequality "on=" condition, rather than keeping x's
# true value (this is documented data.table behavior, not a bug, but easy to miss). candidate_mz/
# candidate_ccs below are scratch copies used only to drive the join; lib_mz/lib_ccs (never
# referenced in "on=") are the passenger columns that keep their real values through the join.
id_dt[, candidate_mz := lib_mz]
id_dt[, candidate_ccs := lib_ccs]


# ---- WRANGLE: image_dt feature match window ----
# image_dt columns (by position) are m/z, m/z interval width, 1/K0, 1/K0 interval width, CCS,
# CCS interval width. Renamed by position because the header has non-ASCII unit characters
# (Å², V·s/cm²). There is no intensity column in this export, so (unlike the peptide script)
# there is no intensity-based prefilter here — match windows are built from mass_tol_ppm and
# css_tol_percent instead of the file's own (fixed, instrument-default) interval columns.
setnames(image_dt, old = 1:6,
         new = c("mz", "mz_window", "inv_k0", "inv_k0_window", "ccs", "ccs_window"))
image_dt[, feature_id := .I]
image_dt[, mz_lo := mz * (1 - mass_tol_ppm / 1e6)]
image_dt[, mz_hi := mz * (1 + mass_tol_ppm / 1e6)]
image_dt[, ccs_lo := ccs * (1 - css_tol_percent / 100)]
image_dt[, ccs_hi := ccs * (1 + css_tol_percent / 100)]


# ---- MATCH: label image features with candidate lipids ----
# Left join keeps every image feature; a feature can match zero, one, or several library
# candidates within the m/z and CCS tolerance windows.
image_matches_dt <- id_dt[image_dt, on = .(candidate_mz >= mz_lo, candidate_mz <= mz_hi,
                                            candidate_ccs >= ccs_lo, candidate_ccs <= ccs_hi),
                           allow.cartesian = TRUE]
image_matches_dt[, c("candidate_mz", "candidate_mz.1", "candidate_ccs", "candidate_ccs.1") := NULL]
image_matches_dt[, mass_error_ppm := (lib_mz - mz) / mz * 1e6]
image_matches_dt[, ccs_error_percent := (lib_ccs - ccs) / ccs * 100]
image_matches_dt[, abs_mass_error_ppm := abs(mass_error_ppm)]
image_matches_dt[, abs_ccs_error_percent := abs(ccs_error_percent)]
setorder(image_matches_dt, feature_id, abs_mass_error_ppm, abs_ccs_error_percent, na.last = TRUE)


# ---- WRITE ----
fwrite(image_matches_dt, output_path)
