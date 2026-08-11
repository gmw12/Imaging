library(data.table)
library(readxl)

# ---- CONFIG ----
working_dir <- "/mnt/RawData/Bruker/brain_pep_timsoff_700-3200_080726/"

image_file_name   <- "brain_pep_features_081126.csv"
id_file_name   <- "20260811_101229_11452_Shonai_080726_Report.tsv"

output_file_name <- "image_matches.csv"

image_path <- file.path(working_dir, image_file_name)
id_path <- file.path(working_dir, id_file_name)
output_path <- file.path(working_dir, output_file_name)

mass_tol_ppm         <- 5    # tolerance for matching image m/z to candidate peptide m/z
min_intensity_id     <- 10000  # minimum id_dt avg_intensity for a peptide to be considered
min_intensity_image  <- 10   # minimum image_dt Intensity [Regions] for a feature to be considered

use_adduct_H  <- TRUE   # search for [M+H]+
use_adduct_Na <- FALSE   # search for [M+Na]+
use_adduct_K  <- FALSE   # search for [M+K]+


# ---- READ ----
image_dt <- fread(image_path, sep = ";")
id_dt <- fread(id_path, sep = "\t")


# ---- WRANGLE: id_dt ----
# id_dt = 6 info columns followed by per-sample intensity columns.
n_info_cols <- 6

info_cols <- names(id_dt)[1:n_info_cols]
intensity_cols <- setdiff(names(id_dt), info_cols)

id_dt[, avg_intensity := rowMeans(.SD, na.rm = TRUE), .SDcols = intensity_cols]
id_dt[, (intensity_cols) := NULL]


# ---- WRANGLE: id_dt exact mass ----
# EG.ModifiedSequence is Spectronaut-style, e.g. "_[Acetyl (Protein N-term)]AC[Carbamidomethyl (C)]DEFGHIK_".
# Monoisotopic residue masses (Unimod).
aa_mono_mass <- c(
  G = 57.02146, A = 71.03711, S = 87.03203, P = 97.05276, V = 99.06841,
  T = 101.04768, C = 103.00919, L = 113.08406, I = 113.08406, N = 114.04293,
  D = 115.02694, Q = 128.05858, K = 128.09496, E = 129.04259, M = 131.04049,
  H = 137.05891, F = 147.06841, R = 156.10111, Y = 163.06333, W = 186.07931
)
water_mass <- 18.010565

# Monoisotopic modification delta masses (Unimod), keyed by the bracketed name
# used in EG.ModifiedSequence. Extend this table if new modifications appear.
mod_mass <- c(
  "Carbamidomethyl (C)"     = 57.021464,
  "Oxidation (M)"           = 15.994915,
  "Acetyl (Protein N-term)" = 42.010565
)

calc_peptide_mass <- function(modseq) {
  seq <- sub("^_", "", sub("_$", "", modseq))
  mods <- regmatches(seq, gregexpr("\\[[^]]+\\]", seq))[[1]]
  mods <- gsub("^\\[|\\]$", "", mods)

  unknown <- setdiff(mods, names(mod_mass))
  if (length(unknown) > 0) {
    warning("Unrecognized modification(s), excluded from mass: ",
            paste(unique(unknown), collapse = ", "))
  }

  bare_seq <- gsub("\\[[^]]+\\]", "", seq)
  residue_sum <- sum(aa_mono_mass[strsplit(bare_seq, "")[[1]]])
  water_mass + residue_sum + sum(mod_mass[mods], na.rm = TRUE)
}

# Compute once per unique modified sequence, then map back onto id_dt.
unique_seqs <- unique(id_dt$EG.ModifiedSequence)
seq_mass <- vapply(unique_seqs, calc_peptide_mass, numeric(1))
id_dt[, exact_mass := seq_mass[EG.ModifiedSequence]]


# ---- WRANGLE: id_dt peptide reference ----
# One row per unique peptide (mass is identical for duplicate rows of the same
# modified sequence), restricted to peptides meeting the intensity floor.
# MALDI imaging samples are not reduced/alkylated, so Carbamidomethyl (C)
# peptides from the ID list cannot be present and are excluded.
peptide_dt <- id_dt[avg_intensity >= min_intensity_id &
                       !grepl("Carbamidomethyl", EG.ModifiedSequence, fixed = TRUE), .(
  avg_intensity = mean(avg_intensity, na.rm = TRUE),
  PG.Genes = PG.Genes[1],
  PG.ProteinGroups = PG.ProteinGroups[1]
), by = .(EG.ModifiedSequence, exact_mass)]

# Number of unique peptides identified for each protein group, within this
# same filtered/deduped peptide list.
peptide_dt[, peptides_protein := uniqueN(EG.ModifiedSequence), by = PG.ProteinGroups]


# ---- WRANGLE: peptide candidate m/z per adduct ----
# image_dt m/z values are assumed to be singly-charged adduct ions, not the
# neutral exact mass, so build candidates for whichever adducts are enabled above.
adduct_mass_all <- c("[M+H]+" = 1.007276, "[M+Na]+" = 22.989218, "[M+K]+" = 38.963158)
adduct_enabled <- c("[M+H]+" = use_adduct_H, "[M+Na]+" = use_adduct_Na, "[M+K]+" = use_adduct_K)
adduct_mass <- adduct_mass_all[adduct_enabled]

if (length(adduct_mass) == 0) {
  stop("At least one adduct (use_adduct_H / use_adduct_Na / use_adduct_K) must be enabled.")
}

peptide_mz_dt <- rbindlist(lapply(names(adduct_mass), function(a) {
  peptide_dt[, .(EG.ModifiedSequence, exact_mass, PG.Genes, PG.ProteinGroups, peptides_protein,
                  adduct = a, candidate_mz = exact_mass + adduct_mass[[a]])]
}))


# ---- WRANGLE: image_dt intensity filter + match window ----
setnames(image_dt, c("m/z", "Intensity [Regions]"), c("mz", "intensity"))
image_dt <- image_dt[intensity >= min_intensity_image]
image_dt[, feature_id := .I]
image_dt[, mz_lo := mz * (1 - mass_tol_ppm / 1e6)]
image_dt[, mz_hi := mz * (1 + mass_tol_ppm / 1e6)]


# ---- MATCH: label image features with candidate peptides ----
# Left join keeps every (filtered) image feature; a feature can match zero,
# one, or several peptide/adduct candidates within the ppm tolerance.
image_matches_dt <- peptide_mz_dt[image_dt, on = .(candidate_mz >= mz_lo, candidate_mz <= mz_hi),
                                   allow.cartesian = TRUE]
image_matches_dt[, predicted_mz := exact_mass + adduct_mass[adduct]]
image_matches_dt[, mass_error_ppm := (predicted_mz - mz) / mz * 1e6]
image_matches_dt[, abs_mass_error_ppm := abs(mass_error_ppm)]
setorder(image_matches_dt, feature_id, abs_mass_error_ppm, na.last = TRUE)


# ---- WRITE ----
fwrite(image_matches_dt, output_path)
