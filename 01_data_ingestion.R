# =============================================================================
#  01_data_ingestion.R — Load and Filter IntegradorRHC Data
#  HNSCC Survival Disparities in the Brazilian Public Health System (SUS)
#  IntegradorRHC/INCA · Analytic cohort 2010–2023
# =============================================================================
# Requires: 00_config.R
# Outputs:  rhc_hnscc (filtered raw data, in memory)
#
# ELIGIBILITY — KEY DECISIONS:
#
#   TOPOGRAPHY (HNSCC_TOPO):
#     Includes mucosal head and neck sites: C00–C06, C09–C14, C30–C32.
#     C07 (parotid gland) and C08 (other major salivary glands) are EXCLUDED.
#     Primary SCC of major salivary glands is a distinct oncological entity —
#     typically non-tobacco/alcohol-associated, with different natural history,
#     staging, and treatment — and does not belong in an HNSCC mucosal cohort.
#
#   MORPHOLOGY (SCC_MORPH_CODES):
#     8070–8076: core invasive SCC variants.
#     8077 excluded: Squamous intraepithelial neoplasia grade III is
#     pre-malignant (behavior /2), not an invasive carcinoma.
#     8051, 8052, 8082, 8083, 8084: WHO 5th-edition HNSCC variants added.
#     8082 (lymphoepithelioma-like carcinoma) is the dominant histological
#     subtype of nasopharyngeal carcinoma in Brazilian registries and its
#     exclusion would cause ~30-50% undercounting of C11 cases.
#     8083 (basaloid SCC) represents ~10-15% of oropharyngeal SCCs and is
#     HPV-associated; exclusion would undercount oropharyngeal cases.
#     All included codes share the /3 invasive behavior filter.
#
#   BEHAVIOR:
#     str_sub(tipohist, 6, 6) == "3" ensures only malignant/invasive (/3)
#     cases are included. Without this, in situ (/2) cases could enter the
#     cohort. In practice the IntegradorRHC data are already clean (/3 only),
#     but the filter is retained as a methodological safeguard.
#
#   2023 TRUNCATION:
#     3,764 cases in 2023 vs. ~11,000/year in prior years reflects registry
#     reporting lag, not a true incidence decline. Cases are retained; follow-up
#     is censored at DATA_CUTOFF (31 Dec 2023) in 02_feature_engineering.R.
#     This lag is declared as a study limitation.
# =============================================================================

message("\n=== 01. DATA INGESTION ===")

DATA_DIR <- Sys.getenv("HNSCC_DATA_DIR", unset = "~/Documents/HNSCC/LAST VERSION_04062026/output/data")   # <-- EDIT THIS PATH or set HNSCC_DATA_DIR

# =============================================================================
#  LOAD RAW DATA
# =============================================================================

dbf_files <- list.files(DATA_DIR, pattern = "rhc\\d+\\.dbf$", full.names = TRUE)

if (length(dbf_files) == 0)
  stop("No .dbf files found in DATA_DIR: ", DATA_DIR,
       "\nExpected files: rhc10.dbf, rhc11.dbf, ..., rhc23.dbf")

message("  DBF files found: ", length(dbf_files))
message("  Files: ", paste(basename(dbf_files), collapse = ", "))

rhc_raw <- dbf_files |>
  map(\(f) { message("  Reading: ", basename(f)); read.dbf(f, as.is = TRUE) }) |>
  list_rbind()

message("  Total raw records: ", format(nrow(rhc_raw), big.mark = ","))
message("  Columns: ", ncol(rhc_raw))

# =============================================================================
#  ELIGIBILITY FILTER: HNSCC — INVASIVE MUCOSAL SCC ONLY
# =============================================================================

# Mucosal head and neck sites only.
# C07 (parotid) and C08 (other salivary glands) deliberately excluded —
# primary SCC of major salivary glands is not HNSCC mucosal carcinoma.
HNSCC_TOPO <- c(
  paste0("C", sprintf("%02d", 0:6)),    # C00–C06: lip, oral cavity
  paste0("C", sprintf("%02d", 9:14)),   # C09–C14: pharynx (excl. C07–C08)
  "C30", "C31", "C32"                   # nasal cavity, sinuses, larynx
)

# Morphology — invasive SCC variants retained per WHO Classification of Head
# and Neck Tumours, 5th edition (El-Naggar et al. 2022).
#
# INCLUDED codes (all /3 invasive behavior):
#   8070–8076: Core invasive SCC variants (squamous cell carcinoma NOS through
#              intraepidermal SCC).
#   8051: Verrucous carcinoma — WHO-recognised HNSCC variant, predominantly
#         oral cavity and larynx. Clinically distinct but still HNSCC.
#   8052: Papillary squamous cell carcinoma — HNSCC variant; larynx/sinonasal.
#   8082: Lymphoepithelioma-like carcinoma (lymphoepithelial carcinoma) —
#         the dominant nasopharyngeal SCC variant in Brazilian registries.
#         Excluding it would cause substantial undercounting of nasopharynx
#         (~30–50% of C11 cases in high-burden populations).
#   8083: Basaloid squamous cell carcinoma — oropharynx and larynx variant;
#         HPV-associated in oropharynx. Clinically grouped with HNSCC.
#   8084: Squamous cell carcinoma, clear cell type — rare HNSCC variant.
#
# EXCLUDED:
#   8077: Squamous intraepithelial neoplasia grade III (behavior /2, pre-malignant).
#         Not an invasive carcinoma; excluded regardless of behavior filter.
SCC_MORPH_CODES <- c(
  "8070","8071","8072","8073","8074","8075","8076",  # core SCC variants
  "8051","8052",                                       # verrucous + papillary
  "8082","8083","8084"                                 # lymphoepithelioma, basaloid, clear cell
)

rhc_hnscc <- rhc_raw |>
  clean_names() |>
  mutate(across(where(is.character), str_trim)) |>
  filter(
    tpcaso == 1,
    loctudet %in% HNSCC_TOPO,
    str_sub(tipohist, 1, 4) %in% SCC_MORPH_CODES,
    str_sub(tipohist, 6, 6) == "3"
  )

message("\n  HNSCC analytic cases (SCC + WHO variants, /3 invasive, mucosal H&N): ",
        format(nrow(rhc_hnscc), big.mark = ","))

# =============================================================================
#  VALIDATION
# =============================================================================

message("\n  --- Validation ---")

# Behavior /3 only
behavior_dist <- table(str_sub(rhc_hnscc$tipohist, 6, 6))
message("  Behavior codes present:")
print(behavior_dist)
if (!identical(names(behavior_dist), "3")) {
  warning("Non-invasive behavior codes detected — check tipohist filter.")
} else {
  message("  PASS: All cases have behavior /3 (invasive).")
}

# 8077 absent (pre-malignant, must never enter cohort)
n_8077 <- sum(str_sub(rhc_hnscc$tipohist, 1, 4) == "8077")
if (n_8077 > 0L)
  stop("VALIDATION FAILED: ", n_8077, " cases with morphology 8077 (pre-malignant) present.")
message("  PASS: No 8077 (pre-malignant SIN grade III) cases.")

# WHO variants present (expect non-zero for 8082, 8083 in particular)
message("\n  WHO SCC variant counts (8051/8052/8082/8083/8084):")
who_vars <- rhc_hnscc |>
  mutate(morph4 = str_sub(tipohist, 1, 4)) |>
  filter(morph4 %in% c("8051","8052","8082","8083","8084")) |>
  count(morph4, loctudet, sort = TRUE)
print(who_vars)
if (nrow(who_vars) == 0)
  warning("No WHO variant codes found (8051/8052/8082/8083/8084). ",
          "Check tipohist column format in source DBF files.")

# C07/C08 absent
n_salivary <- sum(rhc_hnscc$loctudet %in% c("C07","C08"))
if (n_salivary > 0L)
  stop("VALIDATION FAILED: ", n_salivary, " salivary gland (C07/C08) cases present.")
message("  PASS: No C07/C08 (major salivary gland) cases.")

# Morphology distribution
message("\n  Morphology distribution:")
rhc_hnscc |>
  mutate(morph = str_sub(tipohist, 1, 4)) |>
  count(morph, sort = TRUE) |>
  head(10) |>
  print()

# Topography distribution
message("\n  Topography distribution:")
rhc_hnscc |>
  count(loctudet, sort = TRUE) |>
  head(20) |>
  print()

# Year distribution
message("\n  Year-of-diagnosis distribution:")
year_var <- if ("anodiag" %in% names(rhc_hnscc)) {
  rhc_hnscc$anodiag
} else {
  suppressWarnings(year(dmy(rhc_hnscc$dtdiagno)))
}
print(table(year_var, useNA = "ifany"))

n_pre  <- sum(year_var < 2010,  na.rm = TRUE)
n_post <- sum(year_var > 2023,  na.rm = TRUE)
n_2010_2023 <- sum(year_var >= 2010 & year_var <= 2023, na.rm = TRUE)

message("  Pre-2010 (excl. in 02)  : ", format(n_pre,       big.mark = ","))
message("  2010–2023 (analytic)    : ", format(n_2010_2023, big.mark = ","))
message("  Post-2023 (excl. in 02) : ", format(n_post,      big.mark = ","))
message("  Missing year            : ", format(sum(is.na(year_var)), big.mark = ","))
if (n_post > 0)
  message("  NOTE: ", n_post, " post-2023 cases — likely data entry errors.")

# =============================================================================
#  CLEAN UP
# =============================================================================

rm(rhc_raw)
gc()
message("\n  Raw data removed from memory.")
message("  rhc_hnscc ready: ", format(nrow(rhc_hnscc), big.mark = ","), " records.")

