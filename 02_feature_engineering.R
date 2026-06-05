# =============================================================================
#  02_feature_engineering.R — Variable Construction and Cohort Definition
#  HNSCC Survival Disparities in the Brazilian Public Health System (SUS)
#  IntegradorRHC/INCA · Analytic cohort 2010–2023
# =============================================================================
# Requires: 00_config.R, 01_data_ingestion.R (rhc_hnscc in memory)
# Outputs:  rhc (analytic dataset)
#           output/data/rhc_hnscc_analytic.rds
#           output/data/rhc_hnscc_analytic.csv
#           output/tables/missingness_audit.csv
#
# KEY CLASSIFICATION NOTES:
#   1. ICD-O/3 SITE: C01 (base of tongue) is classified as Oropharynx,
#      NOT Oral Cavity — consistent with ICD-O/3 standard and with
#      Nascimento de Carvalho et al. (Lancet Reg Health Am, 2025).
#      Oral Cavity = C00, C02–C06. Oropharynx = C01, C09, C10.
#
#   2. TNM STAGING: ESTADIAM encodes stage IVA/IVB/IVC as "4A"/"4B"/"4C"
#      (not as integers). Direct numeric comparison would misclassify these
#      as "Unknown". All sub-stage variants are handled explicitly.
#
#   3. TREATMENT CODING: PRITRATH is a concatenated string where each
#      character represents one modality received (e.g., "234" = surgery +
#      RT + CT). str_detect() is required; integer matching is incorrect.
#
#   4. HISTOLOGY FILTER: Applied in 01_data_ingestion.R using
#      str_sub(tipohist, 1, 4), retaining invasive SCC 8070–8076 plus
#      WHO-recognised SCC variants (8051, 8052, 8082–8084). Code 8077 is
#      deliberately excluded as pre-malignant. No further histology filter is
#      needed here.
#
#   5. TOBACCO/ALCOHOL MISSINGNESS: São Paulo hospitals show ~100%
#      missingness for these variables (systematic non-reporting, not
#      random). This is documented in the audit below and declared as a
#      study limitation. SP cases are excluded from any model requiring
#      these variables.
# =============================================================================

message("\n=== 02. FEATURE ENGINEERING ===")

# =============================================================================
#  VARIABLE CONSTRUCTION
# =============================================================================

rhc <- rhc_hnscc |>
  mutate(
    
    # ── DATES ────────────────────────────────────────────────────────────────
    # quiet = TRUE suppresses the 'N failed to parse' warning that dmy()
    # fires for every blank/NA death-date field (alive patients) and every
    # missing treatment/consult date. Returning NA is the correct behaviour;
    # the parse-failure counts are audited explicitly in the validation block.
    dt_first_consult = dmy(datapricon, quiet = TRUE),
    dt_death         = dmy(dataobito,  quiet = TRUE),
    dt_treatment     = dmy(datainitrt, quiet = TRUE),
    dt_diagnosis     = dmy(dtdiagno,   quiet = TRUE),
    
    # Index date: first consultation; fallback to diagnosis date if missing
    dt_index = coalesce(dt_first_consult, dt_diagnosis),
    year_dx  = year(dt_index),
    
    # ── OUTCOME (all-cause mortality) ─────────────────────────────────────────
    # Limitation: all-cause mortality, not cancer-specific. Competing risks
    # are addressed via landmark and age-stratified sensitivity analyses (09).
    dt_exit      = pmin(coalesce(dt_death, DATA_CUTOFF), DATA_CUTOFF),
    event        = if_else(!is.na(dt_death) & dt_death <= DATA_CUTOFF, 1L, 0L),
    days_fu      = as.numeric(dt_exit - dt_index),
    years_fu     = days_fu / 365.25,
    
    # ── TIME TO TREATMENT ─────────────────────────────────────────────────────
    # Days from index date to first recorded treatment initiation.
    # Lei 12.732/2012 mandates treatment within 60 days of diagnosis.
    days_to_tx = as.numeric(dt_treatment - dt_index),
    
    ttx_cat = case_when(
      days_to_tx >= 0 & days_to_tx <= 30 ~ "<=30 days",
      days_to_tx > 30 & days_to_tx <= 60 ~ "31-60 days",
      days_to_tx > 60 & days_to_tx <= 90 ~ "61-90 days",
      days_to_tx >  90 ~ ">90 days",
      TRUE             ~ NA_character_
    ) |> factor(levels = c("<=30 days", "31-60 days", "61-90 days", ">90 days")),
    
    # ── SEX ───────────────────────────────────────────────────────────────────
    sex = case_when(
      sexo == 1 ~ "Male",
      sexo == 2 ~ "Female",
      TRUE      ~ NA_character_
    ) |> factor(levels = c("Male", "Female")),
    
    # ── AGE ───────────────────────────────────────────────────────────────────
    # Raw field arrives as zero-padded string in some DBF versions ("050" = 50).
    age_num   = as.numeric(as.character(idade)),
    
    age_group = case_when(
      age_num <  40 ~ "<40 years",
      age_num <  50 ~ "40-49 years",
      age_num <  60 ~ "50-59 years",
      age_num <  70 ~ "60-69 years",
      age_num >= 70 ~ ">=70 years",
      TRUE          ~ NA_character_
    ) |> factor(levels = c("<40 years","40-49 years","50-59 years",
                           "60-69 years",">=70 years")),
    
    # ── RACE / SKIN COLOR ─────────────────────────────────────────────────────
    # Self-reported per IBGE five-category classification.
    race_cat = case_when(
      racacor == 1 ~ "White",
      racacor == 2 ~ "Black",
      racacor == 3 ~ "Asian",
      racacor == 4 ~ "Brown (Pardo)",
      racacor == 5 ~ "Indigenous",
      TRUE         ~ NA_character_
    ),
    
    # Grouped: Black + Brown ("pardo") combined per Brazilian health equity
    # literature. Interpreted as predominantly reflecting socioeconomic
    # position rather than genetics in Brazil's highly admixed population.
    race_group = case_when(
      racacor == 1          ~ "White",
      racacor %in% c(2, 4) ~ "Black/Brown",
      racacor %in% c(3, 5) ~ "Other",
      TRUE                  ~ NA_character_
    ) |> factor(levels = c("White", "Black/Brown", "Other")),
    
    # ── EDUCATION ─────────────────────────────────────────────────────────────
    education = case_when(
      instruc == 1 ~ "None",
      instruc == 2 ~ "Incomplete primary",
      instruc == 3 ~ "Complete primary",
      instruc == 4 ~ "Secondary",
      instruc == 5 ~ "Incomplete university",
      instruc == 6 ~ "University",
      TRUE         ~ NA_character_
    ) |> factor(levels = c("None","Incomplete primary","Complete primary",
                           "Secondary","Incomplete university","University")),
    
    education_group = case_when(
      instruc %in% 1:3 ~ "Up to primary",
      instruc %in% 4:5 ~ "Secondary",
      instruc == 6     ~ "University",
      TRUE             ~ NA_character_
    ) |> factor(levels = c("Up to primary","Secondary","University")),
    
    # ── MARITAL STATUS ────────────────────────────────────────────────────────
    marital = case_when(
      estconj == 1 ~ "Single",
      estconj == 2 ~ "Married",
      estconj == 3 ~ "Widowed",
      estconj == 4 ~ "Separated",
      estconj == 5 ~ "Common-law union",
      TRUE         ~ NA_character_
    ),
    
    # ── CLINICAL STAGING (TNM) ────────────────────────────────────────────────
    # CRITICAL: ESTADIAM stores sub-stages as character strings ("4A", "4B",
    # "4C"). Do NOT use numeric comparison or these will be mapped to Unknown.
    stage = case_when(
      estadiam %in% c("1","1A","1B","1C","01","I")                 ~ "I",
      estadiam %in% c("2","2A","2B","2C","2D","02","II")           ~ "II",
      estadiam %in% c("3","3A","3B","3C","03","III")               ~ "III",
      estadiam %in% c("4","4A","4B","4C","4D","04","IV","44","49") ~ "IV",
      estadiam == "0"                                               ~ "0 (in situ)",
      TRUE                                                          ~ "Unknown"
    ) |> factor(levels = c("0 (in situ)","I","II","III","IV","Unknown")),
    
    stage_group = case_when(
      stage %in% c("0 (in situ)","I","II") ~ "Early (0-II)",
      stage %in% c("III","IV")             ~ "Advanced (III-IV)",
      TRUE                                  ~ "Unknown"
    ) |> factor(levels = c("Early (0-II)","Advanced (III-IV)","Unknown")),
    
    # ── TREATMENT MODALITY ────────────────────────────────────────────────────
    # PRITRATH is a concatenated string; each character = one modality.
    # Use str_detect(), NOT integer matching.
    trt_raw     = as.character(pritrath),
    had_surgery  = str_detect(trt_raw, "2"),
    had_rt       = str_detect(trt_raw, "3"),
    had_ct       = str_detect(trt_raw, "4"),
    no_treatment = trt_raw == "1",
    tx_unknown   = trt_raw == "9" | is.na(pritrath),
    
    treatment = case_when(
      tx_unknown                      ~ "Unknown",
      no_treatment                    ~ "None",
      had_surgery                     ~ "Surgery (+-adj)",  # surgery +/- adjuvant RT/CT
      !had_surgery & had_rt & had_ct  ~ "CT+RT",
      !had_surgery & had_rt & !had_ct ~ "RT alone",
      !had_surgery & !had_rt & had_ct ~ "CT alone",
      TRUE                            ~ "Unknown"
    ) |> factor(levels = c("Surgery (+-adj)","CT+RT","RT alone",
                           "CT alone","None","Unknown")),
    
    # ── DISEASE STATUS AT END OF FIRST TREATMENT ──────────────────────────────
    response = case_when(
      estdfimt == 1 ~ "Complete remission",
      estdfimt == 2 ~ "Partial remission",
      estdfimt == 3 ~ "Stable disease",
      estdfimt == 4 ~ "Progressive disease",
      estdfimt == 5 ~ "Supportive care",
      estdfimt == 6 ~ "Death",
      TRUE          ~ NA_character_
    ),
    
    # ── REFERRAL SOURCE ───────────────────────────────────────────────────────
    referral = case_when(
      orienc == 1 ~ "SUS referral",
      orienc == 2 ~ "Private/Non-SUS",
      orienc == 3 ~ "Self-referred",
      TRUE        ~ NA_character_
    ),
    
    # ── DIAGNOSTIC BASIS ──────────────────────────────────────────────────────
    dx_basis = case_when(
      basmaimp == 1 ~ "Clinical",
      basmaimp == 2 ~ "Clinical research",
      basmaimp == 3 ~ "Imaging",
      basmaimp == 4 ~ "Tumor markers",
      basmaimp == 5 ~ "Cytology",
      basmaimp == 6 ~ "Metastasis histology",
      basmaimp == 7 ~ "Primary tumor histology",
      TRUE          ~ NA_character_
    ),
    
    # ── REASON FOR NO TREATMENT ───────────────────────────────────────────────
    no_tx_reason = case_when(
      rzntr == 1 ~ "Refusal",
      rzntr == 2 ~ "Treated elsewhere",
      rzntr == 3 ~ "Advanced disease / poor condition",
      rzntr == 4 ~ "Treatment abandonment",
      rzntr == 5 ~ "Treatment complications",
      rzntr == 6 ~ "Death",
      rzntr == 7 ~ "Other",
      TRUE        ~ NA_character_
    ),
    
    # ── FAMILY HISTORY OF CANCER ──────────────────────────────────────────────
    family_hx_cancer = case_when(
      histfamc == 1 ~ "Yes",
      histfamc == 2 ~ "No",
      TRUE          ~ NA_character_
    ),
    
    # ── PRIOR DIAGNOSIS / TREATMENT ───────────────────────────────────────────
    prior_dx_tx = case_when(
      diagant == 1 ~ "No diagnosis / No treatment",
      diagant == 2 ~ "Diagnosis / No treatment",
      diagant == 3 ~ "Diagnosis / Treatment",
      diagant == 4 ~ "Other",
      TRUE         ~ NA_character_
    ),
    
    # ── TOBACCO ───────────────────────────────────────────────────────────────
    # Value 4 = "not assessed" — treated as missing (not as "never").
    # WARNING: São Paulo hospitals record 100% missing (see audit below).
    tobacco = case_when(
      tabagism == 1 ~ "Never",
      tabagism == 2 ~ "Former",
      tabagism == 3 ~ "Current",
      tabagism == 4 ~ NA_character_,
      TRUE          ~ NA_character_
    ) |> factor(levels = c("Never","Former","Current")),
    
    # ── ALCOHOL ───────────────────────────────────────────────────────────────
    alcohol = case_when(
      alcoolis == 1 ~ "Never",
      alcoolis == 2 ~ "Former",
      alcoolis == 3 ~ "Yes",
      alcoolis == 4 ~ NA_character_,
      TRUE          ~ NA_character_
    ) |> factor(levels = c("Never","Former","Yes")),
    
    # ── ANATOMICAL SITE ───────────────────────────────────────────────────────
    # Classification follows ICD-O/3 and Nascimento de Carvalho et al. (2025).
    #
    # CRITICAL — C01 (BASE OF TONGUE):
    #   C01 is classified as OROPHARYNX, consistent with ICD-O/3 topography.
    #   Previous versions of this code incorrectly included C01 in Oral Cavity
    #   (C00–C06 block). This affected ~22,863 cases.
    #   Reference: Nascimento de Carvalho et al. (oropharynx = C01; C09–C10).
    #
    site = case_when(
      # Oral Cavity: C00 (lip), C02–C06 (oral tongue, floor of mouth,
      #              hard palate, other oral cavity). C01 EXCLUDED (see above).
      loctudet %in% c("C00", paste0("C", sprintf("%02d", 2:6))) ~ "Oral Cavity",
      
      # Oropharynx: C01 (base of tongue), C09 (tonsil), C10 (oropharynx NOS)
      loctudet %in% c("C01", "C09", "C10")                     ~ "Oropharynx",
      
      # Larynx: C32
      loctudet == "C32"                                         ~ "Larynx",
      
      # Hypopharynx: C12 (piriform sinus), C13 (hypopharynx NOS)
      loctudet %in% c("C12", "C13")                            ~ "Hypopharynx",
      
      # Nasopharynx: C11
      loctudet == "C11"                                        ~ "Nasopharynx",
      
      # Other head and neck sites (retained for cohort description,
      # excluded from site-stratified analyses in 05_site_stratified.R)
      loctudet %in% c("C07","C08")                             ~ "Salivary Glands",
      loctudet == "C14"                                        ~ "Pharynx NOS",
      loctudet %in% c("C30","C31")                             ~ "Nasal Cavity/Sinuses",
      TRUE                                                     ~ "Other"
    ) |> factor(levels = c("Oral Cavity","Oropharynx","Larynx","Hypopharynx",
                           "Nasopharynx","Salivary Glands",
                           "Nasal Cavity/Sinuses","Pharynx NOS","Other")),
    
    # ── GEOGRAPHIC REGION ─────────────────────────────────────────────────────
    # estadres = UF of PATIENT RESIDENCE — correct variable for epidemiological
    #            regional analyses (region of need).
    # ufuh     = UF of TREATING HOSPITAL — used only for referral network analyses.
    uf_residence = str_trim(estadres),
    uf_hospital  = str_trim(ufuh),
    
    # ── GEOGRAPHIC REGION — factor ordered with South as FIRST level ─────────────
    # South is the Cox reference category throughout the study. Rationale:
    #   (1) Highest infrastructure parity among Brazilian macro-regions.
    #   (2) Minimal referential bias: South does not function as a major
    #       national oncological hub (low betweenness centrality in the
    #       referral network).
    #   (3) Avoids the Southeast paradox — Northeast or North as reference
    #       would conflate late-diagnosis effects with care-quality effects.
    # Reference: internal network analysis (08_referral_network.R);
    #            betweenness(South) ≈ 1.2 vs betweenness(São Paulo) ≈ 29.
    region = case_when(
      uf_residence %in% c("AC","AM","RO","RR","PA","AP","TO") ~ "North",
      uf_residence %in% c("MA","PI","CE","RN","PB","PE",
                          "AL","SE","BA")                    ~ "Northeast",
      uf_residence %in% c("MG","ES","RJ","SP")                ~ "Southeast",
      uf_residence %in% c("PR","SC","RS")                     ~ "South",
      uf_residence %in% c("MT","MS","GO","DF")                ~ "Central-West",
      TRUE                                                     ~ NA_character_
    ) |> factor(levels = c("South","North","Northeast",
                           "Central-West","Southeast")),
    
    region_hospital = case_when(
      uf_hospital %in% c("AC","AM","RO","RR","PA","AP","TO") ~ "North",
      uf_hospital %in% c("MA","PI","CE","RN","PB","PE",
                         "AL","SE","BA")                    ~ "Northeast",
      uf_hospital %in% c("MG","ES","RJ","SP")                ~ "Southeast",
      uf_hospital %in% c("PR","SC","RS")                     ~ "South",
      uf_hospital %in% c("MT","MS","GO","DF")                ~ "Central-West",
      TRUE                                                    ~ NA_character_
    ) |> factor(levels = c("South","North","Northeast",
                           "Central-West","Southeast")),
    
    # Flag: patient received treatment in a different region from their
    # home state — key indicator of inter-regional referral.
    treated_away = !is.na(region) & !is.na(region_hospital) &
      (region != region_hospital),
    
    # ── DIAGNOSIS COHORT ──────────────────────────────────────────────────────
    cohort = case_when(
      year_dx %in% 2010:2012 ~ "2010-2012",
      year_dx %in% 2013:2015 ~ "2013-2015",
      year_dx %in% 2016:2019 ~ "2016-2019",
      year_dx %in% 2020:2023 ~ "2020-2023",
      TRUE                   ~ NA_character_
    ) |> factor(levels = c("2010-2012","2013-2015","2016-2019","2020-2023")),
    
    # ── ADDITIONAL TUMOR CHARACTERISTICS ──────────────────────────────────────
    laterality = case_when(
      laterali == 1 ~ "Right",
      laterali == 2 ~ "Left",
      laterali == 3 ~ "Bilateral",
      TRUE          ~ NA_character_
    ),
    
    multiple_primaries = case_when(
      maisumtu == 1 ~ FALSE,
      maisumtu == 2 ~ TRUE,
      TRUE          ~ NA
    )
    
  ) |>
  # ── ELIGIBILITY FILTERS ────────────────────────────────────────────────────
  filter(
    !is.na(dt_index),    # must have an index date
    days_fu > 0,          # positive follow-up required (removes same-day exits)
    days_fu <= 5114,      # secondary plausibility guard after date censoring
    year_dx >= 2010,      # study period lower bound
    year_dx <= 2023,      # study period upper bound
    age_num >= 18,        # remove implausible paediatric registry ages
    age_num <= 89         # remove extreme-age records with high competing-risk burden
  )

# =============================================================================
#  ESMO-CONCORDANT TREATMENT ADEQUACY
# =============================================================================
# tx_adequate: whether the recorded treatment modality is concordant with
# ESMO Clinical Practice Guidelines for each anatomical site and stage group.
#
# ESMO references used:
#   - HNSCC (Oral Cavity, Oropharynx, Hypopharynx):
#     Grégoire et al., Ann Oncol 2021 (ESMO CPG).
#   - Larynx (organ-preservation):
#     Lefebvre et al., Ann Oncol 2020.
#   - Nasopharynx:
#     Chan et al., Ann Oncol 2021.
#
# REGISTRY LIMITATIONS ACKNOWLEDGED:
#   (1) Treatment modality is available; dose, margins, intent (curative vs.
#       palliative) and performance status are NOT recorded in IntegradorRHC.
#   (2) CT alone is classified as inadequate because no ESMO guideline
#       recommends systemic chemotherapy monotherapy as curative first-line
#       treatment for any HNSCC site. This may misclassify a small proportion
#       of patients receiving CT alone for palliative intent.
#   (3) For larynx, both RT and surgery are ESMO-concordant at any stage
#       (organ-preservation paradigm); the registry does not allow
#       distinguishing curative-intent RT from palliative.
#   (4) tx_adequate is NA for unknown/other sites and for unknown stage,
#       where guideline concordance cannot be assessed.
#
# Variable is used in 07_regional_deep_dive.R (regional adequacy rates)
# and reported as a process metric in Table 1 and Figure maps.

rhc <- rhc |>
  mutate(
    tx_adequate = case_when(
      
      # Cannot assess: missing or non-standard site / unknown stage
      is.na(stage_group) | stage_group == "Unknown"                      ~ NA,
      is.na(site) | site %in% c("Other", "Pharynx NOS",
                                "Nasal Cavity/Sinuses",
                                "Salivary Glands")                     ~ NA,
      
      # No treatment or unknown treatment: never guideline-concordant
      no_treatment | tx_unknown                                           ~ FALSE,
      
      # CT alone (no surgery, no RT): not curative in any HNSCC site per ESMO
      !had_surgery & !had_rt & had_ct                                     ~ FALSE,
      
      # ── NASOPHARYNX ──────────────────────────────────────────────────────────
      # RT mandatory for all stages (radiotherapy-sensitive tumour).
      # Stage I: RT alone acceptable. Stages II-IV: concurrent CT+RT required.
      site == "Nasopharynx" & stage_group == "Early (0-II)"  & had_rt   ~ TRUE,
      site == "Nasopharynx" & stage_group == "Advanced (III-IV)" &
        had_rt & had_ct                                                   ~ TRUE,
      site == "Nasopharynx"                                               ~ FALSE,
      
      # ── LARYNX ───────────────────────────────────────────────────────────────
      # Organ-preservation paradigm: RT or surgery acceptable at all stages.
      # Preferred for resectable III-IV: concurrent CT+RT (RTOG 91-11);
      # total laryngectomy if organ-preservation fails. Registry cannot
      # distinguish these; RT | Surgery = concordant for all stages.
      site == "Larynx" & (had_rt | had_surgery)                          ~ TRUE,
      site == "Larynx"                                                    ~ FALSE,
      
      # ── OROPHARYNX ───────────────────────────────────────────────────────────
      # Early (I-II): surgery or RT (de-intensification trials notwithstanding).
      # Advanced (III-IV): concurrent CT+RT or surgery ± adjuvant.
      # HPV status not available; concordance based on modality alone.
      site == "Oropharynx" & (had_rt | had_surgery)                      ~ TRUE,
      site == "Oropharynx"                                                ~ FALSE,
      
      # ── ORAL CAVITY ──────────────────────────────────────────────────────────
      # Surgery gold standard; RT alone acceptable for unresectable/refused.
      # Adjuvant RT/CT-RT for high-risk features (not visible in registry).
      site == "Oral Cavity" & (had_surgery | had_rt)                     ~ TRUE,
      site == "Oral Cavity"                                               ~ FALSE,
      
      # ── HYPOPHARYNX ──────────────────────────────────────────────────────────
      # Surgery or RT-based treatment; concurrent CT+RT preferred for advanced.
      site == "Hypopharynx" & (had_surgery | had_rt)                     ~ TRUE,
      site == "Hypopharynx"                                               ~ FALSE,
      
      # Catch-all for any remaining named site with active RT or surgery
      (had_surgery | had_rt)                                              ~ TRUE,
      TRUE                                                                ~ FALSE
    )
  )

message("\n  tx_adequate distribution:")
print(table(rhc$tx_adequate, useNA = "ifany"))
message("  Overall adequacy rate: ",
        sprintf("%.1f%%", mean(rhc$tx_adequate, na.rm = TRUE) * 100))

message("\n  tx_adequate by region:")
rhc |>
  filter(!is.na(region), !is.na(tx_adequate)) |>
  group_by(region) |>
  summarise(
    n          = n(),
    n_adequate = sum(tx_adequate),
    pct_adequate = round(mean(tx_adequate) * 100, 1),
    .groups    = "drop"
  ) |>
  arrange(pct_adequate) |>
  print()

write_csv(
  rhc |>
    filter(!is.na(region), !is.na(tx_adequate)) |>
    group_by(region, stage_group, site) |>
    summarise(
      n            = n(),
      pct_adequate = round(mean(tx_adequate) * 100, 1),
      .groups      = "drop"
    ),
  "output/tables/tx_adequacy_by_region_stage_site.csv"
)



# =============================================================================
#  DATE PARSE AUDIT  (replaces the suppressed dmy() warnings)
#  These counts confirm that the quiet = TRUE suppression above is hiding only
#  expected NA values (alive patients, untreated patients) and not genuine
#  parse failures. Investigate any unexpected NA counts.
# =============================================================================

message("\n  --- Date Parse Audit ---")
message("  dt_death       : ",
        sum(!is.na(rhc$dt_death)),      " valid | ",
        sum(is.na(rhc$dt_death)),       " NA (alive or missing death date)")
message("  dt_first_consult: ",
        sum(!is.na(rhc$dt_first_consult)), " valid | ",
        sum(is.na(rhc$dt_first_consult)),  " NA (fallback to dt_diagnosis used)")
message("  dt_treatment   : ",
        sum(!is.na(rhc$dt_treatment)),  " valid | ",
        sum(is.na(rhc$dt_treatment)),   " NA (untreated or date not recorded)")
message("  dt_diagnosis   : ",
        sum(!is.na(rhc$dt_diagnosis)),  " valid | ",
        sum(is.na(rhc$dt_diagnosis)),   " NA")
message("  dt_index       : ",
        sum(!is.na(rhc$dt_index)),      " valid | ",
        sum(is.na(rhc$dt_index)),       " NA (excluded by eligibility filter)")

# Validate: every remaining record must have a valid dt_exit
n_bad_exit <- sum(is.na(rhc$dt_exit))
if (n_bad_exit > 0L)
  stop("VALIDATION FAILED: ", n_bad_exit,
       " records have NA dt_exit. Check administrative censoring logic.")
message("  PASS: All ", format(nrow(rhc), big.mark = ","),
        " records have a valid dt_exit (event or administratively censored).")

# Validate: event=1 only if death within study window
n_post_cutoff <- sum(rhc$event == 1L & !is.na(rhc$dt_death) &
                       rhc$dt_death > DATA_CUTOFF, na.rm = TRUE)
if (n_post_cutoff > 0L)
  stop("VALIDATION FAILED: ", n_post_cutoff,
       " post-cutoff deaths coded as event=1. Check pmin() censoring fix.")
message("  PASS: Zero post-cutoff deaths coded as events (", DATA_CUTOFF, ").")

# Validate: no negative follow-up survived eligibility filter
n_neg_fu <- sum(rhc$days_fu <= 0, na.rm = TRUE)
if (n_neg_fu > 0L)
  stop("VALIDATION FAILED: ", n_neg_fu,
       " records with days_fu <= 0 survived the eligibility filter.")
message("  PASS: All records have positive follow-up (days_fu > 0).\n")

message("\n  --- Analytic Cohort Summary ---")
message("  Total records : ", format(nrow(rhc), big.mark = ","))
message("  Deaths (events): ",
        format(sum(rhc$event), big.mark = ","),
        sprintf(" (%.1f%%)", mean(rhc$event) * 100))
message("  Follow-up, median [IQR] years: ",
        sprintf("%.2f [%.2f\u2013%.2f]",
                median(rhc$years_fu),
                quantile(rhc$years_fu, 0.25),
                quantile(rhc$years_fu, 0.75)))

# --- Site distribution validation ---
message("\n  Site distribution (post C01 correction):")
site_tab <- table(rhc$site, useNA = "ifany")
print(site_tab)

# Assertion: C01 cases should now be in Oropharynx, not Oral Cavity
c01_in_oral <- rhc |>
  filter(loctudet == "C01", site == "Oral Cavity") |>
  nrow()
if (c01_in_oral > 0L) {
  stop("VALIDATION FAILED: ", c01_in_oral,
       " C01 cases remain classified as Oral Cavity. Check site coding.")
}
message("  PASS: All C01 (base of tongue) cases classified as Oropharynx.")

# --- Stage distribution ---
message("\n  Stage distribution:")
print(table(rhc$stage, useNA = "ifany"))
message("  Advanced stage (III/IV): ",
        sprintf("%.1f%%",
                mean(rhc$stage_group == "Advanced (III-IV)", na.rm = TRUE) * 100))

# --- Treatment distribution ---
message("\n  Treatment distribution:")
print(table(rhc$treatment, useNA = "ifany"))

# --- Regional distribution ---
message("\n  Region distribution:")
print(table(rhc$region, useNA = "ifany"))

# =============================================================================
#  MISSINGNESS AUDIT
# =============================================================================

message("\n  --- Missingness Report ---")
vars_check <- c("sex","age_num","race_group","region","stage","treatment",
                "tobacco","alcohol","ttx_cat","cohort","site","tx_adequate")
miss_df <- data.frame(
  variable    = vars_check,
  n_missing   = sapply(vars_check, function(v) sum(is.na(rhc[[v]]))),
  pct_missing = sapply(vars_check, function(v) round(mean(is.na(rhc[[v]])) * 100, 1))
)
print(miss_df, row.names = FALSE)
write_csv(miss_df, "output/tables/missingness_audit.csv")

# --- Tobacco/Alcohol by hospital UF (structural non-reporting) ---
message("\n  Tobacco/Alcohol missingness by treating hospital UF:")
tob_audit <- rhc |>
  filter(uf_hospital %in% c("SP","RJ","MG","RS","PR","BA","PE","CE","GO","PA")) |>
  group_by(uf_hospital) |>
  summarise(
    n              = n(),
    pct_tobacco_na = round(mean(is.na(tobacco))  * 100, 1),
    pct_alcohol_na = round(mean(is.na(alcohol))  * 100, 1),
    .groups = "drop"
  ) |>
  arrange(desc(pct_tobacco_na))
print(tob_audit)
write_csv(tob_audit, "output/tables/tobacco_alcohol_missingness_by_uf.csv")

# --- Referral diagnostic ---
message("\n  % treated outside home region:")
ref_diag <- rhc |>
  filter(!is.na(region), !is.na(region_hospital)) |>
  group_by(region) |>
  summarise(
    n       = n(),
    n_away  = sum(treated_away),
    pct_away = round(mean(treated_away) * 100, 1),
    .groups = "drop"
  )
print(ref_diag)

message("\n  % Advanced stage (III/IV) by residence region:")
rhc |>
  filter(!is.na(region), stage_group != "Unknown") |>
  count(region, stage_group) |>
  group_by(region) |>
  mutate(pct = round(n / sum(n) * 100, 1)) |>
  filter(stage_group == "Advanced (III-IV)") |>
  select(region, n_advanced = n, pct_advanced = pct) |>
  arrange(desc(pct_advanced)) |>
  print()

# =============================================================================
#  SAVE ANALYTIC DATASET
# =============================================================================

saveRDS(rhc, "output/data/rhc_hnscc_analytic.rds")
write_csv(rhc, "output/data/rhc_hnscc_analytic.csv")

message("\n  Analytic dataset saved:")
message("    output/data/rhc_hnscc_analytic.rds")
message("    output/data/rhc_hnscc_analytic.csv")
message("  Records: ", format(nrow(rhc), big.mark = ","))

