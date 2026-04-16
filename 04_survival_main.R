# =============================================================================
#  04_survival_main.R — Global Kaplan–Meier Curves and Multivariable Cox Model
#  HNSCC Survival Disparities in the Brazilian Public Health System (SUS)
#  IntegradorRHC/INCA · Analytic cohort 2010–2023
# =============================================================================
# Requires: 00_config.R, rhc in memory (from 02_feature_engineering.R)
# Outputs:
#   output/figures/01–09e_*.png  (KM curves + forest plot)
#   output/tables/table2_cox_primary.html
#   output/tables/s1_cox_sensitivity.html
#   output/tables/ph_test_results.csv  (Schoenfeld PH tests for all KMs)
#   output/tables/*_surv_stats.csv     (1/3/5-yr survival per KM)
#   output/tables/*_rmst.csv           (RMST tables per KM)
#   output/data/cox_models.rds
#
# STATISTICAL NOTES:
#   - KM log-rank test: standard (equal weights). With n ≈ 147,000, p-values
#     are always < 0.001 and convey limited clinical information. Each figure
#     caption reports Schoenfeld PH test and RMST at 3 years (see 00_config.R).
#   - Cox model: strata(cohort) accounts for period effects without constraining
#     the baseline hazard across cohorts. tobacco and alcohol are excluded from
#     the primary model due to 100% missingness in SP hospitals (~40,700 cases).
#   - Immortal time bias: the "None" treatment group may include patients who
#     died before any treatment could begin; acknowledged as a study limitation.
# =============================================================================

message("\n=== 04. SURVIVAL ANALYSES — GLOBAL ===")

# Helper: filter + droplevels
sub <- function(data, ...) filter(data, ...) |> droplevels()

# Collect PH test results across all KM plots for supplementary table
ph_log <- list()

# =============================================================================
#  KAPLAN–MEIER CURVES
# =============================================================================

# ── 01. BY TREATMENT MODALITY ─────────────────────────────────────────────────
d <- sub(rhc, treatment %in% names(PAL_TREATMENT))

km_01 <- km_plot(
  Surv(years_fu, event) ~ treatment, d,
  title       = "Overall Survival by Treatment Modality",
  subtitle    = "HNSCC/SUS 2010\u20132023 \u2022 All anatomical sites",
  palette     = unname(PAL_TREATMENT[levels(d$treatment)]),
  export_stem = "01_km_treatment"
)
save_km(km_01, "01_km_treatment")
ph_log[["01_treatment"]] <- attr(km_01, "ph_p")

# ── 02. BY CLINICAL STAGE ─────────────────────────────────────────────────────
d <- sub(rhc, stage != "Unknown")

km_02 <- km_plot(
  Surv(years_fu, event) ~ stage, d,
  title       = "Overall Survival by Clinical Stage (TNM)",
  subtitle    = "HNSCC/SUS 2010\u20132023",
  palette     = unname(PAL_STAGE[levels(d$stage)]),
  export_stem = "02_km_stage"
)
save_km(km_02, "02_km_stage")
ph_log[["02_stage"]] <- attr(km_02, "ph_p")

# ── 03. BY ANATOMICAL SITE ────────────────────────────────────────────────────
# Note: C01 (base of tongue) is now correctly classified as Oropharynx.
d <- sub(rhc, site %in% SITES_MAIN)

km_03 <- km_plot(
  Surv(years_fu, event) ~ site, d,
  title       = "Overall Survival by Anatomical Site",
  subtitle    = "HNSCC/SUS 2010\u20132023 \u2022 Five primary sites",
  palette     = unname(PAL_SITE[SITES_MAIN]),
  export_stem = "03_km_site_all"
)
save_km(km_03, "03_km_site_all")
ph_log[["03_site"]] <- attr(km_03, "ph_p")

# ── 04. BY SITE — individual panels (each site vs. all others) ────────────────
plots_04 <- map(SITES_MAIN, function(s) {
  d <- rhc |>
    filter(!is.na(site)) |>
    mutate(grp = factor(if_else(site == s, s, "Other sites"),
                        levels = c(s, "Other sites")))
  km_mini(
    Surv(years_fu, event) ~ grp, d, s,
    palette      = c(PAL_SITE[s], "#BBBBBB"),
    legend_labs  = c(s, "Other sites")
  )
})

save_panel(
  plots_04, "04_km_site_panels",
  title    = "Overall Survival by Anatomical Site \u2014 HNSCC/SUS 2010\u20132023",
  subtitle = "Each panel: indicated site vs. all other sites",
  caption  = paste(CAPTION_BASE, "| Log-rank test | \u26a0 = PH assumption violated")
)

# ── 05. BY REGION OF RESIDENCE ────────────────────────────────────────────────
# Interpretation note: regional KM curves are confounded by referral bias.
# São Paulo and Rio de Janeiro receive the most complex national referrals
# (see script 08 referral network analysis). Apparent "Southeast paradox"
# (lower Southeast survival) reflects case-mix, not inferior care quality.
km_05 <- km_plot(
  Surv(years_fu, event) ~ region,
  sub(rhc, !is.na(region)),
  title       = "Overall Survival by Region of Residence",
  subtitle    = paste(
    "HNSCC/SUS 2010\u20132023 \u2022 Classified by patient home state (UF).",
    "\nCaution: regional differences are confounded by inter-state referral bias (see Methods)."
  ),
  palette     = unname(PAL_REGION),
  export_stem = "05_km_region"
)
save_km(km_05, "05_km_region")
ph_log[["05_region"]] <- attr(km_05, "ph_p")

# ── 06. TREATMENT IN ADVANCED STAGE (III/IV) ──────────────────────────────────
d <- sub(rhc, stage_group == "Advanced (III-IV)",
         treatment %in% c("CT+RT","RT alone","Surgery (+-adj)"))

km_06 <- km_plot(
  Surv(years_fu, event) ~ treatment, d,
  title       = "Overall Survival by Treatment \u2014 Advanced Stage (III/IV)",
  subtitle    = "HNSCC/SUS 2010\u20132023 \u2022 Restricted to stage III/IV cases",
  palette     = unname(PAL_TREATMENT[c("Surgery (+-adj)","CT+RT","RT alone")]),
  export_stem = "06_km_advanced_treatment"
)
save_km(km_06, "06_km_advanced_treatment")
ph_log[["06_adv_treatment"]] <- attr(km_06, "ph_p")

# ── 07. BY RACE / SKIN COLOR ──────────────────────────────────────────────────
# Interpretation note: the Black/Brown protective HR (~0.92) observed in the
# Cox model is likely driven by differential missingness from SP hospitals,
# which predominantly treat Black/Brown patients and have ~100% missing
# tobacco/alcohol data. Interpret race results with caution.
km_07 <- km_plot(
  Surv(years_fu, event) ~ race_group,
  sub(rhc, !is.na(race_group)),
  title       = "Overall Survival by Race/Skin Color",
  subtitle    = "HNSCC/SUS 2010\u20132023 \u2022 Self-reported per IBGE classification",
  palette     = c("#003C67","#E6A817","#7F8C8D"),
  export_stem = "07_km_race"
)
save_km(km_07, "07_km_race")
ph_log[["07_race"]] <- attr(km_07, "ph_p")

# ── 08. BY DIAGNOSIS COHORT ───────────────────────────────────────────────────
# xlim = 3: the 2020–2023 cohort has ≤4 years maximum follow-up at cutoff.
# Truncating at 3 years ensures all four cohorts are compared over equal
# observation time — otherwise the 2020–2023 curve would be artificially
# truncated and incomparable.
km_08 <- km_plot(
  Surv(years_fu, event) ~ cohort,
  sub(rhc, !is.na(cohort)),
  title       = "Temporal Trend in Survival by Diagnosis Cohort",
  subtitle    = "HNSCC/SUS \u2022 Follow-up truncated at 3 years for comparability across cohorts",
  palette     = c("#001E3C","#003C67","#0073C2","#7AA6DC"),
  xlim        = 3,
  break_by    = 0.5,
  tau_rmst    = 3,  # RMST at exactly 3 years matches the xlim
  export_stem = "08_km_cohort"
)
save_km(km_08, "08_km_cohort")
ph_log[["08_cohort"]] <- attr(km_08, "ph_p")

# ── 09a. BY TIME TO TREATMENT ─────────────────────────────────────────────────
# Methodological note (waiting time paradox): the non-significant HR for
# >90-day delay in the Cox model may reflect selection bias — patients treated
# later may be healthier (clinically operable) than those treated urgently
# (very advanced disease, poor PS). Interpret time-to-treatment effects
# cautiously in registry-based analyses.
km_09a <- km_plot(
  Surv(years_fu, event) ~ ttx_cat,
  sub(rhc, !is.na(ttx_cat)),
  title       = "Overall Survival by Time to Treatment Initiation",
  subtitle    = "HNSCC/SUS 2010\u20132023 \u2022 Brazilian Law 12.732/2012: target \u226460 days",
  palette     = c("#27AE60","#F39C12","#E74C3C","#6E2222"),
  export_stem = "09a_km_time_to_treatment"
)
save_km(km_09a, "09a_km_time_to_treatment")
ph_log[["09a_ttx"]] <- attr(km_09a, "ph_p")

# ── 09b. BY TOBACCO HISTORY ───────────────────────────────────────────────────
km_09b <- km_plot(
  Surv(years_fu, event) ~ tobacco,
  sub(rhc, !is.na(tobacco)),
  title       = "Overall Survival by Tobacco History",
  subtitle    = "HNSCC/SUS 2010\u20132023 \u2022 Excludes SP hospitals (100% missing)",
  palette     = c("#27AE60","#F39C12","#C0392B"),
  export_stem = "09b_km_tobacco"
)
save_km(km_09b, "09b_km_tobacco")
ph_log[["09b_tobacco"]] <- attr(km_09b, "ph_p")

# ── 09c. BY ALCOHOL HISTORY ───────────────────────────────────────────────────
km_09c <- km_plot(
  Surv(years_fu, event) ~ alcohol,
  sub(rhc, !is.na(alcohol)),
  title       = "Overall Survival by Alcohol History",
  subtitle    = "HNSCC/SUS 2010\u20132023 \u2022 Excludes SP hospitals (100% missing)",
  palette     = c("#27AE60","#F39C12","#C0392B"),
  export_stem = "09c_km_alcohol"
)
save_km(km_09c, "09c_km_alcohol")
ph_log[["09c_alcohol"]] <- attr(km_09c, "ph_p")

# ── 09d. COMPOSITE PANEL: Exposure × Treatment ────────────────────────────────
make_exposure_km <- function(data, exposure_var, exposure_levels, exposure_label) {
  map(exposure_levels, function(lvl) {
    d <- data |>
      filter(.data[[exposure_var]] == lvl,
             treatment %in% names(PAL_TREATMENT)) |>
      droplevels()
    if (nrow(d) < MIN_N_PANEL || n_distinct(d$treatment) < 2) return(NULL)
    labs <- gsub("^.*=", "", names(
      survfit(Surv(years_fu, event) ~ treatment, data = d)$strata
    ))
    km_mini(Surv(years_fu, event) ~ treatment, d,
            paste0(exposure_label, ": ", lvl),
            unname(PAL_TREATMENT[levels(d$treatment)]),
            labs)
  })
}

plots_09d <- c(
  make_exposure_km(rhc, "tobacco", TOBACCO_LEVELS, "Tobacco"),
  make_exposure_km(rhc, "alcohol", ALCOHOL_LEVELS, "Alcohol")
)

save_panel(
  plots_09d, "09d_panel_exposure_treatment",
  title    = "Survival by Treatment \u2014 Stratified by Tobacco and Alcohol Exposure",
  subtitle = "Row 1: Tobacco history | Row 2: Alcohol history \u2022 HNSCC/SUS 2010\u20132023",
  caption  = paste("Each panel: exposure level; curves: treatment modality | Log-rank |",
                   "\u26a0 = PH violated |", CAPTION_BASE),
  ncol = 3, w = 18, h = 14
)

# ── Export PH test log ────────────────────────────────────────────────────────
ph_table <- data.frame(
  figure       = names(ph_log),
  schoenfeld_p = round(unlist(ph_log), 4),
  ph_violated  = unlist(ph_log) < 0.05
)
write_csv(ph_table, "output/tables/ph_test_results.csv")
message("\n  PH test summary:")
print(ph_table)

# =============================================================================
#  MULTIVARIABLE COX PROPORTIONAL HAZARDS MODEL (PRIMARY)
# =============================================================================

message("\n  Fitting primary Cox model...")

# Eligibility: same exclusions applied consistently in sensitivity script (09).
# Variables excluded: tobacco, alcohol (see missingness note above).
rhc_cox <- rhc |>
  filter(
    stage_group != "Unknown",
    !is.na(sex),
    !is.na(region),
    treatment != "Unknown",
    !is.na(age_group),
    !is.na(site),
    !is.na(race_group)
  ) |>
  droplevels()

message("  Primary Cox N: ", format(nrow(rhc_cox), big.mark = ","))

# strata(cohort): allows baseline hazard to vary by period without constraining
# the proportional hazards assumption to hold across cohorts.
cox_primary <- coxph(
  Surv(years_fu, event) ~
    sex + age_group + race_group + region +
    stage_group + site + treatment + ttx_cat +
    strata(cohort),
  data = rhc_cox,
  ties = "efron"
)

# PH assumption for the primary Cox model
message("\n  Schoenfeld residuals test (primary Cox):")
zph_primary <- cox.zph(cox_primary)
print(zph_primary)
write_csv(
  as.data.frame(zph_primary$table) |>
    tibble::rownames_to_column("term") |>
    mutate(across(where(is.numeric), \(x) round(x, 4))),
  "output/tables/cox_primary_ph_test.csv"
)

# Formatted regression table
tbl_cox_primary <- tbl_regression(
  cox_primary,
  exponentiate = TRUE,
  label = list(
    sex         ~ "Sex",
    age_group   ~ "Age group",
    race_group  ~ "Race/skin color",
    region      ~ "Region of residence",
    stage_group ~ "Clinical stage",
    site        ~ "Anatomical site",
    treatment   ~ "Treatment modality",
    ttx_cat     ~ "Time to treatment"
  )
) |>
  bold_p(t = 0.05) |>
  bold_labels() |>
  modify_caption(
    "**Table 2.** Independent predictors of mortality — Multivariable Cox model"
  )

print(tbl_cox_primary)
tbl_cox_primary |>
  as_gt() |>
  gt::gtsave("output/tables/table2_cox_primary.html")

# Forest plot
p_forest <- ggforest(
  cox_primary,
  data      = rhc_cox,
  main      = "Predictors of Mortality — HNSCC/SUS (Primary Model)",
  fontsize  = 0.82,
  refLabel  = "Reference",
  noDigits  = 2
)
ggsave("output/figures/09e_cox_forest_primary.png", p_forest,
       width = 16, height = 13, dpi = 300, bg = "white")
message("  \u2713 Saved: 09e_cox_forest_primary.png")

# =============================================================================
#  SENSITIVITY COX (including tobacco and alcohol)
# =============================================================================

message("\n  Fitting sensitivity Cox model (with tobacco + alcohol)...")

# Note: this model runs on a different population (excludes SP hospitals with
# 100% missing tobacco/alcohol). It should be interpreted as a sensitivity
# analysis in the sub-population with complete exposure data, not as an
# extension of the primary model.
rhc_cox_sens <- rhc |>
  filter(
    stage_group != "Unknown",
    !is.na(sex),
    !is.na(region),
    treatment != "Unknown",
    !is.na(age_group),
    !is.na(site),
    !is.na(race_group),
    !is.na(tobacco),
    !is.na(alcohol)
  ) |>
  droplevels()

message("  Sensitivity model N: ", format(nrow(rhc_cox_sens), big.mark = ","),
        sprintf(" (%.1f%% of primary model)", nrow(rhc_cox_sens) / nrow(rhc_cox) * 100))

cox_sensitivity <- coxph(
  Surv(years_fu, event) ~
    sex + age_group + race_group + region +
    stage_group + site + treatment + ttx_cat +
    tobacco + alcohol + strata(cohort),
  data = rhc_cox_sens,
  ties = "efron"
)

tbl_cox_sens <- tbl_regression(
  cox_sensitivity, exponentiate = TRUE,
  label = list(
    sex         ~ "Sex",       age_group   ~ "Age group",
    race_group  ~ "Race",      region      ~ "Region",
    stage_group ~ "Stage",     site        ~ "Site",
    treatment   ~ "Treatment", ttx_cat     ~ "Time to treatment",
    tobacco     ~ "Tobacco",   alcohol     ~ "Alcohol"
  )
) |> bold_p() |> bold_labels() |>
  modify_caption(
    "**Supplementary Table S1.** Sensitivity Cox model with tobacco and alcohol"
  )
tbl_cox_sens |>
  as_gt() |>
  gt::gtsave("output/tables/s1_cox_sensitivity.html")

p_forest_sens <- ggforest(
  cox_sensitivity, data = rhc_cox_sens,
  main     = "Predictors of Mortality — Sensitivity Model (with Tobacco/Alcohol)",
  fontsize = 0.82, refLabel = "Reference", noDigits = 2
)
ggsave("output/figures/s1_cox_forest_sensitivity.png", p_forest_sens,
       width = 16, height = 14, dpi = 300, bg = "white")
message("  \u2713 Saved: s1_cox_forest_sensitivity.png")

# =============================================================================
#  EXPORT COX MODELS
# =============================================================================

saveRDS(
  list(
    primary      = cox_primary,
    sensitivity  = cox_sensitivity,
    data_primary = rhc_cox,
    data_sens    = rhc_cox_sens
  ),
  "output/data/cox_models.rds"
)

message("\n  Survival analyses complete.")
message("  PH tests : output/tables/ph_test_results.csv")
message("  RMST     : output/tables/*_rmst.csv")
message("  Cox models: output/data/cox_models.rds")
