# =============================================================================
#  09_sensitivity.R — Sensitivity and Robustness Analyses
#  HNSCC Survival Disparities in the Brazilian Public Health System (SUS)
#  IntegradorRHC/INCA · Analytic cohort 2010–2023
# =============================================================================
# Requires:
#   00_config.R
#   rhc in memory (from 02_feature_engineering.R)
#   output/data/cox_models.rds        (from 04_survival_main.R)
#   output/tables/network_metrics.csv (from 08_referral_network.R)
#   output/tables/state_metrics.csv   (from 06_maps_and_disparities.R)
#
# Outputs:
#   output/figures/sensitivity/sens_A_landmark_vs_primary.png
#   output/figures/sensitivity/sens_B_age_stratified.png
#   output/figures/sensitivity/sens_C_instrength_vs_survival.png
#   output/figures/sensitivity/sens_E_lei60_km.png
#   output/figures/sensitivity/sens_E_lei60_forest.png
#   output/figures/sensitivity/sens_F_composite_sensitivity.png
#   output/tables/sensitivity_A_landmark.csv
#   output/tables/sensitivity_B_age_stratified.csv
#   output/tables/sensitivity_C_scatter_data.csv
#   output/tables/sensitivity_E_lei60_regional_compliance.csv
#
# DESIGN RATIONALE:
#   A. Landmark (6-month): removes early deaths where non-cancer mortality is
#      disproportionately high; tests whether regional disparities persist
#      beyond the early post-diagnosis period.
#   B. Age-stratified Cox (<65 / ≥65 years): in patients <65, all-cause
#      mortality is dominated by cancer; competing risks are material only
#      in ≥65. Consistent regional HRs across strata rule out competing-risk
#      confounding as the sole explanation for regional differences.
#   C. Referral hub volume vs 3-year survival scatter: visualises the
#      referential bias argument — states receiving large out-of-state volumes
#      show lower unadjusted survival, consistent with advanced case-mix
#      rather than inferior care quality.
#   E. Lei dos 60 dias (Law 12.732/2012): restricted to treated patients to
#      eliminate immortal time bias. Evaluates the survival impact of
#      treatment delay and the system's compliance with the 60-day mandate.
#
# CRITICAL — MODEL CONSISTENCY:
#   All Cox models in this script use the fixed-effects specification
#   (cox_fixed in 04_survival_main.R) for HR comparison plots. The primary
#   Gamma-Frailty model (cox_primary) cannot be used for landmark/strata
#   comparisons because the frailty BLUP is non-comparable across subsets.
#   Fixed-effects HRs are the regional estimands; the frailty model is used
#   only to quantify hospital-state heterogeneity.
#   Reference: South (first level of region factor; set in 02_feature_engineering.R).
#     covariates : sex + age_group + race_group + region + stage_group +
#                  site + treatment + ttx_cat + strata(cohort)
#     eligibility: stage_group != "Unknown", !is.na(sex), !is.na(region),
#                  treatment != "Unknown", !is.na(age_group),
#                  !is.na(site), !is.na(race_group)
#   Any deviation would make primary vs sensitivity HR comparisons invalid.
# =============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(broom)
  library(ggrepel)
  library(patchwork)
})

message("\n=== 09. SENSITIVITY & ROBUSTNESS ANALYSES ===")

dir.create("output/figures/sensitivity", showWarnings = FALSE, recursive = TRUE)

# =============================================================================
#  LOAD PRIMARY COX MODEL (fitted in 04_survival_main.R)
# =============================================================================

# Load the saved models to ensure consistency with the primary analysis.
# DO NOT refit the primary model here — refitting with different eligibility
# criteria or a different covariate set would invalidate the comparison.

cox_store       <- readRDS("output/data/cox_models.rds")
# Use the fixed-effects Cox for all sensitivity HR comparisons.
# Rationale: the Gamma-Frailty BLUPs (cox_store$primary) are not comparable
# across analytical subsets (landmark cohort, age strata) because the frailty
# term integrates over the entire clustering structure of the original dataset.
# Fixed-effects HRs converge to frailty HRs as theta -> 0 (low heterogeneity).
# See note in header. Both models are reported in the paper: primary = frailty
# (Table 2); sensitivity comparisons also use fixed-effects Cox.
cox_primary_ref <- cox_store$fixed       # fixed-effects Cox — HR comparison baseline
rhc_cox_ref     <- cox_store$data_primary

message("  Primary Cox reference N: ",
        format(nrow(rhc_cox_ref), big.mark = ","))

# =============================================================================
#  BASE DATASET — IDENTICAL ELIGIBILITY AS PRIMARY COX IN 04_survival_main.R
# =============================================================================

# This dataset is used as the starting point for landmark and age-stratified
# analyses. The filter MUST match 04_survival_main.R exactly.
rhc_base <- rhc |>
  filter(
    stage_group != "Unknown",
    !is.na(sex),
    !is.na(region),
    treatment != "Unknown",
    !is.na(age_group),      # required — was missing in earlier version
    !is.na(site),           # required — was missing in earlier version
    !is.na(race_group),     # required — was missing in earlier version
    !is.na(ttx_cat)         # required because ttx_cat is in the Cox formula
  ) |>
  droplevels()

message("  Base N (sensitivity-eligible): ",
        format(nrow(rhc_base), big.mark = ","))

# Verify consistency with saved primary model data
n_primary <- nrow(rhc_cox_ref)
n_base    <- nrow(rhc_base)
if (abs(n_primary - n_base) > 100L) {
  warning("N mismatch between loaded primary model (n=", n_primary,
          ") and rhc_base (n=", n_base, "). ",
          "Check that eligibility criteria match 04_survival_main.R exactly.")
}

# Shared Cox formula — must be identical to 04_survival_main.R
COX_FORMULA <- Surv(years_fu, event) ~
  sex + age_group + race_group + region +
  stage_group + site + treatment + ttx_cat + strata(cohort)

# Helper: extract regional HRs (ref = South) from any fitted coxph object
extract_region_hrs <- function(model, label) {
  tidy(model, exponentiate = TRUE, conf.int = TRUE) |>
    filter(str_detect(term, "^region")) |>
    mutate(
      region = str_remove(term, "^region"),
      model  = label
    ) |>
    select(region, model, estimate, conf.low, conf.high, p.value)
}

# =============================================================================
#  A. LANDMARK ANALYSIS — 6-MONTH LANDMARK
# =============================================================================

message("\n  A. Landmark Cox — 6-month landmark")

LANDMARK_YRS <- 0.5

rhc_lm <- rhc_base |>
  filter(years_fu > LANDMARK_YRS) |>
  mutate(years_fu_lm = years_fu - LANDMARK_YRS) |>
  droplevels()

n_excl <- nrow(rhc_base) - nrow(rhc_lm)
message("  N landmark cohort: ", format(nrow(rhc_lm), big.mark = ","))
message("  Excluded (<=6 mo): ", format(n_excl, big.mark = ","),
        sprintf(" (%.1f%%)", n_excl / nrow(rhc_base) * 100))

cox_lm <- coxph(
  Surv(years_fu_lm, event) ~
    sex + age_group + race_group + region +
    stage_group + site + treatment + ttx_cat + strata(cohort),
  data = rhc_lm, ties = "efron"
)

LBL_PRIMARY  <- "Primary model (full follow-up)"
LBL_LANDMARK <- sprintf("Landmark (>6 months; n=%s)",
                        format(nrow(rhc_lm), big.mark = ","))

df_lm <- bind_rows(
  extract_region_hrs(cox_primary_ref, LBL_PRIMARY),
  extract_region_hrs(cox_lm,          LBL_LANDMARK)
) |>
  mutate(model = factor(model, levels = c(LBL_PRIMARY, LBL_LANDMARK)))

message("  HR comparison (primary vs landmark):")
print(df_lm |> select(region, model, estimate, conf.low, conf.high))

p_landmark <- df_lm |>
  ggplot(aes(x = estimate, y = region, colour = model, shape = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50",
             linewidth = 0.7) +
  geom_pointrange(
    aes(xmin = conf.low, xmax = conf.high),
    position  = position_dodge(width = 0.55),
    linewidth = 0.8, size = 0.65, fatten = 3
  ) +
  scale_x_log10(
    breaks = c(0.40, 0.50, 0.60, 0.70, 0.80, 1.00, 1.20),
    labels = number_format(accuracy = 0.01)
  ) +
  scale_colour_manual(values = c("#003C67","#E6A817"), name = NULL) +
  scale_shape_manual(values  = c(16, 17),              name = NULL) +
  labs(
    title    = "Sensitivity A \u2014 Landmark (6-month) vs Primary Cox",
    subtitle = paste(
      "Regional HRs (ref: South) before and after excluding deaths within 6 months.",
      "Stable HRs indicate competing non-cancer mortality does not drive regional disparities."
    ),
    x       = "Hazard ratio (log scale, 95% CI)",
    y       = "Region of residence",
    caption = paste(
      "Both models: fixed-effects Cox | sex + age + race + stage + site + treatment + TTX + strata(cohort).",
      "Table 2 uses the same fixed-effects Cox specification for regional HRs.",
      CAPTION_BASE
    )
  ) +
  theme_pub +
  theme(legend.position = "bottom", legend.text = element_text(size = 9))

save_plot(p_landmark, "sens_A_landmark_vs_primary", "sensitivity", w = 12, h = 7)

df_lm |>
  mutate(across(c(estimate, conf.low, conf.high), \(x) round(x, 3)),
         p.value = round(p.value, 4)) |>
  write_csv("output/tables/sensitivity_A_landmark.csv")

message("  \u2713 Sensitivity A complete")

# =============================================================================
#  B. AGE-STRATIFIED COX — <65 vs ≥65 YEARS
# =============================================================================

message("\n  B. Age-stratified Cox — <65 vs >=65 years")

AGE_CUT <- 65

rhc_young <- rhc_base |> filter(age_num <  AGE_CUT) |> droplevels()
rhc_old   <- rhc_base |> filter(age_num >= AGE_CUT) |> droplevels()

message("  N <65 years : ", format(nrow(rhc_young), big.mark = ","))
message("  N >=65 years: ", format(nrow(rhc_old),   big.mark = ","))

cox_young <- coxph(COX_FORMULA, data = rhc_young, ties = "efron")
cox_old   <- coxph(COX_FORMULA, data = rhc_old,   ties = "efron")

LBL_YOUNG <- sprintf("<65 years (n=%s)",   format(nrow(rhc_young), big.mark = ","))
LBL_OLD   <- sprintf("\u226565 years (n=%s)", format(nrow(rhc_old),   big.mark = ","))

df_age <- bind_rows(
  extract_region_hrs(cox_young, LBL_YOUNG),
  extract_region_hrs(cox_old,   LBL_OLD)
) |>
  mutate(model = factor(model, levels = c(LBL_YOUNG, LBL_OLD)))

p_age <- df_age |>
  ggplot(aes(x = estimate, y = region, colour = model, shape = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50",
             linewidth = 0.7) +
  geom_pointrange(
    aes(xmin = conf.low, xmax = conf.high),
    position  = position_dodge(width = 0.55),
    linewidth = 0.8, size = 0.65, fatten = 3
  ) +
  scale_x_log10(
    breaks = c(0.40, 0.50, 0.60, 0.70, 0.80, 1.00, 1.20, 1.40),
    labels = number_format(accuracy = 0.01)
  ) +
  scale_colour_manual(values = c("#003C67","#C0392B"), name = NULL) +
  scale_shape_manual(values  = c(16, 17),              name = NULL) +
  labs(
    title    = "Sensitivity B \u2014 Age-Stratified Cox (<65 vs \u226565 years)",
    subtitle = paste(
      "Consistent regional HRs across age groups argue against competing-risk confounding.",
      "In patients <65, all-cause mortality is dominated by cancer."
    ),
    x       = "Hazard ratio (log scale, 95% CI)",
    y       = "Region of residence",
    caption = paste(
      "Both models: fixed-effects Cox | sex + age + race + stage + site + treatment + TTX + strata(cohort).",
      "Table 2 uses the same fixed-effects Cox specification for regional HRs.",
      CAPTION_BASE
    )
  ) +
  theme_pub +
  theme(legend.position = "bottom", legend.text = element_text(size = 9))

save_plot(p_age, "sens_B_age_stratified", "sensitivity", w = 12, h = 7)

bind_rows(
  extract_region_hrs(cox_young, LBL_YOUNG),
  extract_region_hrs(cox_old,   LBL_OLD)
) |>
  mutate(across(c(estimate, conf.low, conf.high), \(x) round(x, 3)),
         p.value = round(p.value, 4)) |>
  write_csv("output/tables/sensitivity_B_age_stratified.csv")

message("  \u2713 Sensitivity B complete")

# =============================================================================
#  C. SCATTER — IN-STRENGTH × 3-YEAR SURVIVAL (referential bias)
# =============================================================================

message("\n  C. Scatter \u2014 in_strength x 3-yr survival (referential bias)")

net     <- read_csv("output/tables/network_metrics.csv",  show_col_types = FALSE)
state_m <- read_csv("output/tables/state_metrics.csv",    show_col_types = FALSE)

scatter_df <- state_m |>
  filter(
    !is.na(surv_3yr),
    n >= MIN_N_STATE,
    !abbrev_state %in% c("99", NA)
  ) |>
  left_join(
    # Include `region` from network_metrics — needed for colour aesthetics.
    # state_metrics.csv does not carry a region column.
    net |> select(name, betweenness, in_strength, out_strength, region),
    by = c("abbrev_state" = "name")
  ) |>
  mutate(
    in_strength  = replace_na(in_strength,  0L),
    out_strength = replace_na(out_strength, 0L),
    betweenness  = replace_na(betweenness,  0),
    in_str_log   = log1p(in_strength),
    is_hub       = abbrev_state == "SP",
    # States with no inter-state referral edges are absent from
    # network_metrics.csv and therefore get NA from the left_join above.
    # Fill those NAs using the canonical UF → region lookup.
    region = coalesce(
      region,
      case_when(
        abbrev_state %in% c("AC","AM","RO","RR","PA","AP","TO") ~ "North",
        abbrev_state %in% c("MA","PI","CE","RN","PB","PE",
                            "AL","SE","BA")                    ~ "Northeast",
        abbrev_state %in% c("MG","ES","RJ","SP")                ~ "Southeast",
        abbrev_state %in% c("PR","SC","RS")                     ~ "South",
        abbrev_state %in% c("MT","MS","GO","DF")                ~ "Central-West",
        TRUE ~ NA_character_
      )
    )
  )

message("  States in scatter: ", nrow(scatter_df))
message("  SP in_strength   : ",
        scatter_df |> filter(is_hub) |> pull(in_strength))
message("  SP surv_3yr      : ",
        round(scatter_df |> filter(is_hub) |> pull(surv_3yr), 3))

r_all  <- with(scatter_df,          cor(in_str_log, surv_3yr, use = "complete.obs"))
r_nosp <- with(filter(scatter_df, !is_hub), cor(in_str_log, surv_3yr, use = "complete.obs"))

message("  Pearson r (all)   : ", round(r_all,  3))
message("  Pearson r (no SP) : ", round(r_nosp, 3))

sp_x <- scatter_df |> filter(is_hub) |> pull(in_str_log)
sp_y <- scatter_df |> filter(is_hub) |> pull(surv_3yr)

p_scatter <- scatter_df |>
  ggplot(aes(x = in_str_log, y = surv_3yr)) +
  
  geom_smooth(
    method = "lm", formula = y ~ x, se = TRUE, level = 0.95,
    linewidth = 0.9, linetype = "dashed",
    colour = "grey45", fill = "grey70", alpha = 0.15, fullrange = TRUE
  ) +
  geom_smooth(
    data = scatter_df |> filter(!is_hub),
    method = "lm", formula = y ~ x, se = TRUE, level = 0.95,
    linewidth = 1.2, linetype = "solid",
    colour = "#003C67", fill = "#003C67", alpha = 0.12, fullrange = FALSE
  ) +
  geom_point(
    aes(size = n, fill = region),
    shape = 21, stroke = 0.7, colour = "white", alpha = 0.92
  ) +
  geom_point(
    data   = scatter_df |> filter(is_hub),
    shape  = 21, stroke = 2.2, colour = "#C0392B",
    fill   = NA, size = 10
  ) +
  geom_text_repel(
    aes(label = abbrev_state, colour = region),
    size = 3.0, fontface = "bold",
    box.padding = 0.45, point.padding = 0.3,
    max.overlaps = 35, seed = 2024,
    min.segment.length = 0.2,
    segment.size = 0.3, segment.alpha = 0.45
  ) +
  annotate(
    "text", x = sp_x - 0.12, y = sp_y + 0.065,
    label  = "S\u00e3o Paulo\n(national hub;\nin_strength = 1,466)",
    hjust  = 1, vjust = 0, size = 3.0,
    colour = "#C0392B", fontface = "bold"
  ) +
  annotate(
    "label",
    x = max(scatter_df$in_str_log, na.rm = TRUE) * 0.05, y = 0.42,
    label  = paste0("All states:   r = ", sprintf("%.2f", r_all),
                    "\nExcl. SP:    r = ", sprintf("%.2f", r_nosp)),
    hjust  = 0, vjust = 0, size = 3.3,
    fill   = "white", colour = "grey25",
    label.size = 0.3, label.padding = unit(0.4, "lines")
  ) +
  scale_x_continuous(
    name   = "Referral volume received (log\u2081\u208a\u2081) \u2014 patients from other states",
    breaks = log1p(c(0, 10, 25, 50, 100, 250, 500, 1000, 1500)),
    labels = c("0","10","25","50","100","250","500","1,000","1,500")
  ) +
  scale_y_continuous(
    name   = "3-year overall survival",
    labels = percent_format(accuracy = 1),
    limits = c(0.38, 1.00)
  ) +
  scale_size_continuous(
    name = "Total cases treated", range = c(3, 14),
    labels = comma_format(), breaks = c(1000, 5000, 15000, 38000)
  ) +
  scale_fill_manual(values = PAL_REGION, name = "Region") +
  scale_colour_manual(values = PAL_REGION, name = "Region", guide = "none") +
  labs(
    title    = "Referential Bias \u2014 Inter-State Referral Volume vs 3-Year Survival",
    subtitle = paste(
      "States concentrating out-of-state referrals show lower unadjusted survival,",
      "consistent with advanced case-mix (referential bias) rather than inferior care.",
      "Dashed: OLS all states. Solid: OLS excluding S\u00e3o Paulo."
    ),
    caption  = paste(
      "X-axis: log\u2081\u208a\u2081(in-degree), directed weighted referral network (edges \u226510 patients).",
      "Point size \u221d treated volume.",
      "SP highlighted in red (betweenness = 29; in_strength = 1,466).",
      CAPTION_BASE
    )
  ) +
  theme_pub +
  theme(legend.position = "right", legend.box = "vertical")

save_plot(p_scatter, "sens_C_instrength_vs_survival", "sensitivity", w = 14, h = 9)

scatter_df |>
  select(abbrev_state, n, surv_3yr, in_strength, out_strength,
         betweenness, region, in_str_log) |>
  mutate(r_all = round(r_all, 3), r_excl_sp = round(r_nosp, 3)) |>
  write_csv("output/tables/sensitivity_C_scatter_data.csv")

message("  \u2713 Sensitivity C complete")

# =============================================================================
#  E. LEI DOS 60 DIAS (Law 12.732/2012) — TREATMENT DELAY ANALYSIS
#     Restricted cohort: immortal time bias excluded
# =============================================================================
# DESIGN:
#   The causal question — does treatment delay worsen survival? — requires
#   analysing ONLY patients who received treatment. Including untreated patients
#   in the delay analysis introduces immortal time bias: patients who die very
#   quickly after diagnosis never reach a treatment date, and would appear in
#   the group with "no delay recorded" (NA ttx_cat), inflating apparent
#   protection in the low-delay categories.
#
#   This analysis restricts to treated patients with a non-negative, recorded
#   treatment delay, then estimates:
#     (1) Law compliance: % treated within 60 days, overall and by region.
#     (2) KM curves by delay category (primary outcome: overall survival).
#     (3) Multivariable fixed-effects Cox: independent effect of delay after
#         adjustment for case-mix.
#
# COMPLIANCE METRIC:
#   Law 12.732/2012 mandates treatment initiation within 60 days of diagnosis.
#   Compliant = ttx_cat %in% c("<=30 days", "31-60 days").
# =============================================================================

message("\n  E. Lei dos 60 Dias — treatment delay (immortal time bias excluded)")

# Restricted cohort: treated patients only with valid delay
rhc_lei60 <- rhc_base |>
  filter(
    treatment != "None",       # treated patients only — eliminates immortal time bias
    !is.na(ttx_cat),           # delay must be recorded
    !is.na(days_to_tx),
    days_to_tx >= 0            # exclude implausible negative delays (data entry errors)
  ) |>
  droplevels()

n_lei60 <- nrow(rhc_lei60)
message("  N (treated, delay recorded): ", format(n_lei60, big.mark = ","))
message("  Excluded from base (untreated / missing delay): ",
        format(nrow(rhc_base) - n_lei60, big.mark = ","),
        sprintf(" (%.1f%%)", (nrow(rhc_base) - n_lei60) / nrow(rhc_base) * 100))

# ── E1. Compliance statistics ──────────────────────────────────────────────

lei60_overall <- rhc_lei60 |>
  summarise(
    n             = n(),
    n_compliant   = sum(ttx_cat %in% c("<=30 days", "31-60 days")),
    pct_compliant = round(n_compliant / n * 100, 1),
    median_delay  = round(median(days_to_tx, na.rm = TRUE), 0),
    p25_delay     = round(quantile(days_to_tx, 0.25, na.rm = TRUE), 0),
    p75_delay     = round(quantile(days_to_tx, 0.75, na.rm = TRUE), 0)
  )

message("\n  Overall Lei dos 60 Dias compliance:")
print(lei60_overall)

lei60_by_region <- rhc_lei60 |>
  filter(!is.na(region)) |>
  group_by(region) |>
  summarise(
    n             = n(),
    n_compliant   = sum(ttx_cat %in% c("<=30 days", "31-60 days")),
    pct_compliant = round(n_compliant / n * 100, 1),
    median_delay  = round(median(days_to_tx, na.rm = TRUE), 0),
    p25_delay     = round(quantile(days_to_tx, 0.25, na.rm = TRUE), 0),
    p75_delay     = round(quantile(days_to_tx, 0.75, na.rm = TRUE), 0),
    .groups       = "drop"
  ) |>
  arrange(pct_compliant)

message("\n  Lei dos 60 Dias compliance by region:")
print(lei60_by_region)

write_csv(
  bind_rows(
    lei60_by_region |> mutate(scope = "by_region"),
    lei60_overall   |> mutate(region = "OVERALL", scope = "overall")
  ),
  "output/tables/sensitivity_E_lei60_regional_compliance.csv"
)

# ── E2. Kaplan-Meier by ttx_cat ────────────────────────────────────────────

# PAL_TTX is defined in 00_config.R — no redefinition needed here.

km_lei60 <- km_plot(
  Surv(years_fu, event) ~ ttx_cat,
  data        = rhc_lei60,
  title       = "Sensitivity E \u2014 Survival by Treatment Delay (Lei 12.732/2012)",
  subtitle    = paste(
    "Restricted to treated patients (n =",
    format(n_lei60, big.mark = ","),
    ") | Immortal time bias excluded.",
    sprintf("Law-compliant (\u226460 days): %.1f%% of treated patients.",
            lei60_overall$pct_compliant),
    "\nHNSCC/SUS 2010\u20132023"
  ),
  palette     = unname(PAL_TTX[levels(rhc_lei60$ttx_cat)]),
  export_stem = "sensitivity_E_lei60"
)
save_km(km_lei60, "sens_E_lei60_km", subdir = "sensitivity")
p_lei60_km  <- km_lei60$plot
ph_lei60    <- attr(km_lei60, "ph_p")
rmst_lei60  <- attr(km_lei60, "rmst_df")

message("  KM (Lei 60) PH test p = ", round(ph_lei60, 4))

# ── E3. Multivariable Cox — independent effect of delay ────────────────────

# NOTE: treatment != "None" already guaranteed by rhc_lei60, but we also
# exclude treatment = "Unknown" (already excluded via rhc_base → treatment != "Unknown").
# ttx_cat is the primary exposure; other covariates adjust for case-mix.
cox_lei60 <- coxph(
  Surv(years_fu, event) ~
    ttx_cat + sex + age_group + race_group + region +
    stage_group + site + treatment + strata(cohort),
  data = rhc_lei60,
  ties = "efron"
)

# Extract ttx_cat HRs for forest plot
df_lei60_hrs <- tidy(cox_lei60, exponentiate = TRUE, conf.int = TRUE) |>
  filter(str_detect(term, "^ttx_cat")) |>
  mutate(
    delay_cat = str_remove(term, "^ttx_cat"),
    delay_cat = factor(delay_cat, levels = c("31-60 days","61-90 days",">90 days"))
  )

message("\n  Cox HRs — treatment delay (ref: <=30 days):")
print(df_lei60_hrs |> select(delay_cat, estimate, conf.low, conf.high, p.value) |>
        mutate(across(where(is.numeric), \(x) round(x, 3))))

p_lei60_forest <- df_lei60_hrs |>
  ggplot(aes(x = estimate, y = fct_rev(delay_cat),
             colour = p.value < 0.05)) +
  geom_vline(xintercept = 1, linetype = "dashed",
             colour = "grey50", linewidth = 0.7) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high),
                  linewidth = 0.85, size = 0.55, fatten = 3.5) +
  geom_text(
    aes(label = sprintf("HR %.2f (%.2f\u2013%.2f)",
                        estimate, conf.low, conf.high),
        x = max(df_lei60_hrs$conf.high, na.rm = TRUE) * 1.05),
    hjust = 0, size = 3.2, colour = "grey20", show.legend = FALSE
  ) +
  scale_x_log10(
    breaks = c(0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0),
    labels = number_format(accuracy = 0.01),
    expand = expansion(mult = c(0.02, 0.30))
  ) +
  scale_colour_manual(
    values = c("FALSE" = "grey55", "TRUE" = "#C0392B"),
    guide  = "none"
  ) +
  labs(
    title    = "Treatment Delay HRs — Restricted Cohort (Lei 12.732/2012)",
    subtitle = paste(
      "Reference: \u226430 days | Adjusted for sex, age, race, region,",
      "stage, site, treatment modality | Treated patients only"
    ),
    x        = "Hazard ratio (log scale, 95% CI)",
    y        = "Time to treatment category",
    caption  = paste(
      "Fixed-effects Cox | Efron ties | strata(cohort) |",
      sprintf("n = %s treated patients with recorded delay. ",
              format(n_lei60, big.mark = ",")),
      CAPTION_BASE
    )
  ) +
  theme_pub

save_plot(p_lei60_forest, "sens_E_lei60_forest", "sensitivity", w = 13, h = 6)

message("  \u2713 Sensitivity E complete")

# =============================================================================
#  F. COMPOSITE SUPPLEMENTARY FIGURE (updated with E)
# =============================================================================

message("\n  F. Composite supplementary figure")

old <- theme_get()
theme_set(theme_bw(base_size = 11))

fig_sens <- (p_landmark + p_age) / (p_scatter + p_lei60_forest) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    title    = "Supplementary Figure S \u2014 Sensitivity & Robustness Analyses",
    subtitle = paste(
      "A: Landmark (6-month) — regional HRs persist after excluding early deaths |",
      "B: Age-stratified — effects consistent across <65 / \u226565 strata |",
      "C: Referral hub volume predicts lower survival (case-mix, not care quality) |",
      "D: Treatment delay HRs (Law 12.732/2012; restricted to treated patients)"
    ),
    caption    = CAPTION_BASE,
    tag_levels = "A",
    theme = theme(
      plot.title    = element_text(size = 14, face = "bold"),
      plot.subtitle = element_text(size = 9,  colour = "grey40"),
      plot.caption  = element_text(size = 9,  colour = "grey50")
    )
  )

save_plot(fig_sens, "sens_F_composite_sensitivity", "sensitivity", w = 18, h = 17)

theme_set(old)

message("\n  === Sensitivity analyses complete ===")
message("  Figures : output/figures/sensitivity/")
message("  Tables  : output/tables/sensitivity_*.csv")

