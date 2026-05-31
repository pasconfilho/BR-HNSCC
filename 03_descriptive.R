# =============================================================================
#  03_descriptive.R — Table 1 and Descriptive Statistics
#  HNSCC Survival Disparities in the Brazilian Public Health System (SUS)
#  IntegradorRHC/INCA · Analytic cohort 2010–2023
# =============================================================================
# Requires: 00_config.R, rhc in memory (from 02_feature_engineering.R)
# Outputs:
#   output/tables/table1.html
#   output/tables/global_survival_stats.csv   (1/3/5-yr rates + RMST)
#   output/figures/00_referral_bubble_matrix.png
#   output/figures/00b_stage_by_region.png
#
# NOTE — MISSINGNESS IN TABLE 1:
#   missing = "ifany" is used so that tobacco and alcohol missing counts appear
#   explicitly in the table. This is methodologically important: the ~40,700
#   missing tobacco/alcohol records from SP hospitals are a key study limitation
#   and should not be hidden from readers.
# =============================================================================

message("\n=== 03. DESCRIPTIVE ANALYSES ===")

# =============================================================================
#  TABLE 1 — COHORT CHARACTERISTICS
# =============================================================================

message("  Building Table 1...")

table1 <- rhc |>
  select(
    sex, age_group, race_group, region, education_group,
    tobacco, alcohol,
    site, stage, treatment, tx_adequate, ttx_cat, cohort,
    event, years_fu, referral, dx_basis
  ) |>
  tbl_summary(
    # missing = "ifany": shows missing count as a separate row for each
    # variable that has any missing data. Critical for tobacco/alcohol where
    # missingness is systematic (SP hospitals) and scientifically relevant.
    # tx_adequate is NA for unknown stage or non-standard sites (cannot be
    # assessed); this is also shown explicitly to readers.
    missing         = "ifany",
    missing_text    = "Missing / not assessable",
    label = list(
      sex             ~ "Sex",
      age_group       ~ "Age group",
      race_group      ~ "Race/skin color",
      region          ~ "Region of residence",
      education_group ~ "Education level",
      tobacco         ~ "Tobacco history",
      alcohol         ~ "Alcohol history",
      site            ~ "Anatomical site",
      stage           ~ "Clinical stage (TNM)",
      treatment       ~ "Treatment modality",
      tx_adequate     ~ "ESMO-concordant treatment",
      ttx_cat         ~ "Time to treatment initiation",
      cohort          ~ "Diagnosis cohort",
      event           ~ "Registered death (all-cause)",
      years_fu        ~ "Follow-up duration (years)",
      referral        ~ "Referral source",
      dx_basis        ~ "Diagnostic basis"
    ),
    statistic = list(
      all_continuous()  ~ "{median} ({p25}\u2013{p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(all_continuous() ~ 2)
  ) |>
  bold_labels() |>
  modify_caption(
    "**Table 1.** Cohort characteristics \u2014 HNSCC/SUS 2010\u20132023 (N = {N})"
  ) |>
  modify_footnote(
    everything() ~ paste(
      "Values are median (IQR) for continuous variables and n (%) for categorical.",
      "RT: Radiotherapy. CT: Chemotherapy.",
      "Time to treatment: days from index date to first treatment initiation.",
      "Missing tobacco/alcohol predominantly from S\u00e3o Paulo hospitals",
      "(systematic non-reporting, ~100% missing) \u2014 see Methods and Supplementary Table S1.",
      "Missing race/color: self-report not collected at all hospitals.",
      "ICD-O/3 site classification: C01 (base of tongue) classified as Oropharynx.",
      "ESMO-concordant treatment (tx_adequate): defined per ESMO Clinical Practice",
      "Guidelines by site and stage group (Gr\u00e9goire et al. 2021; Lefebvre et al. 2020;",
      "Chan et al. 2021). Not assessable for unknown stage, non-standard or other sites.",
      "Region reference category for Cox models: South."
    )
  )

print(table1)
table1 |>
  as_gt() |>
  gt::gtsave("output/tables/table1.html")

message("  Table 1 saved: output/tables/table1.html")

# =============================================================================
#  GLOBAL SURVIVAL SUMMARY (1-, 3-, 5-year rates + RMST)
# =============================================================================

message("\n  Global survival estimates...")

km_all    <- survfit(Surv(years_fu, event) ~ 1, data = rhc)

# Survival at landmark times
s_times   <- summary(km_all, times = c(1, 3, 5), extend = TRUE)
surv_global <- data.frame(
  year_fu = s_times$time,
  surv    = round(s_times$surv,   3),
  lower   = round(s_times$lower,  3),
  upper   = round(s_times$upper,  3),
  n_risk  = s_times$n.risk,
  n_event = s_times$n.event
)
print(surv_global)

# RMST at 3 years (primary time horizon)
rmst_3 <- tryCatch({
  sm <- summary(km_all, rmean = RMST_TAU)
  sprintf("%.3f yr (SE %.3f)", sm$table["rmean"], sm$table["se(rmean)"])
}, error = function(e) "unavailable")

message(sprintf("  RMST at %d years: %s", RMST_TAU, rmst_3))

# Export
surv_global$rmst_3yr <- rmst_3
write_csv(surv_global, "output/tables/global_survival_stats.csv")
message("  Saved: output/tables/global_survival_stats.csv")

# =============================================================================
#  REFERRAL BUBBLE MATRIX
# =============================================================================

message("\n  Building referral bubble matrix...")

referral_flows <- rhc |>
  filter(!is.na(region), !is.na(region_hospital), treated_away) |>
  count(region_origin = region, region_hospital, name = "n_patients") |>
  group_by(region_origin) |>
  mutate(pct = n_patients / sum(n_patients))

p_referral <- referral_flows |>
  ggplot(aes(x = region_hospital, y = region_origin,
             size = n_patients, color = region_origin)) +
  geom_point(alpha = 0.85) +
  geom_text(aes(label = comma(n_patients)),
            size = 3, color = "white", fontface = "bold") +
  scale_size_continuous(
    name   = "Referred patients",
    range  = c(6, 28),
    labels = comma
  ) +
  scale_color_manual(values = PAL_REGION, guide = "none") +
  scale_x_discrete(position = "top") +
  labs(
    title    = "Inter-Regional Referral Flow \u2014 HNSCC/SUS",
    subtitle = paste(
      "Patients treated outside their region of residence.",
      "Row = patient home region | Column = treating hospital region.",
      "\nSize \u221d patients referred. Only inter-regional transfers shown."
    ),
    x       = "Region of treating hospital",
    y       = "Region of patient residence",
    caption = CAPTION_BASE
  ) +
  theme_pub

save_plot(p_referral, "00_referral_bubble_matrix", w = 12, h = 7)

# =============================================================================
#  STAGE DISTRIBUTION BY REGION
# =============================================================================

p_stage_region <- rhc |>
  filter(!is.na(region), stage != "Unknown") |>
  count(region, stage) |>
  group_by(region) |>
  mutate(pct = n / sum(n)) |>
  ggplot(aes(x = region, y = pct, fill = stage)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.3) +
  geom_text(
    aes(label = if_else(pct >= 0.05, paste0(round(pct * 100), "%"), "")),
    position = position_stack(vjust = 0.5),
    color = "white", fontface = "bold", size = 3.5
  ) +
  scale_fill_manual(values = PAL_STAGE, name = "Stage") +
  scale_y_continuous(labels = percent_format(), expand = c(0, 0)) +
  labs(
    title    = "Clinical Stage Distribution by Region of Residence",
    subtitle = "HNSCC/SUS 2010\u20132023 \u2022 Unknown stage excluded from denominator",
    x = NULL, y = "Proportion",
    caption = CAPTION_BASE
  ) +
  theme_pub

save_plot(p_stage_region, "00b_stage_by_region", w = 13, h = 7)

message("  Descriptive analyses complete.")

