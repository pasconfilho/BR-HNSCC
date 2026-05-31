# =============================================================================
#  07_regional_deep_dive.R — Regional Deep-Dive Analysis
#  HNSCC Survival Disparities in the Brazilian Public Health System (SUS)
#  IntegradorRHC/INCA · Analytic cohort 2010–2023
# =============================================================================
# Requires: 00_config.R, rhc in memory (from 02_feature_engineering.R)
# Outputs:
#   output/figures/regional/01a–04d_*.png
#   output/figures/regional/05_composite_regional_overview.png
#   output/tables/07_state_profile_summary.csv
#
# RESEARCH QUESTIONS:
#   1. Stage at diagnosis: are some regions diagnosing later?
#   2. Treatment patterns: is treatment adequacy unequal across regions?
#   3. Case-mix: what explains unexpected regional survival differences?
#      (e.g., the Piauí outlier — 73% advanced yet ~80% 3-year survival)
#
# BUG FIXES vs. PREVIOUS VERSION:
#   1. rhc MUTATION REMOVED: previous code did `rhc <- rhc |> mutate(region = ...)`
#      which silently reordered the global region factor levels, corrupting all
#      subsequent scripts in the pipeline. Now uses a local `rhc_reg` copy.
#   2. pct_no_treatment DENOMINATOR FIXED: now excludes "Unknown" treatment
#      from denominator (was inflating denominator, underestimating the rate).
#   3. annotate() on discrete Y axes: replaced `y = numeric` with
#      `y = levels(...)[n]` to avoid ggplot2 >=3.4 scale conflict errors.
# =============================================================================

message("\n=== 07. REGIONAL DEEP-DIVE ===")

# Load data if run standalone (in pipeline mode, rhc is already in memory)
if (!exists("rhc")) {
  if (!file.exists("output/data/rhc_hnscc_analytic.rds"))
    stop("rhc not found in memory and output/data/rhc_hnscc_analytic.rds missing.",
         "\nRun 02_feature_engineering.R first.")
  rhc <- readRDS("output/data/rhc_hnscc_analytic.rds")
}

dir.create("output/figures/regional", showWarnings = FALSE, recursive = TRUE)

# =============================================================================
#  LOCAL WORKING COPY — do NOT modify the global rhc object
#
#  The region factor in rhc has South as its FIRST level, which is the Cox
#  model reference category (set in 02_feature_engineering.R). For display
#  purposes in this script we use a different visual ordering (REGION_ORDER)
#  that reflects geographic/epidemiological proximity. This is a local copy
#  only and does NOT affect any regression models.
# =============================================================================

# Display order for this script (geographic, not Cox reference order)
REGION_ORDER <- c("North", "Northeast", "Central-West", "South", "Southeast")

rhc_reg <- rhc |>
  mutate(
    region     = factor(region,       levels = REGION_ORDER),
    uf_label   = uf_residence
  )

# =============================================================================
#  SECTION 1 — STAGE AT DIAGNOSIS
# =============================================================================

message("\n--- Section 1: Stage at Diagnosis ---")

# ── 1A. Stage distribution per region ─────────────────────────────────────────
stage_region <- rhc_reg |>
  filter(!is.na(region), stage != "Unknown") |>
  count(region, stage) |>
  group_by(region) |>
  mutate(pct = n / sum(n) * 100) |>
  ungroup()

p1a <- ggplot(stage_region, aes(x = region, y = pct, fill = stage)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = if_else(pct >= 5, paste0(round(pct, 0), "%"), "")),
    position = position_stack(vjust = 0.5),
    size = 3.8, color = "white", fontface = "bold"
  ) +
  scale_fill_manual(values = PAL_STAGE, name = "Stage") +
  scale_y_continuous(labels = percent_format(scale = 1), expand = c(0, 0)) +
  labs(
    title    = "Stage at Diagnosis by Region",
    subtitle = "Known stages only \u2014 Unknown stage excluded from denominator",
    x = NULL, y = "% of cases",
    caption = CAPTION_BASE
  ) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

save_plot(p1a, "01a_stage_by_region", "regional", w = 11, h = 7)

# ── 1B. % Advanced (III+IV) per state — diverging dot plot ───────────────────
adv_state <- rhc_reg |>
  filter(!is.na(uf_residence), stage != "Unknown") |>
  count(uf_residence, region, stage_group) |>
  group_by(uf_residence, region) |>
  mutate(pct = n / sum(n) * 100) |>
  filter(stage_group == "Advanced (III-IV)") |>
  ungroup() |>
  arrange(pct) |>
  mutate(uf_residence = factor(uf_residence, levels = uf_residence))

nat_adv <- rhc_reg |>
  filter(stage != "Unknown", !is.na(stage_group)) |>
  summarise(pct = mean(stage_group == "Advanced (III-IV)") * 100) |>
  pull(pct)

# Fix: annotate on discrete Y axis requires character level, not numeric position
p1b <- ggplot(adv_state, aes(x = pct, y = uf_residence, color = region)) +
  geom_vline(xintercept = nat_adv, linetype = "dashed",
             color = "grey50", linewidth = 0.6) +
  annotate(
    "text",
    x     = nat_adv + 0.8,
    y     = levels(adv_state$uf_residence)[2],   # second state from bottom
    label = paste0("National avg\n", round(nat_adv, 1), "%"),
    size = 3, color = "grey40", hjust = 0
  ) +
  geom_segment(aes(xend = nat_adv, yend = uf_residence),
               color = "grey75", linewidth = 0.5) +
  geom_point(size = 4) +
  scale_color_manual(values = PAL_REGION, name = "Region") +
  scale_x_continuous(labels = percent_format(scale = 1)) +
  labs(
    title    = "% Advanced Stage (III\u2013IV) at Diagnosis by State",
    subtitle = "States to the right present proportionally more late-stage cases",
    x        = "% Stage III\u2013IV (of known stages)",
    y        = NULL,
    caption  = CAPTION_BASE
  ) +
  theme_pub +
  theme(panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))

save_plot(p1b, "01b_advanced_stage_by_state", "regional", w = 11, h = 12)

# ── 1C. % Unknown stage per state (data quality / staging gap proxy) ──────────
unk_state <- rhc_reg |>
  filter(!is.na(uf_residence)) |>
  count(uf_residence, region, stage) |>
  group_by(uf_residence, region) |>
  mutate(pct = n / sum(n) * 100) |>
  filter(stage == "Unknown") |>
  ungroup() |>
  arrange(pct) |>
  mutate(uf_residence = factor(uf_residence, levels = uf_residence))

nat_unk <- rhc_reg |>
  summarise(pct = mean(stage == "Unknown") * 100) |>
  pull(pct)

p1c <- ggplot(unk_state, aes(x = pct, y = uf_residence, color = region)) +
  geom_vline(xintercept = nat_unk, linetype = "dashed",
             color = "grey50", linewidth = 0.6) +
  annotate(
    "text",
    x     = nat_unk + 0.5,
    y     = levels(unk_state$uf_residence)[2],
    label = paste0("National avg\n", round(nat_unk, 1), "%"),
    size = 3, color = "grey40", hjust = 0
  ) +
  geom_segment(aes(xend = nat_unk, yend = uf_residence),
               color = "grey75", linewidth = 0.5) +
  geom_point(size = 4) +
  scale_color_manual(values = PAL_REGION, name = "Region") +
  scale_x_continuous(labels = percent_format(scale = 1)) +
  labs(
    title    = "% Unknown Stage at Diagnosis by State",
    subtitle = "High unknown-stage rate may reflect data gaps or incomplete staging work-up",
    x        = "% Unknown Stage",
    y        = NULL,
    caption  = CAPTION_BASE
  ) +
  theme_pub +
  theme(panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))

save_plot(p1c, "01c_unknown_stage_by_state", "regional", w = 11, h = 12)

# ── 1D. Stage × region heatmap ────────────────────────────────────────────────
stage_heatmap <- rhc_reg |>
  filter(!is.na(region)) |>
  count(region, stage) |>
  group_by(region) |>
  mutate(pct = n / sum(n) * 100) |>
  ungroup()

p1d <- ggplot(stage_heatmap, aes(x = stage, y = region, fill = pct)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = paste0(round(pct, 1), "%")),
            size = 4, color = "white", fontface = "bold") +
  scale_fill_gradient2(
    low = "#FFFFFF", mid = "#F28E2B", high = "#8B0000",
    midpoint = 20, name = "% of cases"
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(
    title   = "Stage Distribution Heatmap by Region",
    x       = "Stage at Diagnosis", y = NULL,
    caption = CAPTION_BASE
  ) +
  theme_pub +
  theme(
    panel.grid      = element_blank(),
    axis.line       = element_blank(),
    axis.ticks      = element_blank(),
    legend.position = "right"
  )

save_plot(p1d, "01d_stage_heatmap_region", "regional", w = 11, h = 6)

# =============================================================================
#  SECTION 2 — TREATMENT PATTERNS
# =============================================================================

message("\n--- Section 2: Treatment Patterns ---")

# ── 2A. Treatment modality per region ─────────────────────────────────────────
trt_region <- rhc_reg |>
  filter(!is.na(region), treatment != "Unknown") |>
  count(region, treatment) |>
  group_by(region) |>
  mutate(pct = n / sum(n) * 100) |>
  ungroup()

p2a <- ggplot(trt_region, aes(x = region, y = pct, fill = treatment)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = if_else(pct >= 5, paste0(round(pct, 0), "%"), "")),
    position = position_stack(vjust = 0.5),
    size = 3.8, color = "white", fontface = "bold"
  ) +
  scale_fill_manual(values = PAL_TREATMENT, name = "Treatment") +
  scale_y_continuous(labels = percent_format(scale = 1), expand = c(0, 0)) +
  labs(
    title    = "Treatment Modality Distribution by Region",
    subtitle = "Unknown treatment excluded from denominator",
    x = NULL, y = "% of cases",
    caption = CAPTION_BASE
  ) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

save_plot(p2a, "02a_treatment_by_region", "regional", w = 11, h = 7)

# ── 2B. % No treatment per state (access gap proxy) ───────────────────────────
# Fix: exclude "Unknown" treatment from denominator so we compare No treatment
# against known-treatment cases only.
notx_state <- rhc_reg |>
  filter(!is.na(uf_residence), treatment != "Unknown") |>
  count(uf_residence, region, treatment) |>
  group_by(uf_residence, region) |>
  mutate(pct = n / sum(n) * 100) |>
  filter(treatment == "None") |>
  ungroup() |>
  arrange(pct) |>
  mutate(uf_residence = factor(uf_residence, levels = uf_residence))

nat_notx <- rhc_reg |>
  filter(treatment != "Unknown") |>
  summarise(pct = mean(treatment == "None") * 100) |>
  pull(pct)

p2b <- ggplot(notx_state, aes(x = pct, y = uf_residence, color = region)) +
  geom_vline(xintercept = nat_notx, linetype = "dashed",
             color = "grey50", linewidth = 0.6) +
  annotate(
    "text",
    x     = nat_notx + 0.3,
    y     = levels(notx_state$uf_residence)[2],
    label = paste0("National avg\n", round(nat_notx, 1), "%"),
    size = 3, color = "grey40", hjust = 0
  ) +
  geom_segment(aes(xend = nat_notx, yend = uf_residence),
               color = "grey75", linewidth = 0.5) +
  geom_point(size = 4) +
  scale_color_manual(values = PAL_REGION, name = "Region") +
  scale_x_continuous(labels = percent_format(scale = 1)) +
  labs(
    title    = "% Receiving No Treatment by State",
    subtitle = "Denominator: cases with known treatment (Unknown excluded)",
    x        = "% No treatment (of known-treatment cases)",
    y        = NULL,
    caption  = CAPTION_BASE
  ) +
  theme_pub +
  theme(panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))

save_plot(p2b, "02b_no_treatment_by_state", "regional", w = 11, h = 12)

# ── 2C. Treatment heatmap by region ───────────────────────────────────────────
trt_heatmap <- rhc_reg |>
  filter(!is.na(region), treatment != "Unknown") |>
  count(region, treatment) |>
  group_by(region) |>
  mutate(pct = n / sum(n) * 100) |>
  ungroup()

p2c <- ggplot(trt_heatmap, aes(x = treatment, y = region, fill = pct)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = paste0(round(pct, 1), "%")),
            size = 4, color = "white", fontface = "bold") +
  scale_fill_gradient2(
    low = "#FFFFFF", mid = "#4E79A7", high = "#003C67",
    midpoint = 25, name = "% of cases"
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(
    title   = "Treatment Pattern Heatmap by Region",
    x = NULL, y = NULL,
    caption = CAPTION_BASE
  ) +
  theme_pub +
  theme(
    panel.grid      = element_blank(),
    axis.line       = element_blank(),
    axis.ticks      = element_blank(),
    axis.text.x     = element_text(angle = 30, hjust = 1),
    legend.position = "right"
  )

save_plot(p2c, "02c_treatment_heatmap_region", "regional", w = 12, h = 6)

# ── 2D. ESMO-concordant treatment rate by region ──────────────────────────────
# Uses tx_adequate defined in 02_feature_engineering.R per ESMO Clinical
# Practice Guidelines (Grégoire et al. 2021; Lefebvre et al. 2020;
# Chan et al. 2021). This replaces the previous ad-hoc stage-based definition
# with a site-and-stage-specific ESMO-aligned operationalisation.
#
# NA (not assessable): cases with unknown stage or non-standard sites are
# excluded from the denominator — they cannot be classified as adequate or
# inadequate. This prevents the unknown-stage burden from inflating inadequacy.
adequacy <- rhc_reg |>
  filter(
    !is.na(region),
    !is.na(tx_adequate)   # exclude not-assessable cases (unknown stage / other site)
  ) |>
  group_by(region) |>
  summarise(
    n             = n(),
    n_adequate    = sum(tx_adequate),
    pct_adequate  = n_adequate / n * 100,
    .groups       = "drop"
  ) |>
  arrange(pct_adequate) |>
  mutate(region = factor(region, levels = region))

p2d <- ggplot(adequacy, aes(x = pct_adequate, y = region, fill = region)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(
    aes(label = paste0(round(pct_adequate, 1), "%\n(n=",
                       format(n, big.mark = ","), ")")),
    hjust = -0.1, size = 3.8, color = "grey20"
  ) +
  scale_fill_manual(values = PAL_REGION) +
  scale_x_continuous(
    labels = percent_format(scale = 1),
    limits = c(0, max(adequacy$pct_adequate) * 1.3)
  ) +
  labs(
    title    = "ESMO-Concordant Treatment Rate by Region",
    subtitle = paste(
      "Defined per ESMO Clinical Practice Guidelines by anatomical site and stage group.",
      "\nNot assessable (excluded): unknown stage and non-standard/other sites.",
      "\nESMO refs: Gr\u00e9goire et al. 2021 | Lefebvre et al. 2020 | Chan et al. 2021"
    ),
    x = "% ESMO-concordant treatment (assessable cases only)", y = NULL,
    caption = CAPTION_BASE
  ) +
  theme_pub

save_plot(p2d, "02d_esmo_treatment_adequacy_by_region", "regional", w = 11, h = 6)

# ── 2E. Treatment × Stage cross-tab per region (small multiples) ──────────────
trt_stage_region <- rhc_reg |>
  filter(!is.na(region), stage != "Unknown", treatment != "Unknown") |>
  count(region, stage, treatment) |>
  group_by(region, stage) |>
  mutate(pct = n / sum(n) * 100) |>
  ungroup()

p2e <- ggplot(trt_stage_region, aes(x = stage, y = pct, fill = treatment)) +
  geom_col(width = 0.75) +
  geom_text(
    aes(label = if_else(pct >= 8, paste0(round(pct, 0), "%"), "")),
    position = position_stack(vjust = 0.5),
    size = 2.8, color = "white", fontface = "bold"
  ) +
  scale_fill_manual(values = PAL_TREATMENT, name = NULL) +
  scale_y_continuous(labels = percent_format(scale = 1), expand = c(0, 0)) +
  facet_wrap(~ region, ncol = 5) +
  labs(
    title    = "Treatment Choice Within Each Stage \u2014 by Region",
    subtitle = "How each region treats early vs. advanced disease",
    x = "Stage at Diagnosis", y = "% of cases within stage",
    caption = CAPTION_BASE
  ) +
  theme_pub +
  theme(
    axis.text.x     = element_text(angle = 35, hjust = 1, size = 9),
    legend.position = "bottom",
    legend.text     = element_text(size = 9)
  )

save_plot(p2e, "02e_treatment_by_stage_region", "regional", w = 18, h = 7)

# =============================================================================
#  SECTION 3 — CASE-MIX PROFILES
# =============================================================================

message("\n--- Section 3: Case-Mix Profiles ---")

# ── 3A. Site distribution per region ──────────────────────────────────────────
site_region <- rhc_reg |>
  filter(!is.na(region), site %in% SITES_MAIN) |>
  count(region, site) |>
  group_by(region) |>
  mutate(pct = n / sum(n) * 100) |>
  ungroup()

p3a <- ggplot(site_region, aes(x = region, y = pct, fill = site)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = if_else(pct >= 6, paste0(round(pct, 0), "%"), "")),
    position = position_stack(vjust = 0.5),
    size = 3.5, color = "white", fontface = "bold"
  ) +
  scale_fill_manual(values = PAL_SITE, name = "Site") +
  scale_y_continuous(labels = percent_format(scale = 1), expand = c(0, 0)) +
  labs(
    title    = "Anatomical Site Distribution by Region",
    subtitle = "Site-mix differences partly explain regional survival disparities (case-mix confounding)",
    x = NULL, y = "% of cases",
    caption = CAPTION_BASE
  ) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

save_plot(p3a, "03a_site_by_region", "regional", w = 11, h = 7)

# ── 3B. Tobacco / alcohol prevalence heatmap ──────────────────────────────────
# Critical: percentages are among non-missing only. SP hospitals have ~100%
# missing, so Southeast figures reflect non-SP hospitals only.
exposure_region <- rhc_reg |>
  filter(!is.na(region)) |>
  group_by(region) |>
  summarise(
    pct_tobacco_current = mean(tobacco == "Current", na.rm = TRUE) * 100,
    pct_tobacco_ever    = mean(tobacco %in% c("Current","Former"), na.rm = TRUE) * 100,
    pct_alcohol_current = mean(alcohol == "Yes", na.rm = TRUE) * 100,
    pct_alcohol_ever    = mean(alcohol %in% c("Yes","Former"), na.rm = TRUE) * 100,
    pct_tobacco_miss    = mean(is.na(tobacco)) * 100,
    pct_alcohol_miss    = mean(is.na(alcohol)) * 100,
    .groups = "drop"
  )

exposure_long <- exposure_region |>
  select(region, pct_tobacco_current, pct_tobacco_ever,
         pct_alcohol_current, pct_alcohol_ever) |>
  pivot_longer(-region, names_to = "metric", values_to = "pct") |>
  mutate(
    metric = recode(metric,
      pct_tobacco_current = "Tobacco: current",
      pct_tobacco_ever    = "Tobacco: ever",
      pct_alcohol_current = "Alcohol: current",
      pct_alcohol_ever    = "Alcohol: ever"
    )
  )

p3b <- ggplot(exposure_long, aes(x = metric, y = region, fill = pct)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = paste0(round(pct, 1), "%")),
            size = 4.5, color = "white", fontface = "bold") +
  scale_fill_gradient(low = "#DDEEFF", high = "#8B0000",
                      name = "% (non-missing)") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(
    title    = "Tobacco and Alcohol Exposure by Region",
    subtitle = "Percentages among non-missing responses only",
    x = NULL, y = NULL,
    caption  = paste0(
      CAPTION_BASE,
      "\nCaution: SP hospitals have ~100% missing tobacco/alcohol \u2014 ",
      "Southeast values reflect non-SP hospitals only."
    )
  ) +
  theme_pub +
  theme(
    panel.grid  = element_blank(),
    axis.line   = element_blank(),
    axis.ticks  = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

save_plot(p3b, "03b_exposure_heatmap_region", "regional", w = 11, h = 6)

# ── 3C. Age and sex profile by region ─────────────────────────────────────────
demo_region <- rhc_reg |>
  filter(!is.na(region)) |>
  group_by(region) |>
  summarise(
    median_age  = median(age_num, na.rm = TRUE),
    pct_male    = mean(sex == "Male", na.rm = TRUE) * 100,
    pct_elderly = mean(age_num >= 70, na.rm = TRUE) * 100,
    .groups = "drop"
  )

p3c_age <- ggplot(demo_region, aes(x = region, y = median_age, fill = region)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = paste0(round(median_age, 1), " yr")),
            vjust = -0.4, size = 4.5, fontface = "bold", color = "grey20") +
  scale_fill_manual(values = PAL_REGION) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Median Age at Diagnosis by Region",
       x = NULL, y = "Median age (years)", caption = CAPTION_BASE) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

p3c_sex <- ggplot(demo_region, aes(x = region, y = pct_male, fill = region)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = paste0(round(pct_male, 1), "%")),
            vjust = -0.4, size = 4.5, fontface = "bold", color = "grey20") +
  scale_fill_manual(values = PAL_REGION) +
  scale_y_continuous(labels = percent_format(scale = 1),
                     expand = expansion(mult = c(0, 0.15))) +
  labs(title = "% Male Patients by Region",
       x = NULL, y = "% Male", caption = CAPTION_BASE) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

save_panel(
  list(p3c_age, p3c_sex),
  name     = "03c_demographics_by_region",
  title    = "Demographic Profile by Region",
  subtitle = "Age and sex distribution",
  ncol = 2, w = 14, h = 7
)

# ── 3D. Race/color profile by region ──────────────────────────────────────────
race_region <- rhc_reg |>
  filter(!is.na(region), !is.na(race_group)) |>
  count(region, race_group) |>
  group_by(region) |>
  mutate(pct = n / sum(n) * 100) |>
  ungroup()

p3d <- ggplot(race_region, aes(x = region, y = pct, fill = race_group)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = if_else(pct >= 5, paste0(round(pct, 0), "%"), "")),
    position = position_stack(vjust = 0.5),
    size = 3.8, color = "white", fontface = "bold"
  ) +
  scale_fill_manual(values = PAL_RACE, name = "Race/Color") +
  scale_y_continuous(labels = percent_format(scale = 1), expand = c(0, 0)) +
  labs(
    title    = "Race/Color Distribution by Region",
    subtitle = "Self-reported per IBGE classification | Missing excluded",
    x = NULL, y = "% of cases",
    caption = CAPTION_BASE
  ) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

save_plot(p3d, "03d_race_by_region", "regional", w = 11, h = 7)

# ── 3E. Time-to-treatment by region ───────────────────────────────────────────
ttx_region <- rhc_reg |>
  filter(!is.na(region), !is.na(ttx_cat)) |>
  count(region, ttx_cat) |>
  group_by(region) |>
  mutate(pct = n / sum(n) * 100) |>
  ungroup()

p3e <- ggplot(ttx_region, aes(x = region, y = pct, fill = ttx_cat)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = if_else(pct >= 5, paste0(round(pct, 0), "%"), "")),
    position = position_stack(vjust = 0.5),
    size = 3.8, color = "white", fontface = "bold"
  ) +
  scale_fill_manual(
    values = c("<=30 days"  = "#27AE60",
               "31-60 days" = "#F39C12",
               "61-90 days" = "#E67E22",
               ">90 days"   = "#C0392B"),
    name = "Time to treatment"
  ) +
  scale_y_continuous(labels = percent_format(scale = 1), expand = c(0, 0)) +
  labs(
    title    = "Time to Treatment Distribution by Region",
    subtitle = "Lei 12.732/2012 mandates first treatment within 60 days of diagnosis",
    x = NULL, y = "% of cases with known TTX",
    caption = CAPTION_BASE
  ) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

save_plot(p3e, "03e_ttx_by_region", "regional", w = 11, h = 7)

# =============================================================================
#  SECTION 4 — STATE-LEVEL SPOTLIGHT
# =============================================================================

message("\n--- Section 4: State-Level Profile & Outlier Spotlight ---")

# Fix: pct_no_treatment now uses correct denominator (excludes "Unknown"
# treatment), preventing underestimation of the no-treatment rate.
state_profile <- rhc_reg |>
  filter(!is.na(uf_residence)) |>
  group_by(uf_residence, region) |>
  summarise(
    n_total           = n(),
    n_events          = sum(event),
    pct_advanced      = mean(stage_group == "Advanced (III-IV)", na.rm = TRUE) * 100,
    pct_unknown_stage = mean(stage == "Unknown") * 100,
    # Correct denominator: only among known-treatment cases
    pct_no_treatment  = {
      known <- treatment[treatment != "Unknown"]
      mean(known == "None") * 100
    },
    pct_unk_treatment = mean(treatment == "Unknown") * 100,
    pct_surgery       = mean(treatment == "Surgery (+-adj)", na.rm = TRUE) * 100,
    pct_ctrt          = mean(treatment == "CT+RT", na.rm = TRUE) * 100,
    pct_rt_alone      = mean(treatment == "RT alone", na.rm = TRUE) * 100,
    pct_ttx_late      = mean(ttx_cat %in% c("61-90 days", ">90 days"), na.rm = TRUE) * 100,
    pct_treated_away  = mean(treated_away, na.rm = TRUE) * 100,
    # ESMO-concordant treatment rate (denominator excludes not-assessable cases)
    pct_tx_adequate   = mean(tx_adequate, na.rm = TRUE) * 100,
    # Lei 12.732 compliance: treated patients with known delay only (immortal time bias excluded)
    pct_lei60_compliant = {
      tt <- ttx_cat[treatment != "None" & !is.na(ttx_cat)]
      if (length(tt) > 0) mean(tt %in% c("<=30 days","31-60 days")) * 100
      else NA_real_
    },
    pct_larynx        = mean(site == "Larynx", na.rm = TRUE) * 100,
    pct_oral_cavity   = mean(site == "Oral Cavity", na.rm = TRUE) * 100,
    pct_male          = mean(sex == "Male", na.rm = TRUE) * 100,
    median_age        = median(age_num, na.rm = TRUE),
    .groups = "drop"
  ) |>
  filter(n_total >= MIN_N_STATE) |>
  arrange(region, uf_residence)

write_csv(state_profile, "output/tables/07_state_profile_summary.csv")
message("  \u2713 Saved: output/tables/07_state_profile_summary.csv")

# ── 4A. Multi-metric spotlight for selected states ────────────────────────────
top_states <- c("AC", "SP", "RJ", "AM", "SC", "RS", "RO", "PA", "PI")

spotlight <- state_profile |>
  filter(uf_residence %in% top_states) |>
  select(uf_residence, region, pct_advanced, pct_unknown_stage,
         pct_no_treatment, pct_tx_adequate, pct_treated_away,
         pct_ttx_late, pct_lei60_compliant) |>
  pivot_longer(cols = -c(uf_residence, region),
               names_to = "metric", values_to = "value") |>
  mutate(
    metric_label = recode(metric,
      pct_advanced        = "% Advanced Stage",
      pct_unknown_stage   = "% Unknown Stage",
      pct_no_treatment    = "% No Treatment",
      pct_tx_adequate     = "% ESMO-Concordant",
      pct_treated_away    = "% Treated Out-of-State",
      pct_ttx_late        = "% TTX > 60 days",
      pct_lei60_compliant = "% Lei 60 Compliant"
    ),
    metric_label = factor(metric_label, levels = c(
      "% Advanced Stage", "% Unknown Stage", "% No Treatment",
      "% ESMO-Concordant", "% Treated Out-of-State",
      "% TTX > 60 days", "% Lei 60 Compliant"
    ))
  )

p4a <- ggplot(spotlight, aes(x = value, y = uf_residence, color = region)) +
  geom_point(size = 4) +
  geom_segment(aes(xend = 0, yend = uf_residence), linewidth = 0.8) +
  scale_color_manual(values = PAL_REGION, name = "Region") +
  scale_x_continuous(labels = percent_format(scale = 1)) +
  facet_wrap(~ metric_label, scales = "free_x", ncol = 4) +
  labs(
    title    = "Multi-Metric Spotlight: Selected States",
    subtitle = paste(
      "Key process metrics for AC, SP, PI, and other outlier states.",
      "ESMO-concordant = guideline-aligned treatment per site/stage (Gr\u00e9goire 2021).",
      "Lei 60: % treated within 60 days (treated patients with known delay only)."
    ),
    x = "Value (%)", y = NULL,
    caption = CAPTION_BASE
  ) +
  theme_pub +
  theme(strip.text = element_text(size = 9), legend.position = "bottom")

save_plot(p4a, "04a_spotlight_states", "regional", w = 20, h = 7)

# ── 4B. % Advanced Stage vs. % No Treatment (state scatter) ───────────────────
p4b <- ggplot(
  state_profile |> filter(n_total >= 100),
  aes(x = pct_advanced, y = pct_no_treatment,
      color = region, size = n_total, label = uf_residence)
) +
  geom_point(alpha = 0.75) +
  geom_text_repel(size = 3.2, fontface = "bold",
                  box.padding = 0.4, max.overlaps = 20) +
  scale_color_manual(values = PAL_REGION, name = "Region") +
  scale_size_continuous(range = c(3, 12), name = "N cases",
                        labels = comma_format()) +
  scale_x_continuous(labels = percent_format(scale = 1)) +
  scale_y_continuous(labels = percent_format(scale = 1)) +
  labs(
    title    = "Advanced Stage vs. No Treatment: State-Level Correlation",
    subtitle = "Top-right: states with late diagnosis AND undertreated patients",
    x = "% Stage III\u2013IV (of known stages)",
    y = "% Receiving No Treatment (of known-treatment cases)",
    caption = CAPTION_BASE
  ) +
  theme_pub

save_plot(p4b, "04b_scatter_advanced_vs_notx", "regional", w = 12, h = 9)

# ── 4C. Referral outflow vs. unknown stage rate ───────────────────────────────
p4c <- ggplot(
  state_profile |> filter(n_total >= 100),
  aes(x = pct_treated_away, y = pct_unknown_stage,
      color = region, size = n_total, label = uf_residence)
) +
  geom_point(alpha = 0.75) +
  geom_text_repel(size = 3.2, fontface = "bold",
                  box.padding = 0.4, max.overlaps = 20) +
  scale_color_manual(values = PAL_REGION, name = "Region") +
  scale_size_continuous(range = c(3, 12), name = "N cases",
                        labels = comma_format()) +
  scale_x_continuous(labels = percent_format(scale = 1)) +
  scale_y_continuous(labels = percent_format(scale = 1)) +
  labs(
    title    = "Referral Outflow vs. Unknown Stage Rate by State",
    subtitle = "High referral outflow: staging data recorded at destination hospital, not origin",
    x = "% Treated outside home state",
    y = "% Unknown Stage at Diagnosis",
    caption = CAPTION_BASE
  ) +
  theme_pub

save_plot(p4c, "04c_scatter_referral_vs_unknown_stage", "regional", w = 12, h = 9)

# ── 4D. KM curves by state within each region ─────────────────────────────────
states_for_km <- rhc_reg |>
  filter(!is.na(uf_residence)) |>
  count(uf_residence) |>
  filter(n >= 200) |>
  pull(uf_residence)

rhc_km_state <- rhc_reg |>
  filter(uf_residence %in% states_for_km, !is.na(region)) |>
  mutate(uf_residence = factor(uf_residence)) |>
  droplevels()

for (reg in REGION_ORDER) {
  df_reg <- rhc_km_state |>
    filter(region == reg) |>
    droplevels()

  if (nrow(df_reg) < 200 || length(levels(df_reg$uf_residence)) < 2) next

  km <- km_plot(
    formula    = Surv(years_fu, event) ~ uf_residence,
    data       = df_reg,
    title      = paste0("Overall Survival by State \u2014 ", reg),
    subtitle   = sprintf("N = %s | States with \u2265200 cases shown",
                         format(nrow(df_reg), big.mark = ",")),
    palette    = viridis::viridis(length(levels(df_reg$uf_residence)), option = "D"),
    xlim       = 5,
    break_by   = 1,
    risk_table = FALSE
  )

  save_km(
    km,
    name   = paste0("04d_km_state_", tolower(gsub("-| ", "_", reg))),
    subdir = "regional",
    w = 12, h = 8
  )
}

# =============================================================================
#  SECTION 5 — COMPOSITE SUMMARY FIGURE
# =============================================================================

message("\n--- Section 5: Composite Summary Figure ---")

save_panel(
  plot_list = list(p1a, p2a, p3e, p3a),
  name      = "05_composite_regional_overview",
  title     = "Regional Overview: Diagnosis, Treatment, Time-to-Treatment, and Site Mix",
  subtitle  = "IntegradorRHC/INCA | HNSCC analytic cohort 2010\u20132023",
  caption   = CAPTION_BASE,
  ncol      = 2, w = 18, h = 14
)

# ── Console summary ───────────────────────────────────────────────────────────
message("\n  === Regional Profile Summary ===")

message("\n  Top 10 states by % Advanced Stage:")
state_profile |>
  arrange(desc(pct_advanced)) |>
  select(uf_residence, region, n_total, pct_advanced, pct_unknown_stage) |>
  head(10) |>
  print()

message("\n  Top 10 states by % No Treatment (corrected denominator):")
state_profile |>
  arrange(desc(pct_no_treatment)) |>
  select(uf_residence, region, n_total, pct_no_treatment, pct_treated_away) |>
  head(10) |>
  print()

message("\n  AC, PI, SP, RJ, AM comparison:")
state_profile |>
  filter(uf_residence %in% c("AC","PI","SP","RJ","AM")) |>
  select(uf_residence, region, n_total, pct_advanced, pct_unknown_stage,
         pct_no_treatment, pct_tx_adequate, pct_lei60_compliant,
         pct_treated_away, pct_ttx_late, pct_larynx) |>
  print()

message("\n  ESMO concordance by region (national overview):")
state_profile |>
  group_by(region) |>
  summarise(
    n_states          = n(),
    mean_pct_adequate = round(mean(pct_tx_adequate, na.rm = TRUE), 1),
    mean_lei60        = round(mean(pct_lei60_compliant, na.rm = TRUE), 1),
    .groups = "drop"
  ) |>
  arrange(mean_pct_adequate) |>
  print()

message("\n=== 07. REGIONAL DEEP-DIVE COMPLETE ===")
message("  Figures: output/figures/regional/")
message("  Table  : output/tables/07_state_profile_summary.csv")
