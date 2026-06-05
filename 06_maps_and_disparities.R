# =============================================================================
#  06_maps_and_disparities.R — Treatment Disparity Figures + Choropleth Maps
#  HNSCC Survival Disparities in the Brazilian Public Health System (SUS)
#  IntegradorRHC/INCA · Analytic cohort 2010–2023
# =============================================================================
# Requires: 00_config.R, rhc in memory (from 02_feature_engineering.R)
# Outputs:
#   output/figures/13–23_*.png
#   output/tables/state_metrics.csv    ← REQUIRED by 08 and 09
#
# METHODOLOGICAL NOTE:
#   state_metrics.csv now includes pct_tx_adequate (ESMO-concordant treatment
#   rate by state of patient residence). This is defined in 02_feature_engineering.R
#   using ESMO Clinical Practice Guidelines (Grégoire 2021, Lefebvre 2020,
#   Chan 2021) and is a primary process metric for the regional disparity narrative.
#
# REGION FACTOR: South is first level (Cox reference; set in 02_feature_engineering.R).
#   For display in bar charts and violin plots, region factor ordering is inherited
#   and South will appear as the leftmost/first category. This is intentional.
# =============================================================================

message("\n=== 06. TREATMENT DISPARITIES ===")

# ── 13. Treatment distribution by region -------------------------------------
p_13 <- rhc |>
  filter(!is.na(region), treatment %in% names(PAL_TREATMENT)) |>
  count(region, treatment) |>
  group_by(region) |>
  mutate(pct = n / sum(n)) |>
  ggplot(aes(x = region, y = pct, fill = treatment)) +
  geom_col(position = "fill", width = 0.7, color = "white", linewidth = 0.3) +
  geom_text(
    aes(label = if_else(pct >= 0.05, paste0(round(pct*100), "%"), "")),
    position = position_fill(vjust = 0.5),
    color = "white", fontface = "bold", size = 3.5
  ) +
  scale_fill_manual(values = PAL_TREATMENT, name = "Modality") +
  scale_y_continuous(labels = percent_format(), expand = c(0, 0)) +
  labs(
    title    = "Treatment Modality Distribution by Region",
    subtitle = "HNSCC/SUS 2010-2023",
    x = NULL, y = "Proportion",
    caption  = CAPTION_BASE
  ) + theme_pub

save_plot(p_13, "13_treatment_by_region", w = 13, h = 7)

# ── 14. Treatment distribution by site ---------------------------------------
p_14 <- rhc |>
  filter(site %in% SITES_MAIN, treatment %in% names(PAL_TREATMENT)) |>
  count(site, treatment) |>
  group_by(site) |>
  mutate(pct = n / sum(n)) |>
  ggplot(aes(x = site, y = pct, fill = treatment)) +
  geom_col(position = "fill", width = 0.7, color = "white", linewidth = 0.3) +
  geom_text(
    aes(label = if_else(pct >= 0.05, paste0(round(pct*100), "%"), "")),
    position = position_fill(vjust = 0.5),
    color = "white", fontface = "bold", size = 3.5
  ) +
  scale_fill_manual(values = PAL_TREATMENT, name = "Modality") +
  scale_y_continuous(labels = percent_format(), expand = c(0, 0)) +
  scale_x_discrete(labels = function(x) str_wrap(x, 10)) +
  labs(
    title    = "Treatment Modality Distribution by Anatomical Site",
    subtitle = "HNSCC/SUS 2010-2023",
    x = NULL, y = "Proportion",
    caption  = CAPTION_BASE
  ) + theme_pub

save_plot(p_14, "14_treatment_by_site", w = 14, h = 7)

# ── 15. Heatmap: treatment × site --------------------------------------------
p_15 <- rhc |>
  filter(site %in% SITES_MAIN, treatment %in% names(PAL_TREATMENT)) |>
  count(site, treatment) |>
  group_by(site) |>
  mutate(pct = n / sum(n)) |>
  ggplot(aes(x = treatment, y = site, fill = pct)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = paste0(round(pct*100), "%")),
            fontface = "bold", size = 4.5, color = "white") +
  scale_fill_viridis_c(name = "Proportion", labels = percent_format(),
                       option = "mako", direction = -1) +
  scale_x_discrete(labels = function(x) str_wrap(x, 10)) +
  labs(
    title    = "Treatment Modality by Anatomical Site — Heatmap",
    subtitle = "Proportion of patients in each site × treatment combination",
    x = "Treatment modality", y = NULL,
    caption  = CAPTION_BASE
  ) + theme_pub + theme(axis.text.x = element_text(angle = 30, hjust = 1))

save_plot(p_15, "15_heatmap_treatment_site", w = 13, h = 7)

# ── 16. Radiotherapy access by region (with 95% CI) --------------------------
p_16 <- rhc |>
  filter(!is.na(region)) |>
  group_by(region) |>
  summarise(
    n = n(),
    pct_rt  = mean(had_rt, na.rm = TRUE),
    ci_low  = pct_rt - 1.96 * sqrt(pct_rt*(1-pct_rt)/n),
    ci_high = pct_rt + 1.96 * sqrt(pct_rt*(1-pct_rt)/n),
    .groups = "drop"
  ) |>
  ggplot(aes(x = fct_reorder(region, pct_rt), y = pct_rt, fill = region)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high),
                width = 0.25, color = "grey30") +
  geom_text(aes(label = paste0(round(pct_rt*100, 1), "%")),
            hjust = -0.25, fontface = "bold", size = 4.5) +
  scale_fill_manual(values = PAL_REGION) +
  scale_y_continuous(labels = percent_format(), limits = c(0, 1),
                     expand = expansion(mult = c(0, 0.12))) +
  coord_flip() +
  labs(
    title    = "Proportion of Patients Receiving Radiotherapy by Region",
    subtitle = "HNSCC/SUS 2010-2023 \u2022 Error bars: 95% CI",
    x = NULL, y = "% who received RT (95% CI)",
    caption  = CAPTION_BASE
  ) + theme_pub

save_plot(p_16, "16_rt_access_by_region", w = 12, h = 6)

# ── 17. Violin: time to treatment by region ----------------------------------
p_17 <- rhc |>
  filter(!is.na(region), !is.na(days_to_tx),
         days_to_tx >= 0, days_to_tx <= 365) |>
  ggplot(aes(x = region, y = days_to_tx, fill = region)) +
  geom_violin(alpha = 0.7, trim = TRUE, scale = "width") +
  geom_boxplot(width = 0.14, fill = "white", color = "grey30",
               outlier.shape = NA) +
  stat_summary(fun = median, geom = "point", shape = 21,
               size = 3, fill = "white", color = "black") +
  geom_hline(yintercept = 60, linetype = "dashed",
             color = "firebrick", linewidth = 0.8) +
  annotate("text", x = 5.5, y = 63, label = "60-day target\n(Law 12.732/2012)",
           hjust = 0, color = "firebrick", size = 3.5, fontface = "italic") +
  scale_fill_manual(values = PAL_REGION, guide = "none") +
  scale_y_continuous(limits = c(0, 365), breaks = seq(0, 365, 60)) +
  labs(
    title    = "Time to Treatment Initiation by Region",
    subtitle = "HNSCC/SUS 2010-2023 \u2022 Values >365 days excluded",
    x = NULL, y = "Days to treatment initiation",
    caption  = CAPTION_BASE
  ) + theme_pub

save_plot(p_17, "17_time_to_treatment_region", w = 12, h = 7)

# ── 18. Violin: time to treatment by site ------------------------------------
p_18 <- rhc |>
  filter(site %in% SITES_MAIN, !is.na(days_to_tx),
         days_to_tx >= 0, days_to_tx <= 365) |>
  ggplot(aes(x = site, y = days_to_tx, fill = site)) +
  geom_violin(alpha = 0.7, trim = TRUE, scale = "width") +
  geom_boxplot(width = 0.14, fill = "white", color = "grey30",
               outlier.shape = NA) +
  stat_summary(fun = median, geom = "point", shape = 21,
               size = 3, fill = "white", color = "black") +
  geom_hline(yintercept = 60, linetype = "dashed",
             color = "firebrick", linewidth = 0.8) +
  scale_fill_manual(values = PAL_SITE, guide = "none") +
  scale_y_continuous(limits = c(0, 365), breaks = seq(0, 365, 60)) +
  scale_x_discrete(labels = function(x) str_wrap(x, 10)) +
  labs(
    title    = "Time to Treatment Initiation by Anatomical Site",
    subtitle = "HNSCC/SUS 2010-2023",
    x = NULL, y = "Days to treatment initiation",
    caption  = CAPTION_BASE
  ) + theme_pub

save_plot(p_18, "18_time_to_treatment_site", w = 13, h = 7)

message("  Treatment disparity figures complete.")

# =============================================================================
#  07_maps.R — Choropleth Maps (geobr)
# =============================================================================

message("\n=== 07. CHOROPLETH MAPS ===")

# geobr and dplyr loaded by 00_config.R; .read_states_br() handles cache recovery.
# .read_states_br() defined in 00_config.R: handles corrupted-cache retry.
# year = 2020 (latest IBGE census boundaries; abbreviations unchanged since 2019).
states_br <- .read_states_br(year = 2020) |>
  mutate(abbrev_state = str_trim(as.character(abbrev_state)))

# Pre-compute state-level metrics (minimum N filter for reliability)
metrics_state <- rhc |>
  filter(!is.na(uf_residence)) |>
  group_by(abbrev_state = uf_residence) |>
  filter(n() >= MIN_N_STATE) |>
  summarise(
    n            = n(),
    pct_advanced = mean(stage_group == "Advanced (III-IV)", na.rm = TRUE),
    pct_rt       = mean(had_rt, na.rm = TRUE),
    median_ttx   = median(days_to_tx[days_to_tx >= 0 & days_to_tx <= 365],
                          na.rm = TRUE),
    # ESMO-concordant treatment rate (defined in 02_feature_engineering.R)
    # NA excluded from denominator: cases where adequacy cannot be assessed
    # (unknown stage, non-standard sites) do not inflate the "inadequate" count.
    pct_tx_adequate = mean(tx_adequate, na.rm = TRUE),
    # Lei 12.732/2012 compliance: among treated patients with known delay only
    pct_lei60_compliant = {
      treated_known <- ttx_cat[treatment != "None" & !is.na(ttx_cat)]
      if (length(treated_known) > 0)
        mean(treated_known %in% c("<=30 days","31-60 days"))
      else
        NA_real_
    },
    surv_1yr     = {
      fit <- survfit(Surv(years_fu, event) ~ 1, data = cur_data())
      s   <- summary(fit, times = 1, extend = TRUE)
      s$surv
    },
    surv_3yr     = {
      fit <- survfit(Surv(years_fu, event) ~ 1, data = cur_data())
      s   <- summary(fit, times = 3, extend = TRUE)
      s$surv
    },
    .groups = "drop"
  )

# Helper: build map + save
make_map <- function(fill_var, title, subtitle, legend_name,
                     scale_fn, name, w = 12, h = 9) {
  p <- states_br |>
    left_join(metrics_state, by = "abbrev_state") |>
    ggplot() +
    geom_sf(aes(fill = .data[[fill_var]]), color = "white", linewidth = 0.3) +
    geom_sf_text(aes(label = abbrev_state), size = 2.2, color = "white",
                 fontface = "bold", check_overlap = TRUE) +
    scale_fn +
    labs(title = title, subtitle = subtitle, caption = CAPTION_BASE) +
    theme_map
  save_plot(p, name, w = w, h = h)
  p   # return for composite figure
}

# ── 19. Cases by state -------------------------------------------------------
p_19 <- states_br |>
  left_join(rhc |> filter(!is.na(uf_residence)) |>
              count(abbrev_state = uf_residence, name = "n_cases"),
            by = "abbrev_state") |>
  ggplot() +
  geom_sf(aes(fill = n_cases), color = "white", linewidth = 0.3) +
  geom_sf_text(aes(label = abbrev_state), size = 2.2, color = "white",
               fontface = "bold", check_overlap = TRUE) +
  scale_fill_viridis_c(name = "N cases", labels = comma_format(),
                       option = "plasma", na.value = "grey90", direction = -1) +
  labs(title = "HNSCC Case Distribution by State",
       subtitle = "IntegradorRHC/SUS 2010-2023 \u2022 By patient state of residence",
       caption = CAPTION_BASE) +
  theme_map

save_plot(p_19, "19_map_cases_by_state", w = 12, h = 9)

#  ── 20. 3-year survival by state ---------------------------------------------
p_20 <- make_map(
  "surv_3yr",
  "3-Year Overall Survival by State \u2014 HNSCC/SUS",
  paste0("Kaplan-Meier estimate by patient state of residence",
         " \u2022 States with \u2265", MIN_N_STATE, " cases"),
  "3-yr\nsurvival",
  scale_fill_gradientn(
    name   = "3-yr survival",
    colors = c("#6E2222","#C0392B","#E6A817","#27AE60"),
    limits = c(0.1, 0.8),
    labels = percent_format(accuracy = 1),
    na.value = "grey90"
  ),
  "20_map_survival_3yr"
)

# ── 21. RT access by state ----------------------------------------------------
p_21 <- make_map(
  "pct_rt",
  "Proportion Receiving Radiotherapy by State",
  "HNSCC/SUS 2010-2023 \u2022 Radiotherapy access indicator",
  "% with RT",
  scale_fill_viridis_c(name = "% with RT",
                       labels = percent_format(accuracy = 1),
                       option = "cividis", na.value = "grey90"),
  "21_map_rt_access"
)

# ── 22. Median time to treatment by state ------------------------------------
p_22 <- make_map(
  "median_ttx",
  "Median Time to Treatment Initiation by State",
  "Green = rapid (<30 days); Red = delayed (>90 days) \u2022 HNSCC/SUS 2010-2023",
  "Median (days)",
  scale_fill_gradientn(
    name   = "Median\n(days)",
    colors = c("#27AE60","#E6A817","#C0392B","#6E2222"),
    breaks = c(20, 45, 75, 110),
    limits = c(0, 130),
    na.value = "grey90"
  ),
  "22_map_time_to_treatment"
)

# ── 22b. ESMO-concordant treatment rate by state ──────────────────────────────
# Visualises geographic variation in guideline-concordant care — a key process
# metric for the regional disparity narrative. Uses tx_adequate from 02.
p_22b <- make_map(
  "pct_tx_adequate",
  "ESMO-Concordant Treatment Rate by State",
  paste("% of assessable patients receiving guideline-concordant treatment",
        "\u2022 ESMO CPG (Gr\u00e9goire 2021, Lefebvre 2020, Chan 2021) | HNSCC/SUS 2010\u20132023"),
  "% ESMO-\nconcordant",
  scale_fill_gradientn(
    name   = "% adequate",
    colors = c("#6E2222","#C0392B","#E6A817","#27AE60"),
    limits = c(0.3, 1.0),
    labels = percent_format(accuracy = 1),
    na.value = "grey90"
  ),
  "22b_map_esmo_concordance"
)

# ── 23. Composite 2×3 figure (now includes ESMO map) ─────────────────────────
p_trt_reg <- rhc |>    # treatment × region stacked bar
  filter(!is.na(region), treatment %in% names(PAL_TREATMENT)) |>
  count(region, treatment) |>
  group_by(region) |>
  mutate(pct = n/sum(n)) |>
  ggplot(aes(x = region, y = pct, fill = treatment)) +
  geom_col(position = "fill", width = 0.7, color = "white", linewidth = 0.3) +
  geom_text(aes(label = if_else(pct >= 0.05, paste0(round(pct*100), "%"), "")),
            position = position_fill(vjust = 0.5),
            color = "white", fontface = "bold", size = 3) +
  scale_fill_manual(values = PAL_TREATMENT, name = "Modality") +
  scale_y_continuous(labels = percent_format(), expand = c(0,0)) +
  labs(title = "D: Treatment by Region", x = NULL, y = "Proportion") +
  theme_pub + theme(plot.title = element_markdown(size = 11),
                    axis.text.x = element_text(angle = 20, hjust = 1))

old <- theme_get(); theme_set(theme_bw(base_size = 11))
fig_disparity <- (p_20 | p_21 | p_22) / (p_22b | p_trt_reg | plot_spacer()) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    title   = "Regional Disparities in HNSCC Management \u2014 SUS Brazil",
    caption = paste(
      "A: 3-year survival by state",
      "| B: % with radiotherapy",
      "| C: Median time to treatment",
      "| D: ESMO-concordant treatment rate",
      "| E: Treatment modality by region",
      "\nGrey = insufficient data (<", MIN_N_STATE, "cases). ", CAPTION_BASE
    ),
    tag_levels = "A",
    theme = theme(
      plot.title   = element_text(size = 15, face = "bold"),
      plot.caption = element_text(size = 9, color = "grey50")
    )
  )
save_plot(fig_disparity, "23_composite_regional_disparities", w = 20, h = 14)
theme_set(old)

# Save state metrics for advanced analyses
write_csv(metrics_state, "output/tables/state_metrics.csv")
message("  \u2713 State metrics saved: output/tables/state_metrics.csv")
message("  Choropleth maps complete.")
