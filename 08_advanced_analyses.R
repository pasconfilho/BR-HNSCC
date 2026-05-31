# =============================================================================
#  08_referral_network.R — Referral Network Analysis & Regional Decomposition
#  HNSCC Survival Disparities in the Brazilian Public Health System (SUS)
#  IntegradorRHC/INCA · Analytic cohort 2010–2023
# =============================================================================
# Requires: 00_config.R, rhc in memory, output/data/cox_models.rds,
#           output/tables/state_metrics.csv (from 06_maps_and_disparities.R)
#
# Outputs:
#   output/figures/advanced/adv_A_sequential_cox.png
#   output/figures/advanced/adv_B_frailty_by_hospital_uf.png
#   output/figures/advanced/adv_E_moran_scatter_survival.png
#   output/figures/advanced/adv_G1_referral_network.png
#   output/figures/advanced/adv_G2_betweenness_by_state.png
#   output/figures/advanced/adv_H_composite_advanced.png
#   output/tables/moran_i_results.csv
#   output/tables/network_metrics.csv     ← REQUIRED by 09_sensitivity.R
#
# SCOPE (aligned with manuscript focus):
#   A. Sequential Cox — quantifies how much of the crude regional survival
#      disparity is explained by progressive adjustment blocks (stage/site,
#      then treatment/delay). Reference: South (highest infrastructure;
#      minimal referral hub bias).
#   B. Gamma-Frailty hospital effects — supplementary display of UF-level
#      frailty estimates. Primary frailty model is fitted in 04_survival_main.R
#      and exported in cox_models.rds; this section uses the same object.
#   E. Moran's I — spatial autocorrelation of survival and process metrics.
#   G. Referral network SNA — betweenness centrality and in-strength per
#      state. Produces network_metrics.csv required by 09_sensitivity.R.
#
# REMOVED FROM THIS SCRIPT (separate supplementary material):
#   C. Propensity Score Matching — moved to supplementary appendix.
#   D. XGBoost + SHAP — cut from main paper scope.
#   F. K-Means clustering — cut from main paper scope.
# =============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(broom)
  library(spdep)
  library(igraph); library(ggraph); library(tidygraph)
  library(ggrepel)
  library(patchwork)
})

message("\n=== 08. REFERRAL NETWORK & REGIONAL DECOMPOSITION ===")

# Load state metrics (produced by 06_maps_and_disparities.R)
metrics_state <- read_csv("output/tables/state_metrics.csv",
                            show_col_types = FALSE)
states_br     <- read_state(year = 2020, simplified = TRUE) |>
  mutate(abbrev_state = str_trim(as.character(abbrev_state)))

# =============================================================================
#  A. SEQUENTIAL COX MODEL — DECOMPOSITION OF REGIONAL DISPARITY
#    Block 1: Demographics + region (crude regional effect after age/sex adj)
#    Block 2: + Stage + site (proportion explained by late diagnosis)
#    Block 3: + Treatment + time-to-treatment (proportion explained by gaps)
#    Residual: unexplained, system-level disparity
#
#  Reference category: South (same as primary model in 04_survival_main.R).
#  Eligibility: IDENTICAL to primary Cox model in 04_survival_main.R so that
#    Block 3 HRs align with the primary model estimates.
# =============================================================================

message("\n  A. Sequential Cox — Regional Disparity Decomposition")

rhc_cox_seq <- rhc |>
  filter(
    stage_group != "Unknown",
    !is.na(sex), !is.na(region),
    treatment != "Unknown",
    !is.na(age_group), !is.na(site), !is.na(race_group),
    !is.na(uf_hospital)
  ) |>
  droplevels() |>
  mutate(region = relevel(region, ref = "South"))

cox_b1 <- coxph(
  Surv(years_fu, event) ~ sex + age_group + region + strata(cohort),
  data = rhc_cox_seq
)
cox_b2 <- coxph(
  Surv(years_fu, event) ~ sex + age_group + region +
    stage_group + site + strata(cohort),
  data = rhc_cox_seq
)
cox_b3 <- coxph(
  Surv(years_fu, event) ~ sex + age_group + region +
    stage_group + site + treatment + ttx_cat + strata(cohort),
  data = rhc_cox_seq
)

# Extract regional HRs from each block
extract_region_hrs <- function(model, block_label) {
  tidy(model, exponentiate = TRUE, conf.int = TRUE) |>
    filter(str_detect(term, "region")) |>
    mutate(
      region = str_remove(term, "region"),
      block  = block_label
    ) |>
    select(region, block, estimate, conf.low, conf.high, p.value)
}

df_blocks <- bind_rows(
  extract_region_hrs(cox_b1, "Block 1\n(Demographics)"),
  extract_region_hrs(cox_b2, "Block 2\n(+ Stage/Site)"),
  extract_region_hrs(cox_b3, "Block 3\n(+ Treatment)")
) |>
  mutate(block = factor(block, levels = c(
    "Block 1\n(Demographics)",
    "Block 2\n(+ Stage/Site)",
    "Block 3\n(+ Treatment)"
  )))

message("  Regional HRs by block:")
print(df_blocks)

p_blocks <- ggplot(df_blocks,
                    aes(x = block, y = estimate, color = region, group = region)) +
  geom_line(linewidth = 1, alpha = 0.8) +
  geom_point(size = 3.5) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high),
                width = 0.12, alpha = 0.6) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
  scale_color_manual(values = PAL_REGION, name = "Region") +
  scale_y_log10(labels = number_format(accuracy = 0.01)) +
  labs(
    title    = "Decomposition of Regional Survival Disparity \u2014 Sequential Cox Model",
    subtitle = paste("Reference: South | Decline in HR = disparity explained",
                     "by each analytical block\nHNSCC/SUS 2010-2023"),
    x        = "Model (cumulative blocks)",
    y        = "Hazard Ratio (log scale) vs. South",
    caption  = paste(
      "Block 1: demographic adjustment only |",
      "Block 2: + stage at presentation + anatomical site |",
      "Block 3: + treatment modality + time to treatment\n", CAPTION_BASE
    )
  ) + theme_pub

save_plot(p_blocks, "adv_A_sequential_cox", "advanced", w = 13, h = 8)

# =============================================================================
#  B. FRAILTY DISPLAY — HOSPITAL-LEVEL RANDOM EFFECTS
#    The primary Gamma-Frailty Cox model is fitted in 04_survival_main.R
#    and exported to cox_models.rds. Here we load and visualise the per-UF
#    frailty estimates for the supplementary material.
#    Avoids double-fitting and guarantees consistency with Table 2.
# =============================================================================

message("\n  B. Frailty Effects — loading from cox_models.rds")

cox_store   <- readRDS("output/data/cox_models.rds")
cox_primary <- cox_store$primary   # Gamma-Frailty model (Table 2)
df_frailty  <- read_csv("output/tables/frailty_by_uf_hospital.csv",
                          show_col_types = FALSE)

message("  Frailty variance theta = ", round(cox_store$frailty_theta, 4))
message("  UF-hospital units: ", nrow(df_frailty))

p_frailty <- df_frailty |>
  filter(!is.na(region), region != "Other") |>
  ggplot(aes(x = fct_reorder(uf_hospital, exp_frailty),
             y = exp_frailty, fill = region)) +
  geom_col(width = 0.75) +
  geom_errorbar(
    aes(ymin = ci_low, ymax = ci_high),
    width = 0.3, color = "grey30", linewidth = 0.5
  ) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey30",
             linewidth = 0.8) +
  scale_fill_manual(values = PAL_REGION, name = "Region") +
  scale_y_continuous(labels = number_format(accuracy = 0.01),
                     expand = expansion(mult = c(0, 0.08))) +
  coord_flip() +
  labs(
    title    = "Hospital-Level Frailty Effects by State \u2014 Primary Cox Model",
    subtitle = paste(
      "Values >1 indicate higher mortality than expected after covariate adjustment.",
      "\nEstimates from the primary Gamma-Frailty Cox (Table 2) | HNSCC/SUS 2010-2023"
    ),
    x        = NULL,
    y        = "exp(frailty) \u2014 Residual relative risk of centre (95% CI)",
    caption  = paste0(
      "Gamma frailty | \u03B8 = ", round(cox_store$frailty_theta, 4),
      " | Fitted in 04_survival_main.R and exported via cox_models.rds.\n",
      "Adjusted for sex, age, race, region, stage, site, treatment, TTX. ",
      CAPTION_BASE
    )
  ) + theme_pub + theme(legend.position = "right")

save_plot(p_frailty, "adv_B_frailty_by_hospital_uf", "advanced", w = 12, h = 10)

# =============================================================================
#  C. PROPENSITY SCORE MATCHING — SUPPLEMENTARY APPENDIX ONLY
#    PSM for surgery vs. RT in laryngeal cancer and for residual regional
#    effect (North/Northeast vs. South) has been moved to the Supplementary
#    Appendix (standalone script: supp_PSM.R).
#    Rationale for exclusion from main pipeline:
#      (1) Double adjustment: PSM + Cox regression is analytically redundant.
#      (2) ATT estimand discards extreme-stage patients central to the
#          referential-bias narrative.
#      (3) Focus of this paper is on population-level structural disparities,
#          not average treatment effect estimation.
# =============================================================================

message("\n  C. PSM — skipped (supplementary appendix only)")



# =============================================================================
#  D. XGBOOST + SHAP — REMOVED FROM MANUSCRIPT SCOPE
#    Machine-learning mortality prediction (XGBoost + SHAP) has been removed
#    from this paper to maintain focus on structural disparities in the
#    care cascade. These analyses may be submitted as a separate methodological
#    paper. Code preserved in git history (branch: feature/xgboost-shap).
# =============================================================================

message("\n  D. XGBoost/SHAP — skipped (removed from manuscript scope)")

# =============================================================================
#  E. MORAN'S I — SPATIAL AUTOCORRELATION
#    Tests whether adjacent states have more similar outcomes than expected
#    by chance, formalising visual patterns in choropleth maps.
# =============================================================================

message("\n  E. Moran's I — Spatial Autocorrelation")

mapa_sf <- states_br |>
  left_join(metrics_state, by = "abbrev_state") |>
  filter(!is.na(surv_3yr))

nb <- poly2nb(mapa_sf, queen = TRUE)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

moran_tests <- list(
  "3-year survival"           = mapa_sf$surv_3yr,
  "% advanced stage"          = mapa_sf$pct_advanced,
  "% with radiotherapy"       = mapa_sf$pct_rt,
  "Median time to treatment"  = mapa_sf$median_ttx
)

df_moran <- map_dfr(names(moran_tests), function(nm) {
  x <- moran_tests[[nm]]
  ok <- !is.na(x)
  if (sum(ok) < 10) return(tibble(metric = nm, I = NA_real_, p = NA_real_))
  lw_sub <- subset(lw, ok)
  m      <- moran.test(x[ok], lw_sub, zero.policy = TRUE)
  tibble(
    metric       = nm,
    moran_I      = round(m$estimate[1], 3),
    expected_I   = round(m$estimate[2], 4),
    z_score      = round(m$statistic, 2),
    p_value      = round(m$p.value, 4),
    autocorrelation = if_else(
      m$p.value < 0.05,
      if_else(m$estimate[1] > 0, "Positive*", "Negative*"),
      "Not significant"
    )
  )
})

message("  Moran's I results:")
print(df_moran)
write_csv(df_moran, "output/tables/moran_i_results.csv")

# Moran scatter plot for 3-year survival
x_vals  <- mapa_sf$surv_3yr
ok      <- !is.na(x_vals)
lw_sub  <- subset(lw, ok)
x_std   <- scale(x_vals[ok])[,1]
lag_std <- lag.listw(lw_sub, x_std, zero.policy = TRUE)

df_moran_scatter <- tibble(
  uf     = mapa_sf$abbrev_state[ok],
  x      = x_std,
  lag_x  = lag_std,
  region = mapa_sf$name_region[ok]
)

p_moran <- ggplot(df_moran_scatter, aes(x, lag_x)) +
  geom_point(aes(color = region), size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE, color = "grey30", linewidth = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept  = 0, linetype = "dashed", color = "grey50") +
  geom_text_repel(aes(label = uf), size = 3, max.overlaps = 15) +
  scale_color_manual(values = c(
    "Norte" = "#4E79A7", "Nordeste" = "#F28E2B", "Sudeste" = "#E15759",
    "Sul" = "#499894", "Centro-Oeste" = "#59A14F"
  ), name = "Region") +
  labs(
    title    = "Moran Scatter Plot \u2014 3-Year Survival by State",
    subtitle = paste0(
      "Moran's I = ", df_moran$moran_I[1],
      " | p = ", df_moran$p_value[1],
      "\nHNSCC/SUS 2010-2023"
    ),
    x = "3-year survival (standardised)",
    y = "Spatial lag (mean of neighbours)",
    caption  = paste(
      "HH (right, above): high-survival clusters | LL (left, below): low-survival clusters",
      "|", CAPTION_BASE
    )
  ) + theme_pub

save_plot(p_moran, "adv_E_moran_scatter_survival", "advanced", w = 12, h = 8)
message("  \u2713 adv_E Moran's I")

# =============================================================================
#  F. K-MEANS CLUSTERING — REMOVED FROM MANUSCRIPT SCOPE
#    State vulnerability clustering (K-Means on survival + process metrics)
#    has been removed from this paper's scope. The narrative relies on the
#    sequential Cox decomposition (A) and referral network (G) to explain
#    regional heterogeneity, which is analytically more rigorous.
# =============================================================================

message("\n  F. K-Means — skipped (removed from manuscript scope)")

# =============================================================================
#  G. NETWORK ANALYSIS — INTER-STATE REFERRAL FLOW + BETWEENNESS
#    Formalises the bubble matrix into a directed weighted network.
#    Betweenness centrality identifies states acting as hubs in the
#    national oncological referral system.
# =============================================================================

message("\n  G. Network Analysis — Referral Flow")

edges_net <- rhc |>
  filter(!is.na(uf_residence), !is.na(uf_hospital), treated_away) |>
  count(from = uf_residence, to = uf_hospital, name = "weight") |>
  filter(weight >= 10)

nodes_net <- tibble(name = unique(c(edges_net$from, edges_net$to))) |>
  left_join(metrics_state |> select(abbrev_state, surv_3yr, pct_rt, n),
            by = c("name" = "abbrev_state")) |>
  mutate(
    region = case_when(
      name %in% c("AC","AM","RO","RR","PA","AP","TO") ~ "North",
      name %in% c("MA","PI","CE","RN","PB","PE","AL","SE","BA") ~ "Northeast",
      name %in% c("MG","ES","RJ","SP") ~ "Southeast",
      name %in% c("PR","SC","RS") ~ "South",
      name %in% c("MT","MS","GO","DF") ~ "Central-West",
      TRUE ~ "Other"
    )
  )

g <- tbl_graph(nodes = nodes_net, edges = edges_net, directed = TRUE) |>
  activate(nodes) |>
  mutate(
    betweenness  = centrality_betweenness(weights = weight, directed = TRUE),
    in_strength  = centrality_degree(weights = weight, mode = "in"),
    out_strength = centrality_degree(weights = weight, mode = "out"),
    hub_score    = centrality_hub()
  )

message("  Top 10 states by betweenness centrality:")
g |> activate(nodes) |> as_tibble() |>
  arrange(desc(betweenness)) |>
  select(name, region, betweenness, in_strength) |>
  head(10) |>
  print()

p_network <- ggraph(g, layout = "fr") +
  geom_edge_arc(
    aes(width = weight, alpha = weight),
    arrow     = arrow(length = unit(3, "mm"), type = "closed"),
    end_cap   = circle(4, "mm"),
    color     = "grey60"
  ) +
  geom_node_point(aes(size = in_strength, fill = region, color = region),
                   shape = 21, stroke = 1.2) +
  geom_node_text(aes(label = name, size = log1p(betweenness)),
                  repel = TRUE, fontface = "bold", color = "grey10",
                  max.overlaps = 20) +
  scale_edge_width(range = c(0.5, 4), guide = "none") +
  scale_edge_alpha(range = c(0.2, 0.8), guide = "none") +
  scale_size_continuous(range = c(3, 14), name = "Patients\nreceived") +
  scale_fill_manual(values = PAL_REGION, name = "Region") +
  scale_color_manual(values = PAL_REGION, guide = "none") +
  labs(
    title    = "Inter-State Referral Network \u2014 HNSCC/SUS",
    subtitle = paste("Node size = in-degree (patients received) |",
                     "Edge weight = referral volume\nHNSCC/SUS 2010-2023"),
    caption  = paste("Edges \u226510 patients. Layout: Fruchterman-Reingold. ",
                     CAPTION_BASE)
  ) +
  theme_graph(base_size = 13) +
  theme(plot.title    = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 11, color = "grey40"),
        plot.caption  = element_text(size = 9, color = "grey50"),
        legend.position = "right")

save_plot(p_network, "adv_G1_referral_network", "advanced", w = 14, h = 11)

p_betweenness <- g |>
  activate(nodes) |>
  as_tibble() |>
  filter(region != "Other") |>
  ggplot(aes(x = fct_reorder(name, betweenness), y = betweenness, fill = region)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = PAL_REGION, name = "Region") +
  scale_y_continuous(labels = comma_format()) +
  coord_flip() +
  labs(
    title    = "Betweenness Centrality by State",
    subtitle = paste("States with high betweenness act as 'bridges'",
                     "in the national oncological referral network\nHNSCC/SUS 2010-2023"),
    x = NULL, y = "Betweenness centrality",
    caption  = paste("Directed, weighted graph. ", CAPTION_BASE)
  ) + theme_pub

save_plot(p_betweenness, "adv_G2_betweenness_by_state", "advanced", w = 12, h = 8)

# Save network metrics
g |> activate(nodes) |> as_tibble() |>
  write_csv("output/tables/network_metrics.csv")
message("  \u2713 adv_G1,G2 Network analysis")

# =============================================================================
#  H. COMPOSITE SUPPLEMENTARY FIGURE (Advanced — main paper scope)
# =============================================================================

message("\n  H. Composite supplementary figure")

old <- theme_get(); theme_set(theme_bw(base_size = 11))

fig_adv <- (p_blocks | p_frailty) / (p_moran | p_betweenness) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    title   = "Advanced Analyses \u2014 Regional Disparities in HNSCC/SUS",
    caption = paste(
      "A: Sequential Cox (disparity decomposition, ref: South)",
      "| B: Hospital frailty effects (Gamma-Frailty; \u03B8 =",
      round(cox_store$frailty_theta, 3), ")",
      "| C: Moran\u2019s I spatial autocorrelation",
      "| D: Referral network betweenness\n", CAPTION_BASE
    ),
    tag_levels = "A",
    theme = theme(
      plot.title   = element_text(size = 14, face = "bold"),
      plot.caption = element_text(size = 9, color = "grey50")
    )
  )
save_plot(fig_adv, "adv_H_composite_advanced", "advanced", w = 18, h = 14)
theme_set(old)

message("\n  Referral network analyses complete.")
message("  Outputs in: output/figures/advanced/")
message("  network_metrics.csv: output/tables/network_metrics.csv")
