library(dplyr)
library(readr)
library(purrr)
library(tidyr)
source("R/pooling.R")

aggregate_results <- function(collected_dir, output_dir = file.path(collected_dir, "merged")) {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  sites <- list.dirs(collected_dir, recursive = FALSE, full.names = TRUE)
  sites <- sites[sites != normalizePath(output_dir, mustWork = FALSE)]
  sites <- sites[basename(sites) != "local_only"]

  if (length(sites) == 0) {
    stop("No site folders found in: ", collected_dir)
  }

  message("Found ", length(sites), " site(s): ",
          paste(basename(sites), collapse = ", "))

  merge_csv <- function(filename) {
    map_dfr(sites, function(site_dir) {
      path <- file.path(site_dir, filename)
      if (!file.exists(path)) return(NULL)

      df <- read_csv(path, show_col_types = FALSE)
      df$database_id <- basename(site_dir)
      df
    })
  }

  # --- 1. Metadata ---
  meta <- merge_csv("metadata.csv")
  if (nrow(meta) > 0) {
    write_csv(meta, file.path(output_dir, "metadata_all.csv"))
    message("  Saved: metadata_all.csv")
  }

  # --- 2. Attrition ---
  attrition <- merge_csv("attrition.csv")
  if (nrow(attrition) > 0) {
    write_csv(attrition, file.path(output_dir, "attrition_all.csv"))
    message("  Saved: attrition_all.csv")
  }

  # --- 3. Baseline conditions & drugs ---
  for (f in c("baseline0.csv", "baseline7.csv", "baseline30.csv",
              "basedrug1.csv", "basedrug7.csv", "basedrug30.csv",
              "afterdrug1.csv", "afterdrug7.csv", "afterdrug30.csv")) {
    merged <- merge_csv(f)
    if (nrow(merged) > 0) {
      out_name <- sub("\\.csv$", "_all.csv", f)
      write_csv(merged, file.path(output_dir, out_name))
      message("  Saved: ", out_name)
    }
  }

  # --- 4. Baseline characteristics summary ---
  bc <- merge_csv("baseline_characteristics.csv")
  if (nrow(bc) > 0) {
    write_csv(bc, file.path(output_dir, "baseline_characteristics_all.csv"))

    bc_pooled <- bc %>%
      group_by(model_name) %>%
      summarise(
        n_sites  = n_distinct(database_id),
        n        = sum(n,        na.rm = TRUE),
        n_male   = sum(n_male,   na.rm = TRUE),
        n_female = sum(n_female, na.rm = TRUE),
        mean_age = round(weighted.mean(mean_age, n, na.rm = TRUE), 1),
        .groups  = "drop"
      )
    write_csv(bc_pooled, file.path(output_dir, "baseline_characteristics_pooled.csv"))
    message("  Saved: baseline_characteristics_all.csv + baseline_characteristics_pooled.csv")
  }

  # --- 5. Incidence rates ---
  inc_model <- merge_csv("incidence_by_model.csv")
  if (nrow(inc_model) > 0) {
    write_csv(inc_model, file.path(output_dir, "incidence_by_model_all.csv"))

    inc_model_pooled <- inc_model %>%
      group_by(model_name, condition_concept_id, concept_name) %>%
      summarise(
        n_sites    = n_distinct(database_id),
        n_cases    = sum(n_cases,    na.rm = TRUE),
        n_at_risk  = sum(n_at_risk,  na.rm = TRUE),
        person_years = sum(person_years, na.rm = TRUE),
        .groups    = "drop"
      ) %>%
      mutate(
        cumulative_incidence = ifelse(n_at_risk > 0, n_cases / n_at_risk, NA_real_),
        rate_per_1000_py     = ifelse(person_years > 0, 1000 * n_cases / person_years, NA_real_)
      )
    write_csv(inc_model_pooled, file.path(output_dir, "incidence_by_model_pooled.csv"))
    message("  Saved: incidence_by_model_all.csv + incidence_by_model_pooled.csv")
  }

  inc_overall <- merge_csv("incidence_overall.csv")
  if (nrow(inc_overall) > 0) {
    write_csv(inc_overall, file.path(output_dir, "incidence_overall_all.csv"))

    inc_overall_pooled <- inc_overall %>%
      group_by(condition_concept_id, concept_name) %>%
      summarise(
        n_sites    = n_distinct(database_id),
        n_cases    = sum(n_cases,    na.rm = TRUE),
        n_at_risk  = sum(n_at_risk,  na.rm = TRUE),
        person_years = sum(person_years, na.rm = TRUE),
        .groups    = "drop"
      ) %>%
      mutate(
        cumulative_incidence = ifelse(n_at_risk > 0, n_cases / n_at_risk, NA_real_),
        rate_per_1000_py     = ifelse(person_years > 0, 1000 * n_cases / person_years, NA_real_)
      )
    write_csv(inc_overall_pooled, file.path(output_dir, "incidence_overall_pooled.csv"))
    message("  Saved: incidence_overall_all.csv + incidence_overall_pooled.csv")
  }

  # --- 6. Annual implant counts ---
  annual <- merge_csv("annual_implant_counts.csv")
  if (nrow(annual) > 0) {
    write_csv(annual, file.path(output_dir, "annual_implant_counts_all.csv"))

    annual_pooled <- annual %>%
      group_by(index_year, model_name) %>%
      summarise(n_sites = n_distinct(database_id),
                n = sum(n, na.rm = TRUE), .groups = "drop")
    write_csv(annual_pooled, file.path(output_dir, "annual_implant_counts_pooled.csv"))
    message("  Saved: annual_implant_counts_all.csv + annual_implant_counts_pooled.csv")
  }

  # --- 7. Age-gender-model distribution ---
  agd <- merge_csv("age_gender_distribution.csv")
  if (nrow(agd) > 0) {
    write_csv(agd, file.path(output_dir, "age_gender_distribution_all.csv"))

    agd_pooled <- agd %>%
      group_by(age_group, gender, model_name) %>%
      summarise(n_sites = n_distinct(database_id),
                n_persons = sum(n_persons, na.rm = TRUE), .groups = "drop")
    write_csv(agd_pooled, file.path(output_dir, "age_gender_distribution_pooled.csv"))
    message("  Saved: age_gender_distribution_all.csv + age_gender_distribution_pooled.csv")
  }

  # --- 8. Implant count distribution ---
  icd <- merge_csv("implant_count_distribution.csv")
  if (nrow(icd) > 0) {
    write_csv(icd, file.path(output_dir, "implant_count_distribution_all.csv"))

    icd_pooled <- icd %>%
      group_by(n_implants, first_model) %>%
      summarise(n_sites = n_distinct(database_id),
                n_patients = sum(n_patients, na.rm = TRUE), .groups = "drop")
    write_csv(icd_pooled, file.path(output_dir, "implant_count_distribution_pooled.csv"))
    message("  Saved: implant_count_distribution_all.csv + implant_count_distribution_pooled.csv")
  }

  # --- 9. Model transition counts ---
  mtc <- merge_csv("model_transition_counts.csv")
  if (nrow(mtc) > 0) {
    write_csv(mtc, file.path(output_dir, "model_transition_counts_all.csv"))

    group_cols <- intersect(c("implant_1", "implant_2", "implant_3"), names(mtc))
    mtc_pooled <- mtc %>%
      group_by(across(all_of(group_cols))) %>%
      summarise(n_sites = n_distinct(database_id),
                freq = sum(freq, na.rm = TRUE), .groups = "drop")
    write_csv(mtc_pooled, file.path(output_dir, "model_transition_counts_pooled.csv"))
    message("  Saved: model_transition_counts_all.csv + model_transition_counts_pooled.csv")
  }

  # --- 10. Post-implant diagnoses (1-year) ---
  pdx <- merge_csv("post_implant_dx_1yr.csv")
  if (nrow(pdx) > 0) {
    write_csv(pdx, file.path(output_dir, "post_implant_dx_1yr_all.csv"))

    pdx_pooled <- pdx %>%
      group_by(condition_concept_id, concept_name) %>%
      summarise(
        n_sites       = n_distinct(database_id),
        n_persons     = sum(n_persons, na.rm = TRUE),
        total_persons = sum(total_persons, na.rm = TRUE),
        .groups       = "drop"
      ) %>%
      mutate(proportion = ifelse(total_persons > 0, n_persons / total_persons, 0))
    write_csv(pdx_pooled, file.path(output_dir, "post_implant_dx_1yr_pooled.csv"))
    message("  Saved: post_implant_dx_1yr_all.csv + post_implant_dx_1yr_pooled.csv")
  }

  # --- 11. Inter-implant interval (fig05) ---
  # A. Histogram: sum bin counts across sites
  ih <- merge_csv("interval_histogram.csv")
  if (nrow(ih) > 0) {
    write_csv(ih, file.path(output_dir, "interval_histogram_all.csv"))

    ih_pooled <- ih %>%
      group_by(device_model, bin_start_days, bin_end_days) %>%
      summarise(n_sites = n_distinct(database_id),
                n_devices = sum(n_devices, na.rm = TRUE), .groups = "drop")
    write_csv(ih_pooled, file.path(output_dir, "interval_histogram_pooled.csv"))
    message("  Saved: interval_histogram_all.csv + interval_histogram_pooled.csv")
  }

  # B. Summary stats: merge only (median cannot be pooled; use for forest plots)
  is <- merge_csv("interval_summary.csv")
  if (nrow(is) > 0) {
    write_csv(is, file.path(output_dir, "interval_summary_all.csv"))
    message("  Saved: interval_summary_all.csv")
  }

  # --- 12. Longevity by IPG number (fig11) ---
  lh <- merge_csv("longevity_histogram.csv")
  if (nrow(lh) > 0) {
    write_csv(lh, file.path(output_dir, "longevity_histogram_all.csv"))

    lh_pooled <- lh %>%
      group_by(device_model, ipg_number, bin_start_days, bin_end_days) %>%
      summarise(n_sites = n_distinct(database_id),
                n_devices = sum(n_devices, na.rm = TRUE), .groups = "drop")
    write_csv(lh_pooled, file.path(output_dir, "longevity_histogram_pooled.csv"))
    message("  Saved: longevity_histogram_all.csv + longevity_histogram_pooled.csv")
  }

  ls <- merge_csv("longevity_summary.csv")
  if (nrow(ls) > 0) {
    write_csv(ls, file.path(output_dir, "longevity_summary_all.csv"))
    message("  Saved: longevity_summary_all.csv")
  }

  # --- 13. Survival tables ---
  # pool_on_grid() is in common.R
  km <- merge_csv("km_survival_table.csv")
  if (nrow(km) > 0) {
    write_csv(km, file.path(output_dir, "km_survival_table_all.csv"))
    if ("time_days" %in% names(km)) {
      write_csv(pool_on_grid(km, "strata"),
                file.path(output_dir, "km_survival_table_pooled.csv"))
      message("  Saved: km_survival_table_all.csv + km_survival_table_pooled.csv")
    } else {
      message("  WARNING: km_survival_table.csv has no time_days column; a site ",
              "ran a pre-1.1.0 package version. Pooled curve NOT produced - ",
              "ask that site to re-run before pooling.")
    }
  }

  km_seq <- merge_csv("longevity_km_by_sequence.csv")
  if (nrow(km_seq) > 0 && "time_days" %in% names(km_seq)) {
    write_csv(km_seq, file.path(output_dir, "longevity_km_by_sequence_all.csv"))
    write_csv(pool_on_grid(km_seq, c("device_model", "seq_group")),
              file.path(output_dir, "longevity_km_by_sequence_pooled.csv"))
    message("  Saved: longevity_km_by_sequence_all.csv + _pooled.csv")
  }

  # --- 14. Competing-risk cumulative incidence ---
  # Aalen-Johansen curves cannot be summed; merged only
  cif <- merge_csv("cif_replacement_table.csv")
  if (nrow(cif) > 0) {
    write_csv(cif, file.path(output_dir, "cif_replacement_table_all.csv"))
    message("  Saved: cif_replacement_table_all.csv (per-site; not pooled)")
  }

  # --- 15. Replacement-number trend: inverse-variance meta-analysis ---
  trend <- merge_csv("longevity_trend_model.csv")
  if (nrow(trend) > 0) {
    write_csv(trend, file.path(output_dir, "longevity_trend_model_all.csv"))
    # one meta-analysis per `analysis` (v1.2.0); earlier versions had a single model
    if (!"analysis" %in% names(trend)) trend$analysis <- "all_devices_v1.1"
    pool_trend <- function(usable) {
      w   <- 1 / usable$se_coef^2
      fe  <- sum(w * usable$coef) / sum(w)
      se_fe <- sqrt(1 / sum(w))
      Q   <- sum(w * (usable$coef - fe)^2)
      dfQ <- nrow(usable) - 1
      tau2 <- if (dfQ > 0) max(0, (Q - dfQ) / (sum(w) - sum(w^2) / sum(w))) else 0
      wr  <- 1 / (usable$se_coef^2 + tau2)
      re  <- sum(wr * usable$coef) / sum(wr)
      se_re <- sqrt(1 / sum(wr))
      tibble::tibble(
        model      = c("fixed_effect", "random_effects_DL"),
        coef       = c(fe, re),
        se_coef    = c(se_fe, se_re),
        hr         = exp(c(fe, re)),
        hr_lcl     = exp(c(fe, re) - 1.96 * c(se_fe, se_re)),
        hr_ucl     = exp(c(fe, re) + 1.96 * c(se_fe, se_re)),
        n_sites    = nrow(usable),
        n_devices  = sum(usable$n_devices,  na.rm = TRUE),
        n_events   = sum(usable$n_events,   na.rm = TRUE),
        n_patients = sum(usable$n_patients, na.rm = TRUE),
        Q          = Q,
        tau2       = tau2,
        I2         = if (dfQ > 0 && Q > dfQ) (Q - dfQ) / Q else 0
      )
    }
    usable <- trend %>%
      filter(status == "ok", !is.na(coef), !is.na(se_coef), se_coef > 0)
    if (nrow(usable) > 0) {
      pooled <- usable %>%
        group_by(analysis) %>%
        group_modify(~ pool_trend(.x)) %>%
        ungroup()
      write_csv(pooled, file.path(output_dir, "longevity_trend_model_pooled.csv"))
      prim <- pooled %>% filter(model == "random_effects_DL") %>%
        arrange(analysis != "dual_channel") %>% slice(1)
      message("  Saved: longevity_trend_model_all.csv + _pooled.csv  (", prim$analysis,
              ": HR per additional IPG number ", sprintf("%.2f", prim$hr), ")")
    } else {
      message("  WARNING: no site returned an estimable trend model.")
    }
  }

  # --- 16. Remaining aggregates (merge only) ---
  for (f in c("km_summary.csv",
              "longevity_within_person.csv",
              "longevity_within_person_overall.csv",
              "prior_observation_distribution.csv",
              "implausible_intervals_fig05.csv",
              "implausible_intervals_fig06.csv",
              "implausible_intervals_fig11.csv",
              "episode_rule_summary.csv",
              "run_status.csv",
              "metadata.csv")) {
    merged <- merge_csv(f)
    if (nrow(merged) > 0) {
      out_name <- sub("\\.csv$", "_all.csv", f)
      write_csv(merged, file.path(output_dir, out_name))
      message("  Saved: ", out_name)
    }
  }

  # --- 17. Completeness report ---
  expected <- c("attrition.csv", "baseline_characteristics.csv",
                "interval_summary.csv", "longevity_summary.csv",
                "km_survival_table.csv", "longevity_trend_model.csv",
                "run_status.csv", "metadata.csv")
  completeness <- purrr::map_dfr(sites, function(site_dir) {
    tibble::tibble(
      database_id = basename(site_dir),
      file        = expected,
      present     = file.exists(file.path(site_dir, expected))
    )
  })
  write_csv(completeness, file.path(output_dir, "site_completeness.csv"))
  missing <- completeness %>% filter(!present)
  if (nrow(missing) > 0) {
    message("\n  !! Missing result files:")
    for (i in seq_len(nrow(missing))) {
      message("     ", missing$database_id[i], " : ", missing$file[i])
    }
  }
  message("  Saved: site_completeness.csv")

  message("\nAggregation complete. Output: ", output_dir)
  invisible(output_dir)
}
