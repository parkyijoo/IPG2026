# Site-level figures and the aggregate tables derived from them.
# Each function reads from result_dir / local_dir and writes to output_dir
# (see common.R). Execute.R calls them in order.

library(survival)
library(patchwork)

save_fig <- function(p, name, width, height) {
  for (fmt in c("pdf", "png")) {
    path <- file.path(output_dir, fmt, paste0(name, ".", fmt))
    if (inherits(p, "ggsurvplot")) {
      # ggsave() cannot draw a ggsurvplot with recent survminer versions
      if (fmt == "pdf") pdf(path, width = width, height = height)
      else png(path, width = width, height = height, units = "in", res = 300)
      print(p, newpage = FALSE)
      dev.off()
    } else {
      ggsave(path, p, width = width, height = height, dpi = 300)
    }
  }
}

# KM summary of one group of device episodes (time to replacement)
km_summary_row <- function(df) {
  fit <- survfit(Surv(time_days, event_repl) ~ 1, data = df, conf.type = "log-log")
  tb  <- summary(fit)$table
  tibble::tibble(
    n_devices       = nrow(df),
    n_events        = sum(df$event_repl),
    n_censored      = sum(df$status == 0L),
    n_death         = sum(df$status == 2L),
    median_days     = unname(tb["median"]),
    median_lcl_days = unname(tb[grep("LCL", names(tb))[1]]),
    median_ucl_days = unname(tb[grep("UCL", names(tb))[1]])
  )
}

closed_stats <- function(df, extra = TRUE) {
  x <- df$time_days[df$event_repl == 1]
  has <- length(x) > 0
  out <- tibble::tibble(
    closed_mean_days   = if (has) mean(x) else NA_real_,
    closed_sd_days     = if (length(x) > 1) sd(x) else NA_real_,
    closed_median_days = if (has) median(x) else NA_real_,
    closed_q1_days     = if (has) unname(quantile(x, 0.25)) else NA_real_,
    closed_q3_days     = if (has) unname(quantile(x, 0.75)) else NA_real_,
    closed_min_days    = if (has) min(x) else NA_real_,
    closed_max_days    = if (has) max(x) else NA_real_
  )
  if (!extra) out <- out[, c("closed_mean_days", "closed_median_days")]
  out
}

bin_closed <- function(df, ..., bin_days = 183) {
  df %>%
    filter(event_repl == 1L) %>%
    mutate(bin_start_days = floor(time_days / bin_days) * bin_days) %>%
    count(..., bin_start_days, name = "n_devices") %>%
    mutate(bin_end_days = bin_start_days + bin_days)
}


# --- Fig 1. Annual first implants by model ------------------------------------
fig01_annual_implant <- function() {
  qp <- read_result("qualified_person.csv") %>%
    mutate(index_year = as.integer(format(as.Date(index_date), "%Y")),
           model_name = factor(model_name, levels = model_order))

  annual <- qp %>% count(index_year, model_name, .drop = FALSE)
  totals <- annual %>%
    group_by(index_year) %>%
    summarise(total = sum(n, na.rm = TRUE), .groups = "drop")

  p <- ggplot(annual, aes(index_year, n, fill = model_name)) +
    geom_col(width = 0.7, color = "white", linewidth = 0.3) +
    geom_text(data = totals, aes(index_year, total, label = total, fill = NULL),
              vjust = -0.4, fontface = "bold", size = 3.5) +
    scale_fill_manual(values = model_colors, name = "Device Model", drop = FALSE) +
    scale_x_continuous(breaks = seq(min(annual$index_year), max(annual$index_year), 1)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(title = "Annual First IPG Implantation by Device Model",
         subtitle = "Non-rechargeable IPG (first implant per patient)",
         x = "Year of First Implantation", y = "Number of Patients") +
    theme_ipg() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_fig(p, "fig01_annual_implant", 10, 6)

  write_csv(annual, file.path(output_dir, "annual_implant_counts.csv"))
}


# --- Fig 2. Age-sex pyramids ----------------------------------------------------
fig02_age_distribution <- function() {
  qp <- read_result("qualified_person.csv") %>%
    mutate(gender     = factor(gender, levels = c("Male", "Female")),
           model_name = factor(model_name, levels = model_order))

  g <- qp %>%
    group_by(gender) %>%
    summarise(n = n(), median = median(age_at_index, na.rm = TRUE), .groups = "drop")
  subtitle <- paste(sprintf("%s: n=%d, median=%g yr", g$gender, g$n, g$median),
                    collapse = "   |   ")

  # 2a: by sex
  pyr <- qp %>%
    count(age_group, gender, .drop = FALSE) %>%
    mutate(n_display = ifelse(gender == "Male", -n, n))
  max_n <- max(abs(pyr$n_display), na.rm = TRUE)
  br <- seq(0, max_n, by = max(1, round(max_n / 5)))

  p2a <- ggplot(pyr, aes(age_group, n_display, fill = gender)) +
    geom_col(width = 0.75, color = "white", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "black", linewidth = 0.6) +
    geom_text(aes(label = ifelse(n > 0, n, "")),
              hjust = ifelse(pyr$gender == "Male", 1.2, -0.2), size = 3) +
    coord_flip() +
    scale_y_continuous(breaks = c(-rev(br), br[-1]), labels = abs,
                       expand = expansion(mult = c(0.15, 0.15))) +
    scale_fill_manual(values = c("Male" = "#4393C3", "Female" = "#D6604D"), name = "Gender") +
    labs(title = "Age-Sex Distribution at First IPG Implantation", subtitle = subtitle,
         x = "Age Group", y = "Number of Patients") +
    theme_ipg()
  save_fig(p2a, "fig02a_age_by_gender", 8, 6)

  # 2b: by model
  pyr_m <- qp %>%
    count(age_group, gender, model_name, .drop = FALSE) %>%
    mutate(n_display = ifelse(gender == "Male", -n, n))
  max_n2 <- pyr_m %>%
    group_by(age_group, gender) %>%
    summarise(total = sum(abs(n_display), na.rm = TRUE), .groups = "drop") %>%
    pull(total) %>% max(na.rm = TRUE)
  br2 <- seq(0, max_n2, by = max(1, round(max_n2 / 5)))

  p2b <- ggplot(pyr_m, aes(age_group, n_display, fill = model_name)) +
    geom_col(width = 0.75, color = "white", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "black", linewidth = 1) +
    coord_flip() +
    scale_y_continuous(breaks = c(-rev(br2), br2[-1]), labels = abs,
                       expand = expansion(mult = c(0.15, 0.15))) +
    scale_fill_manual(values = model_colors, name = "Device Model", drop = FALSE) +
    annotate("text", x = 0.5, y = -max_n2 * 0.5, label = "Male",
             fontface = "bold", color = "grey40", size = 4) +
    annotate("text", x = 0.5, y = max_n2 * 0.5, label = "Female",
             fontface = "bold", color = "grey40", size = 4) +
    labs(title = "Age-Sex Distribution by Device Model", subtitle = subtitle,
         x = "Age Group", y = "Number of Patients") +
    theme_ipg()
  save_fig(p2b, "fig02b_age_by_model", 8, 6)

  write_csv(qp %>% count(age_group, gender, model_name, .drop = FALSE, name = "n_persons"),
            file.path(output_dir, "age_gender_distribution.csv"))
}


# --- Fig 3. Baseline demographics by model --------------------------------------
fig03_baseline_characteristics <- function() {
  qp <- read_result("qualified_person.csv") %>%
    mutate(model_name = factor(model_name, levels = model_order),
           gender     = factor(gender, levels = c("Male", "Female")))

  age_model <- qp %>%
    count(model_name, age_group, .drop = FALSE) %>%
    group_by(model_name) %>% mutate(prop = n / sum(n)) %>% ungroup()

  gender_model <- qp %>%
    count(model_name, gender, .drop = FALSE) %>%
    group_by(model_name) %>%
    mutate(prop = n / sum(n), label = sprintf("%d (%.0f%%)", n, prop * 100)) %>%
    ungroup()

  pa <- ggplot(age_model, aes(model_name, prop, fill = age_group)) +
    geom_col(width = 0.7, color = "white", linewidth = 0.3) +
    scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.02))) +
    scale_fill_brewer(palette = "YlOrRd", name = "Age Group") +
    labs(title = "A. Age Group Distribution by Device Model", x = NULL, y = "Proportion") +
    theme_ipg() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  pb <- ggplot(gender_model, aes(model_name, prop, fill = gender)) +
    geom_col(width = 0.7, color = "white", linewidth = 0.3) +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5), size = 3) +
    scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.02))) +
    scale_fill_manual(values = c("Male" = "#4393C3", "Female" = "#D6604D"), name = "Gender") +
    labs(title = "B. Gender Distribution by Device Model", x = NULL, y = "Proportion") +
    theme_ipg() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  p <- pa / pb +
    plot_annotation(title = "Baseline Demographic Characteristics by Device Model",
                    subtitle = "First IPG implantation cohort") &
    theme_ipg()
  save_fig(p, "fig03_baseline_characteristics", 10, 10)
}


# --- Fig 4. Number of implants per patient --------------------------------------
fig04_implant_count <- function() {
  per_person <- read_result("IPG_implant_seq.csv") %>%
    assign_person_id() %>%
    group_by(person_id) %>%
    summarise(n_implants  = max(implant_seq),
              first_model = model_name[which.min(implant_seq)], .groups = "drop") %>%
    mutate(first_model = factor(first_model, levels = model_order))

  dist <- per_person %>%
    count(n_implants, name = "n_patients") %>%
    mutate(label = sprintf("%d (%.1f%%)", n_patients, n_patients / sum(n_patients) * 100))

  p4a <- ggplot(dist, aes(factor(n_implants), n_patients)) +
    geom_col(fill = "#2166AC", width = 0.6, alpha = 0.85) +
    geom_text(aes(label = label), vjust = -0.4, size = 3.5, fontface = "bold") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = "Distribution of IPG Implantation Count per Patient",
         subtitle = "Including first implant and all subsequent replacements",
         x = "Number of Implantations", y = "Number of Patients") +
    theme_ipg()
  save_fig(p4a, "fig04a_implant_count", 8, 6)

  by_model <- per_person %>% count(n_implants, first_model, .drop = FALSE, name = "n_patients")
  totals <- by_model %>%
    group_by(n_implants) %>%
    summarise(total = sum(n_patients), .groups = "drop") %>%
    mutate(label = sprintf("%d (%.1f%%)", total, total / sum(total) * 100))

  p4b <- ggplot(by_model, aes(factor(n_implants), n_patients, fill = first_model)) +
    geom_col(width = 0.6, color = "white", linewidth = 0.3) +
    geom_text(data = totals, aes(factor(n_implants), total, label = label, fill = NULL),
              vjust = -0.4, size = 3.5, fontface = "bold") +
    scale_fill_manual(values = model_colors, name = "First Device Model", drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = "Distribution of IPG Implantation Count per Patient",
         subtitle = "Stacked by first implanted device model",
         x = "Number of Implantations", y = "Number of Patients") +
    theme_ipg()
  save_fig(p4b, "fig04b_implant_count_by_model", 8, 6)

  write_csv(by_model, file.path(output_dir, "implant_count_distribution.csv"))
}


# --- Fig 5. Interval to replacement by model ------------------------------------
fig05_inter_implant_interval <- function() {
  ep_all <- build_device_episodes()

  write_aggregate(
    ep_all %>%
      filter(plausibility != "ok") %>%
      count(device_model, plausibility, name = "n_episodes") %>%
      mutate(analysis = "fig05_interval_by_model"),
    "implausible_intervals_fig05.csv", count_cols = "n_episodes")

  ep <- ep_all %>%
    filter(plausibility == "ok", !is.na(device_model)) %>%
    mutate(event_repl   = as.integer(status == 1L),
           device_model = droplevels(factor(device_model, levels = model_order)))

  smry <- ep %>%
    group_by(device_model) %>%
    group_modify(~ bind_cols(km_summary_row(.x), closed_stats(.x))) %>%
    ungroup()
  write_aggregate(smry, "interval_summary.csv",
                  count_cols = c("n_devices", "n_events", "n_censored", "n_death"))
  write_aggregate(bin_closed(ep, device_model), "interval_histogram.csv",
                  count_cols = "n_devices")

  closed <- ep %>% filter(event_repl == 1L) %>% mutate(years = days_to_years(time_days))
  if (nrow(closed) == 0) {
    message("    fig05: no replacements at this database, figure skipped")
    return(invisible())
  }

  labs_df <- smry %>%
    mutate(label = sprintf("n=%d (%d replaced)\nKM median=%s y", n_devices, n_events,
                           ifelse(is.na(median_days), "NR",
                                  sprintf("%.1f", days_to_years(median_days)))))
  y_top <- max(closed$years, na.rm = TRUE) * 1.05

  p <- ggplot(closed, aes(device_model, years, fill = device_model)) +
    geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.15, alpha = 0.4, size = 1.5, color = "grey30") +
    geom_text(data = labs_df, aes(device_model, y_top, label = label),
              inherit.aes = FALSE, size = 3, lineheight = 0.85, vjust = 0) +
    scale_fill_manual(values = model_colors, guide = "none") +
    labs(title = "Interval to replacement by device model",
         subtitle = "Box: replaced devices only. Median: Kaplan-Meier over all devices",
         x = "Device model", y = "Interval to replacement (years)") +
    theme_ipg()
  save_fig(p, "fig05_inter_implant_interval", 9, 6)
}


# --- Fig 6. Time to first replacement (KM + competing risk) ---------------------
fig06_kaplan_meier <- function() {
  ep_all <- build_device_episodes()
  write_aggregate(episode_rule_summary(ep_all), "episode_rule_summary.csv",
                  count_cols = c("n_episodes", "n_first_devices", "n_merged_events",
                                 "n_mixed_model_events", "n_early_revision", "n_replaced",
                                 "n_above_upper_bound", "n_died_in_situ"))
  ep <- ep_all %>%
    filter(ipg_number == 1) %>%
    mutate(first_model = factor(device_model, levels = model_order))

  n_before <- nrow(ep)
  excluded <- ep %>% filter(plausibility != "ok")
  ep <- ep %>%
    filter(plausibility == "ok", !is.na(first_model)) %>%
    mutate(first_model = droplevels(first_model),
           event_repl  = as.integer(status == 1L))
  message("    fig06: ", nrow(ep), " first devices (", nrow(excluded), " implausible)")

  write_aggregate(
    excluded %>%
      count(device_model, plausibility, name = "n_episodes") %>%
      mutate(analysis = "fig06_first_replacement",
             n_eligible_before_exclusion = n_before),
    "implausible_intervals_fig06.csv", count_cols = "n_episodes")

  if (nrow(ep) == 0 || sum(ep$event_repl) == 0) {
    # empty tables with the right columns, so Aggregate.R can still bind them
    write_aggregate(km_table_on_grid(survfit(Surv(1, 0) ~ 1))[0, ] %>%
                      mutate(estimator = character(), endpoint = character()),
                    "km_survival_table.csv")
    write_aggregate(
      tibble::tibble(strata = character(), n = integer(), n_events = integer(),
                     median_days = numeric(), median_lcl_days = numeric(),
                     median_ucl_days = numeric(), rmean_days = numeric(),
                     n_death_competing = integer(), n_censored = integer()),
      "km_summary.csv")
    message("    fig06: no replacements among first devices, figure skipped")
    return(invisible())
  }

  # Kaplan-Meier, death censored
  fit <- survfit(Surv(time_days, event_repl) ~ first_model, data = ep)
  one_model <- levels(ep$first_model)[1]
  write_aggregate(km_table_on_grid(fit, single_stratum = one_model) %>%
                    mutate(estimator = "kaplan_meier", endpoint = "replacement"),
                  "km_survival_table.csv", count_cols = c("n_risk", "n_event", "n_censor"))

  # Aalen-Johansen, death as competing risk
  tryCatch({
    ep_cr <- ep %>% mutate(event_cr = factor(status, levels = 0:2,
                                             labels = c("censored", "replacement", "death")))
    s <- summary(survfit(Surv(time_days, event_cr) ~ first_model, data = ep_cr),
                 times = KM_GRID_DAYS, extend = TRUE)
    states <- if (!is.null(s$states)) s$states else colnames(s$pstate)
    write_aggregate(
      tibble::tibble(
        strata = if (is.null(s$strata)) rep(one_model, length(s$time))
                 else sub("^[^=]*=", "", as.character(s$strata)),
        time_days       = s$time,
        n_risk          = s$n.risk[, 1],
        cif_replacement = s$pstate[, match("replacement", states)],
        cif_death       = s$pstate[, match("death", states)],
        estimator       = "aalen_johansen",
        endpoint        = "replacement_death_competing"),
      "cif_replacement_table.csv", count_cols = "n_risk")
  }, error = function(e) {
    message("    fig06: competing-risk estimate failed (", conditionMessage(e), ")")
  })

  tb <- summary(fit)$table
  if (is.null(dim(tb))) tb <- t(as.matrix(tb))
  rmean_col <- intersect(c("rmean", "*rmean"), colnames(tb))  # name differs by survival version
  strata_names <- rownames(tb)
  if (is.null(strata_names)) strata_names <- levels(ep$first_model)[1]
  km_summary <- tibble::tibble(
    strata          = sub("^[^=]*=", "", strata_names),
    n               = as.numeric(tb[, "records"]),
    n_events        = as.numeric(tb[, "events"]),
    median_days     = as.numeric(tb[, "median"]),
    median_lcl_days = as.numeric(tb[, grep("LCL", colnames(tb))[1]]),
    median_ucl_days = as.numeric(tb[, grep("UCL", colnames(tb))[1]]),
    rmean_days      = if (length(rmean_col)) as.numeric(tb[, rmean_col[1]]) else NA_real_
  ) %>%
    left_join(ep %>%
                group_by(strata = as.character(first_model)) %>%
                summarise(n_death_competing = sum(status == 2L),
                          n_censored = sum(status == 0L), .groups = "drop"),
              by = "strata")
  write_aggregate(km_summary, "km_summary.csv",
                  count_cols = c("n", "n_events", "n_death_competing", "n_censored"))

  plot_data <- ep %>% mutate(time_years = days_to_years(time_days))
  p <- survminer::ggsurvplot(
    survfit(Surv(time_years, event_repl) ~ first_model, data = plot_data),
    data = plot_data,
    palette = unname(model_colors[levels(plot_data$first_model)]),
    risk.table = TRUE, risk.table.col = "strata", risk.table.height = 0.3,
    pval = FALSE, conf.int = TRUE, conf.int.alpha = 0.15,
    xlab = "Time since first implantation (years)",
    ylab = "Probability of no replacement",
    title = "Time to first IPG replacement by device model",
    subtitle = sprintf("Kaplan-Meier; deaths with device in situ: %d",
                       sum(plot_data$status == 2L)),
    legend.title = "Device model", ggtheme = theme_ipg(), break.time.by = 2)
  save_fig(p, "fig06_kaplan_meier", 10, 8)
}


# --- Fig 7. Model transitions (alluvial) ----------------------------------------
fig07_model_transition <- function() {
  library(ggalluvial)
  stage_labels <- c(implant_1 = "1st Implant", implant_2 = "2nd Implant",
                    implant_3 = "3rd Implant")

  wide <- read_result("IPG_implant_seq.csv") %>%
    assign_person_id() %>%
    filter(implant_seq <= 3) %>%
    group_by(person_id) %>% filter(max(implant_seq) >= 2) %>% ungroup() %>%
    mutate(model_name = factor(model_name, levels = model_order)) %>%
    select(person_id, implant_seq, model_name) %>%
    tidyr::pivot_wider(names_from = implant_seq, values_from = model_name,
                       names_prefix = "implant_")

  flows <- wide %>%
    count(across(starts_with("implant_")), name = "freq") %>%
    suppress_small_cells("freq") %>%
    filter(!is.na(freq))

  long <- flows %>%
    mutate(id = row_number()) %>%
    tidyr::pivot_longer(starts_with("implant_"), names_to = "stage", values_to = "model") %>%
    mutate(stage = factor(stage_labels[stage],
                          levels = stage_labels[intersect(names(stage_labels), names(flows))]),
           model = factor(model, levels = model_order)) %>%
    filter(!is.na(model))

  p <- ggplot(long, aes(x = stage, stratum = model, alluvium = id, y = freq, fill = model)) +
    geom_flow(alpha = 0.4, width = 1/4) +
    geom_stratum(width = 1/4, color = "white") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
    scale_fill_manual(values = model_colors, name = "Device Model") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(title = "Device Model Transition Pattern Across Implantations",
         subtitle = "Flow from 1st to subsequent IPG implantations",
         x = NULL, y = "Number of Patients") +
    theme_ipg()
  save_fig(p, "fig07_model_transition", 10, 7)

  write_aggregate(wide %>% count(across(starts_with("implant_")), name = "freq"),
                  "model_transition_counts.csv", count_cols = "freq")
}


# --- Fig 8. Pre-implant diagnoses (1/7/30-day windows) --------------------------
fig08_pre_implant_dx <- function(top_n = 15) {
  windows <- c(fig08_pre_implant_dx_0d  = "baseline0.csv",
               fig08_pre_implant_dx_7d  = "baseline7.csv",
               fig08_pre_implant_dx_30d = "baseline30.csv")
  labels <- c("1-Day", "7-Day", "30-Day")

  for (i in seq_along(windows)) {
    df <- read_result(windows[[i]])
    top <- df %>%
      filter(condition_concept_id != 0) %>%
      group_by(condition_concept_id, concept_name) %>%
      summarise(total_n = sum(n_persons, na.rm = TRUE), .groups = "drop") %>%
      arrange(desc(total_n)) %>% slice_head(n = top_n) %>%
      pull(condition_concept_id)

    d <- df %>%
      filter(condition_concept_id %in% top) %>%
      suppress_small_cells() %>%
      filter(!is.na(n_persons)) %>%
      mutate(concept_name = truncate_name(concept_name, 40),
             model_name   = factor(model_name, levels = model_order))
    ord <- d %>%
      group_by(concept_name) %>%
      summarise(s = sum(proportion, na.rm = TRUE), .groups = "drop") %>%
      arrange(s) %>% pull(concept_name)
    d$concept_name <- factor(d$concept_name, levels = ord)

    p <- ggplot(d, aes(concept_name, proportion, fill = model_name)) +
      geom_col(position = position_dodge(width = 0.8), width = 0.7,
               color = "white", linewidth = 0.2) +
      coord_flip() +
      scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.05))) +
      scale_fill_manual(values = model_colors, name = "Device Model", drop = FALSE) +
      labs(title = paste0("Pre-Implant Diagnoses (", labels[i], " Window)"),
           subtitle = paste0("Top ", top_n, " conditions before first IPG implantation, by device model"),
           x = NULL, y = "Proportion of Patients") +
      theme_ipg() +
      theme(axis.text.y = element_text(size = 9))
    save_fig(p, names(windows)[i], 11, 8)
  }
}


# --- Fig 9. Drug use before vs after implant (dumbbell) -------------------------
fig09_drug_comparison <- function() {
  pre  <- read_result("basedrug1.csv") %>%
    select(drug_concept_id, concept_name, n_pre = n_persons, prop_pre = proportion)
  post <- read_result("afterdrug1.csv") %>%
    select(drug_concept_id, concept_name_post = concept_name,
           n_post = n_persons, prop_post = proportion)

  top <- pre %>%
    inner_join(post, by = "drug_concept_id") %>%
    filter(drug_concept_id != 0) %>%
    suppress_small_cells("n_pre") %>%
    suppress_small_cells("n_post") %>%
    filter(!is.na(n_pre), !is.na(n_post)) %>%
    mutate(change = prop_post - prop_pre,
           concept_name = truncate_name(concept_name, 50)) %>%
    arrange(desc(abs(change))) %>%
    slice_head(n = 20) %>%
    mutate(concept_name = reorder(concept_name, change))

  p <- ggplot(top, aes(y = concept_name)) +
    geom_segment(aes(x = prop_pre, xend = prop_post, yend = concept_name),
                 color = "grey60", linewidth = 0.8) +
    geom_point(aes(x = prop_pre), color = "#4393C3", size = 3) +
    geom_point(aes(x = prop_post), color = "#D6604D", size = 3) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    scale_x_continuous(labels = percent_format(), expand = expansion(mult = c(0.02, 0.1))) +
    annotate("text", x = max(top$prop_post) * 0.95, y = 1.5,
             label = "Blue = Pre (1 day)   Red = Post (1 day)",
             size = 3, hjust = 1, color = "grey40") +
    labs(title = "Drug Utilization Change: Pre- vs Post-Implantation",
         subtitle = "Top 20 drugs by absolute proportion change (1-day window)",
         x = "Proportion of Patients", y = NULL) +
    theme_ipg() +
    theme(axis.text.y = element_text(size = 8.5))
  save_fig(p, "fig09_drug_comparison", 12, 9)
}


# --- Fig 10. Diagnoses within 1 year after implant ------------------------------
fig10_post_implant_dx <- function(top_n = 20) {
  cond <- read_result("cond_post.csv")

  # cond_post has no person id; first implant date + model identifies a patient
  total <- cond %>% filter(implant_seq == 1) %>% distinct(implant_date, model_name) %>% nrow()
  if (total == 0) total <- nrow(read_result("qualified_person.csv"))

  agg <- cond %>%
    filter(condition_concept_id != 0,
           cond_days_from_index >= 0, cond_days_from_index <= 365) %>%
    distinct(implant_date, model_name, condition_concept_id, concept_name) %>%
    count(condition_concept_id, concept_name, name = "n_persons") %>%
    mutate(proportion = n_persons / total) %>%
    suppress_small_cells() %>%
    filter(!is.na(n_persons))

  top <- agg %>%
    arrange(desc(n_persons)) %>% slice_head(n = top_n) %>%
    mutate(concept_name = truncate_name(concept_name, 55))

  p <- ggplot(top, aes(proportion, reorder(concept_name, proportion))) +
    geom_col(fill = "#D6604D", alpha = 0.85, width = 0.7) +
    geom_text(aes(label = sprintf("%.1f%% (n=%d)", proportion * 100, n_persons)),
              hjust = -0.05, size = 3) +
    scale_x_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.25))) +
    labs(title = "Diagnoses Within 1 Year After First IPG Implantation",
         subtitle = sprintf("Top %d conditions (N = %d patients at first implant)", top_n, total),
         x = "Proportion of Patients", y = NULL) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 9))
  save_fig(p, "fig10_post_implant_dx", 11, 8)

  write_csv(agg %>%
              mutate(total_persons = total) %>%
              select(condition_concept_id, concept_name, n_persons, total_persons, proportion),
            file.path(output_dir, "post_implant_dx_1yr.csv"))
}


# --- Fig 11. Replacement interval by IPG number ---------------------------------
fig11_longevity_by_ipg_number <- function() {
  ep_all <- build_device_episodes()
  write_csv(ep_all, file.path(local_dir, "device_episodes.csv"))  # stays at the site

  write_aggregate(
    ep_all %>%
      filter(plausibility != "ok") %>%
      count(device_model, ipg_number, plausibility, name = "n_episodes") %>%
      mutate(analysis = "fig11_longevity_by_sequence"),
    "implausible_intervals_fig11.csv", count_cols = "n_episodes")

  ep <- ep_all %>%
    filter(plausibility == "ok", !is.na(device_model)) %>%
    mutate(event_repl = as.integer(status == 1L),
           seq_group  = factor(ifelse(ipg_number >= 4, "4+", as.character(ipg_number)),
                               levels = c("1", "2", "3", "4+")))
  message("    fig11: ", nrow(ep), " episodes, ", sum(ep$event_repl), " replacements")

  if (nrow(ep) == 0 || sum(ep$event_repl) == 0) {
    message("    fig11: no replacements at this database, figure skipped")
    return(invisible())
  }

  cnt <- c("n_devices", "n_events", "n_censored", "n_death")
  smry <- ep %>%
    group_by(device_model, ipg_number) %>%
    group_modify(~ bind_cols(km_summary_row(.x), closed_stats(.x, extra = FALSE))) %>%
    ungroup()
  write_aggregate(smry, "longevity_summary.csv", count_cols = cnt)

  km_seq <- km_table_on_grid(
    survfit(Surv(time_days, event_repl) ~ device_model + seq_group, data = ep)) %>%
    tidyr::separate(strata, into = c("device_model", "seq_group"),
                    sep = ", *seq_group=", fill = "right", extra = "merge") %>%
    mutate(device_model = sub("^device_model=", "", device_model), endpoint = "replacement")
  write_aggregate(km_seq, "longevity_km_by_sequence.csv",
                  count_cols = c("n_risk", "n_event", "n_censor"))

  # consecutive closed intervals within the same patient
  paired <- ep %>%
    filter(event_repl == 1L) %>%
    arrange(person_id, ipg_number) %>%
    group_by(person_id) %>%
    mutate(next_days = ifelse(lead(ipg_number) == ipg_number + 1L, lead(time_days), NA_real_)) %>%
    ungroup() %>%
    filter(!is.na(next_days)) %>%
    mutate(delta_days = next_days - time_days,
           pair_label = paste0(ipg_number, "->", ipg_number + 1L))

  write_aggregate(
    paired %>%
      group_by(device_model, pair_label) %>%
      summarise(n_pairs = n(), n_patients = n_distinct(person_id),
                mean_delta_days = mean(delta_days), sd_delta_days = sd(delta_days),
                median_delta_days = median(delta_days),
                q1_delta_days = quantile(delta_days, 0.25),
                q3_delta_days = quantile(delta_days, 0.75),
                n_shorter = sum(delta_days < 0), .groups = "drop"),
    "longevity_within_person.csv", count_cols = c("n_pairs", "n_patients", "n_shorter"))
  write_aggregate(
    paired %>%
      summarise(device_model = "All", pair_label = "any consecutive pair",
                n_pairs = n(), n_patients = n_distinct(person_id),
                mean_delta_days = mean(delta_days), sd_delta_days = sd(delta_days),
                median_delta_days = median(delta_days), n_shorter = sum(delta_days < 0)),
    "longevity_within_person_overall.csv", count_cols = c("n_pairs", "n_patients", "n_shorter"))

  # Cox model for IPG number, robust SE by patient; pooled centrally by meta-analysis
  # (Aggregate.R, per `analysis`). Primary population: dual-channel devices, because
  # a single-channel device may be followed by the contralateral one rather than
  # by its own replacement.
  fit_trend <- function(d, analysis) {
    base <- tibble::tibble(analysis = analysis, term = "ipg_number", n_devices = nrow(d),
                           n_events = sum(d$event_repl), n_patients = n_distinct(d$person_id))
    spec <- "coxph(Surv(time_days, replacement) ~ ipg_number + strata(device_model), cluster = person)"
    tryCatch({
      sm <- summary(coxph(Surv(time_days, event_repl) ~ ipg_number + strata(device_model),
                          data = d, cluster = person_id, robust = TRUE))
      se <- if ("robust se" %in% colnames(sm$coefficients)) sm$coefficients[, "robust se"]
            else sm$coefficients[, "se(coef)"]
      base %>% mutate(coef = unname(sm$coefficients[, "coef"]), se_coef = unname(se),
                      hr = unname(sm$conf.int[, "exp(coef)"]),
                      hr_lcl = unname(sm$conf.int[, 3]), hr_ucl = unname(sm$conf.int[, 4]),
                      model_spec = spec, status = "ok", message = "")
    }, error = function(e) {
      message("    fig11: trend model '", analysis, "' failed (", conditionMessage(e), ")")
      base %>% mutate(coef = NA_real_, se_coef = NA_real_, hr = NA_real_,
                      hr_lcl = NA_real_, hr_ucl = NA_real_,
                      model_spec = spec, status = "failed", message = conditionMessage(e))
    })
  }
  ep_ub <- ep_all %>%
    filter(!above_upper_bound, !is.na(device_model)) %>%
    mutate(event_repl = as.integer(status == 1L))
  trend <- bind_rows(
    fit_trend(filter(ep, channel == "dual"),   "dual_channel"),     # primary
    fit_trend(ep,                              "all_devices"),
    fit_trend(filter(ep, channel == "single"), "single_channel"),
    fit_trend(filter(ep_ub, channel == "dual"), "dual_channel_upper_bound"))
  write_aggregate(trend, "longevity_trend_model.csv",
                  count_cols = c("n_devices", "n_events", "n_patients"))

  write_aggregate(bin_closed(ep, device_model, ipg_number), "longevity_histogram.csv",
                  count_cols = "n_devices")

  # figure
  med <- smry %>%
    filter(!is.na(median_days)) %>%
    mutate(across(c(median_days, median_lcl_days, median_ucl_days), days_to_years,
                  .names = "{.col}_y"))

  pa <- if (nrow(med) > 0) {
    ggplot(med, aes(ipg_number, median_days_y, colour = device_model)) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 2.4) +
      geom_errorbar(aes(ymin = median_lcl_days_y, ymax = median_ucl_days_y),
                    width = 0.12, linewidth = 0.5, na.rm = TRUE) +
      scale_colour_manual(values = model_colors, name = "Device model") +
      scale_x_continuous(breaks = seq_len(max(med$ipg_number, na.rm = TRUE))) +
      scale_y_continuous(limits = c(0, NA)) +
      labs(title = "Time to replacement by replacement number",
           subtitle = "Kaplan-Meier median with 95% CI",
           x = "IPG number", y = "Median time to replacement (years)") +
      theme_ipg()
  } else {
    ggplot() + annotate("text", x = 0, y = 0, label = "Median not reached") + theme_void()
  }

  pb <- if (nrow(paired) > 0) {
    ggplot(paired, aes(pair_label, days_to_years(delta_days))) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
      geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.6, fill = "grey85") +
      geom_jitter(aes(colour = device_model), width = 0.12, alpha = 0.6, size = 1.6) +
      scale_colour_manual(values = model_colors, name = "Device model") +
      labs(title = "Within-patient change between consecutive devices",
           subtitle = sprintf("%d pairs from %d patients; below zero = shorter next interval",
                              nrow(paired), n_distinct(paired$person_id)),
           x = "Consecutive device pair", y = "Change in interval (years)") +
      theme_ipg()
  } else {
    ggplot() + annotate("text", x = 0, y = 0, label = "No consecutive closed pairs") + theme_void()
  }

  save_fig(pa / pb + plot_annotation(tag_levels = "A"), "fig11_longevity_by_ipg_number", 10, 11)
}


# --- Fig 12. Drug use by window -------------------------------------------------
fig12_drug_by_window <- function(top_n = 20) {
  files <- c(fig12_pre_drug_1d   = "basedrug1.csv",  fig12_pre_drug_7d   = "basedrug7.csv",
             fig12_pre_drug_30d  = "basedrug30.csv", fig12_post_drug_1d  = "afterdrug1.csv",
             fig12_post_drug_7d  = "afterdrug7.csv", fig12_post_drug_30d = "afterdrug30.csv")
  window <- rep(c("1-Day", "7-Day", "30-Day"), 2)
  side   <- rep(c("Pre", "Post"), each = 3)

  for (i in seq_along(files)) {
    d <- read_result(files[[i]]) %>%
      filter(drug_concept_id != 0) %>%
      suppress_small_cells() %>%
      filter(!is.na(n_persons)) %>%
      arrange(desc(n_persons)) %>%
      slice_head(n = top_n) %>%
      mutate(concept_name = truncate_name(concept_name, 50))
    if (nrow(d) == 0) next
    d$concept_name <- factor(d$concept_name, levels = d$concept_name[order(d$proportion)])

    p <- ggplot(d, aes(proportion, concept_name)) +
      geom_col(fill = if (side[i] == "Pre") "#4393C3" else "#D6604D", alpha = 0.85, width = 0.7) +
      geom_text(aes(label = sprintf("%.1f%% (n=%d)", proportion * 100, n_persons)),
                hjust = -0.05, size = 3) +
      scale_x_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.25))) +
      labs(title = paste0(side[i], "-Implant Drug Utilization (", window[i], " Window)"),
           subtitle = paste0("Top ", top_n, " drugs"),
           x = "Proportion of Patients", y = NULL) +
      theme_ipg() +
      theme(axis.text.y = element_text(size = 9))
    save_fig(p, names(files)[i], 11, 8)
  }
}


FIGURES <- c("fig01_annual_implant", "fig02_age_distribution",
             "fig03_baseline_characteristics", "fig04_implant_count",
             "fig05_inter_implant_interval", "fig06_kaplan_meier",
             "fig07_model_transition", "fig08_pre_implant_dx",
             "fig09_drug_comparison", "fig10_post_implant_dx",
             "fig11_longevity_by_ipg_number", "fig12_drug_by_window")
