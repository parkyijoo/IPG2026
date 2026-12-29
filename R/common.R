library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(scales)
library(forcats)
library(stringr)

# set by Execute.R; defaults for running a figure by hand
if (!exists("result_dir")) result_dir <- "result"
if (!exists("output_dir")) output_dir <- "result"
if (!exists("local_dir"))  local_dir  <- file.path(output_dir, "local_only")
for (d in c(file.path(output_dir, "pdf"), file.path(output_dir, "png"), local_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (!exists("min_cell_count")) min_cell_count <- 5
if (!exists("sensitivity_prior_days")) sensitivity_prior_days <- 365

model_colors <- c(
  "Activa PC"  = "#2166AC",
  "Activa SC"  = "#F4A582",
  "Vercise PC" = "#4DAF4A",
  "Infinity"   = "#E41A1C",
  "Soletra"    = "#984EA3"
)

model_order <- c("Activa PC", "Activa SC", "Vercise PC", "Infinity", "Soletra")

# Episode rules (v1.2.0; see extras/legacy_reanalysis/REANALYSIS_SPEC_v2.md)
#   - Implants within MERGE_WINDOW_DAYS of the start of an implant event are one
#     event (staged bilateral implantation, or one procedure recorded twice).
#   - A re-implantation within MIN_INTERVAL_DAYS of the previous event is an early
#     revision, not battery depletion: the device is CENSORED there (not dropped),
#     and the new device starts its own episode.
#   - No upper bound by default. APPLY_UPPER_BOUND = TRUE restores the
#     2x-expected-longevity exclusion as a sensitivity analysis.
# Longevity values need checking against the IFU.
MERGE_WINDOW_DAYS <- 30
MIN_INTERVAL_DAYS <- 365
APPLY_UPPER_BOUND <- FALSE
DUAL_CHANNEL      <- c("Activa PC", "Vercise PC", "Infinity")

device_longevity <- tibble::tibble(
  model_name                = c("Activa PC", "Activa SC", "Vercise PC", "Infinity", "Soletra"),
  manufacturer              = c("Medtronic", "Medtronic", "Boston Scientific", "Abbott", "Medtronic"),
  channel                   = c("dual", "single", "dual", "dual", "single"),
  expected_longevity_months = c(48, 60, 60, 60, 48),          # VERIFY
  source_note               = c("Medtronic Activa PC 37601 IFU - VERIFY",
                                "Medtronic Activa SC 37602/37603 IFU - VERIFY",
                                "Boston Scientific Vercise PC IFU - VERIFY",
                                "Abbott Infinity (non-rechargeable) IFU - VERIFY",
                                "Medtronic Soletra 7426 IFU - VERIFY")
) %>%
  mutate(
    max_plausible_days = round(expected_longevity_months * 2 * 30.4375),
    min_plausible_days = MIN_INTERVAL_DAYS
  )

# returns ok / too_short / too_long / unknown_model
classify_interval <- function(interval_days, prev_model) {
  bounds <- device_longevity[match(as.character(prev_model), device_longevity$model_name), ]
  ifelse(is.na(bounds$max_plausible_days), "unknown_model",
         ifelse(is.na(interval_days), "unknown_model",
                ifelse(interval_days < bounds$min_plausible_days, "too_short",
                       ifelse(interval_days > bounds$max_plausible_days, "too_long", "ok"))))
}

DAYS_PER_YEAR <- 365.25
days_to_years <- function(d) d / DAYS_PER_YEAR

# shared 30-day grid so site survival tables can be summed in Aggregate.R
KM_GRID_DAYS <- seq(0, 16 * 365, by = 30)

theme_ipg <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title    = element_text(face = "bold", size = base_size + 2, hjust = 0),
      plot.subtitle = element_text(color = "grey40", size = base_size),
      axis.title    = element_text(face = "bold"),
      legend.position = "bottom",
      legend.title  = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      strip.text    = element_text(face = "bold")
    )
}

# counts in 1..(threshold-1) become NA; min_cell_count = 0 turns masking off
suppress_small_cells <- function(df, count_col = "n_persons", threshold = min_cell_count) {
  if (is.null(threshold) || threshold <= 0) return(df)
  for (cc in intersect(count_col, names(df))) {
    df[[cc]] <- ifelse(df[[cc]] > 0 & df[[cc]] < threshold, NA_real_, df[[cc]])
  }
  df
}

write_aggregate <- function(df, filename, count_cols = NULL) {
  if (!is.null(count_cols)) df <- suppress_small_cells(df, count_cols)
  write_csv(df, file.path(output_dir, filename))
  invisible(df)
}

truncate_name <- function(x, max_chars = 50) {
  ifelse(nchar(x) > max_chars, paste0(str_sub(x, 1, max_chars - 3), "..."), x)
}

# patient-level files are in local_only/; older result sets kept them in the root
read_result <- function(filename) {
  p_local <- file.path(local_dir, filename)
  p_root  <- file.path(result_dir, filename)
  path <- if (file.exists(p_local)) p_local else p_root
  if (!file.exists(path)) {
    stop("Required input not found: ", filename,
         " (looked in ", local_dir, " and ", result_dir, ")")
  }
  read_csv(path, show_col_types = FALSE)
}

# older exports have no person_key: rows are ordered by person, implant_seq restarts at 1
assign_person_id <- function(seq_df) {
  if ("person_key" %in% names(seq_df)) {
    seq_df$person_id <- seq_df$person_key
  } else {
    seq_df$person_id <- cumsum(seq_df$implant_seq == 1)
  }
  seq_df
}

# Merge implant rows into implant events. A new event starts when the gap from
# the START of the current event exceeds merge_days, so a chain of short gaps
# cannot grow one event indefinitely. The event takes the date and model of its
# first record; n_rows / mixed_models record what was merged.
merge_implant_events <- function(seq_df, merge_days = MERGE_WINDOW_DAYS) {
  seq_df %>%
    arrange(person_id, implant_date, implant_seq) %>%
    group_by(person_id) %>%
    mutate(event_id = {
      d <- as.numeric(implant_date); ev <- integer(length(d)); start <- d[1]; k <- 1L
      for (i in seq_along(d)) {
        if (d[i] - start > merge_days) { k <- k + 1L; start <- d[i] }
        ev[i] <- k
      }
      ev
    }) %>%
    group_by(person_id, event_id) %>%
    summarise(mixed_models   = n_distinct(model_name) > 1,
              cluster_models = paste(model_name, collapse = "+"),
              n_rows         = n(),
              implant_date   = min(implant_date),
              model_name     = first(model_name),
              .groups = "drop")
}

# One row per implant event (device episode).
#   status 1: replaced (time = next event date - this event date, >= MIN_INTERVAL_DAYS)
#   status 0: censored - in situ at end of observation, OR early revision
#             (re-implantation < MIN_INTERVAL_DAYS; kind = "early_revision")
#   status 2: died with the device in situ
# ipg_number is the event number after merging.
# plausibility is "too_long" only for replacements above 2x expected longevity,
# and only when upper_bound = TRUE; otherwise every episode is "ok".
build_device_episodes <- function(merge_days  = MERGE_WINDOW_DAYS,
                                  upper_bound = APPLY_UPPER_BOUND) {

  seq_df <- read_result("IPG_implant_seq.csv") %>% assign_person_id()
  qp     <- read_result("qualified_person.csv")

  if (!"person_key" %in% names(qp)) {
    warning("qualified_person.csv carries no person_key; falling back to a ",
            "date+model join. Re-run the SQL to obtain a reliable linkage.")
    # Several patients can share (first date, model); number both sides within
    # the key and join on that number too, so the match is one-to-one and the
    # cohort keeps the size the site reported.
    first_implant <- seq_df %>%
      filter(implant_seq == 1) %>%
      transmute(person_id, first_date = as.Date(implant_date), first_model = model_name) %>%
      group_by(first_date, first_model) %>% mutate(.slot = row_number()) %>% ungroup()
    qp <- qp %>%
      mutate(index_date = as.Date(index_date)) %>%
      group_by(index_date, model_name) %>% mutate(.slot = row_number()) %>% ungroup() %>%
      inner_join(first_implant,
                 by = c("index_date" = "first_date", "model_name" = "first_model",
                        ".slot" = ".slot")) %>%
      select(-.slot)
  } else {
    qp <- qp %>% mutate(person_id = person_key)
  }

  qp <- qp %>%
    mutate(
      obs_end    = as.Date(observation_period_end_date),
      death_date = if ("death_date" %in% names(.)) as.Date(death_date) else as.Date(NA),
      prior_obs_days = if ("prior_obs_days" %in% names(.)) prior_obs_days else NA_integer_
    ) %>%
    select(person_id, obs_end, death_date, prior_obs_days,
           first_model = model_name, index_date)

  ep <- seq_df %>%
    mutate(implant_date = as.Date(implant_date)) %>%
    semi_join(qp, by = "person_id") %>%
    merge_implant_events(merge_days) %>%
    arrange(person_id, event_id) %>%
    group_by(person_id) %>%
    mutate(
      n_devices  = n(),
      next_date  = lead(implant_date),
      next_model = lead(model_name),
      is_last    = event_id == max(event_id)
    ) %>%
    ungroup() %>%
    inner_join(qp, by = "person_id") %>%
    mutate(
      censor_date = pmin(obs_end,
                         dplyr::coalesce(death_date, as.Date("9999-12-31")),
                         na.rm = TRUE),
      gap_days  = as.numeric(next_date - implant_date),
      time_days = ifelse(!is_last, gap_days, as.numeric(censor_date - implant_date)),
      kind = dplyr::case_when(
        !is_last & gap_days < MIN_INTERVAL_DAYS ~ "early_revision",
        !is_last                                ~ "replaced",
        !is.na(death_date) & death_date <= obs_end ~ "died_in_situ",
        TRUE                                    ~ "censored_end"),
      status = dplyr::case_when(kind == "replaced"     ~ 1L,
                                kind == "died_in_situ" ~ 2L,
                                TRUE                   ~ 0L),
      device_model = factor(model_name, levels = model_order),
      channel      = ifelse(model_name %in% DUAL_CHANNEL, "dual", "single"),
      ipg_number   = event_id
    ) %>%
    filter(!is.na(time_days), time_days > 0)

  above <- ep$status == 1L &
    classify_interval(ep$time_days, ep$device_model) == "too_long"
  ep$above_upper_bound <- above
  ep$plausibility <- if (upper_bound) ifelse(above, "too_long", "ok") else "ok"

  ep
}

# Counts behind the episode rules, exported so the coordinating centre can report
# how many merges, early revisions and long intervals each site contributed.
episode_rule_summary <- function(ep) {
  ep %>%
    group_by(device_model) %>%
    summarise(n_episodes            = n(),
              n_first_devices       = sum(ipg_number == 1),
              n_merged_events       = sum(n_rows > 1),
              n_mixed_model_events  = sum(mixed_models),
              n_early_revision      = sum(kind == "early_revision"),
              n_replaced            = sum(status == 1L),
              n_above_upper_bound   = sum(above_upper_bound),
              n_died_in_situ        = sum(status == 2L),
              .groups = "drop")
}

apply_prior_obs_restriction <- function(ep, days = sensitivity_prior_days) {
  if (!"prior_obs_days" %in% names(ep) || all(is.na(ep$prior_obs_days))) {
    warning("prior_obs_days not available; sensitivity restriction skipped.")
    return(ep[0, ])
  }
  dplyr::filter(ep, !is.na(prior_obs_days), prior_obs_days >= days)
}

# single_stratum: label used when the fit has one group (e.g. one model at a site)
km_table_on_grid <- function(fit, grid = KM_GRID_DAYS, single_stratum = "All") {
  s <- summary(fit, times = grid, extend = TRUE)
  strata <- if (is.null(s$strata)) rep(single_stratum, length(s$time)) else
    sub("^[^=]*=", "", as.character(s$strata))
  tibble::tibble(
    strata    = strata,
    time_days = s$time,
    n_risk    = s$n.risk,
    n_event   = s$n.event,
    n_censor  = s$n.censor,
    estimate  = s$surv,
    std_err   = s$std.err,
    conf_low  = s$lower,
    conf_high = s$upper
  )
}
