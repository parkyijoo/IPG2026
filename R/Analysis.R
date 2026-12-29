suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(survival)
})

resultRoot <- "legacy_results"   # one folder per site: legacy_results/IPG_<site>/
outDir     <- file.path(resultRoot, "_reanalysis_v2")
dir.create(outDir, recursive = TRUE, showWarnings = FALSE)

DAYS_PER_YEAR <- 365.25
STUDY_START   <- as.Date("2005-01-01")
STUDY_END     <- as.Date("2025-12-31")
model_order   <- c("Activa PC", "Activa SC", "Vercise PC", "Infinity", "Soletra")
dual_channel  <- c("Activa PC", "Infinity", "Vercise PC")
expected_longevity_months <- c("Activa PC" = 48, "Activa SC" = 60, "Vercise PC" = 60,
                               "Infinity" = 60, "Soletra" = 48)   # VERIFY against IFU
upper_bound_days <- round(expected_longevity_months * 2 * 30.4375)

wr <- function(df, f) { write_csv(df, file.path(outDir, f)); message("  saved ", f); invisible(df) }

read_site <- function(site_dir, filename) {
  p <- c(file.path(site_dir, "local_only", filename), file.path(site_dir, filename))
  p <- p[file.exists(p)]
  if (!length(p)) return(NULL)
  suppressWarnings(read_csv(p[1], show_col_types = FALSE, progress = FALSE))
}

# ------------------------------------------------------------------------------
# 1. Link implant sequences to the qualified cohort (unchanged from v1)
# ------------------------------------------------------------------------------
load_site <- function(site_dir, site_id) {
  seq_df <- read_site(site_dir, "IPG_implant_seq.csv")
  qp     <- read_site(site_dir, "qualified_person.csv")
  if (is.null(seq_df) || is.null(qp) || !nrow(seq_df) || !nrow(qp)) return(NULL)

  seq_df <- seq_df %>%
    mutate(person_id = cumsum(implant_seq == 1), implant_date = as.Date(implant_date))

  first_implant <- seq_df %>%
    filter(implant_seq == 1) %>%
    transmute(person_id, first_date = implant_date, first_model = model_name) %>%
    group_by(first_date, first_model) %>% mutate(.slot = row_number()) %>% ungroup()

  qp <- qp %>%
    mutate(index_date = as.Date(index_date)) %>%
    group_by(index_date, model_name) %>% mutate(.slot = row_number()) %>% ungroup() %>%
    inner_join(first_implant, by = c("index_date" = "first_date",
                                     "model_name" = "first_model", ".slot" = ".slot")) %>%
    transmute(person_id,
              obs_start = as.Date(observation_period_start_date),
              obs_end   = as.Date(observation_period_end_date),
              index_date)

  list(
    seq   = seq_df %>% mutate(database_id = site_id),
    qp    = qp %>% mutate(database_id = site_id),
    first = first_implant %>% mutate(database_id = site_id)
  )
}

site_dirs <- list.dirs(resultRoot, recursive = FALSE, full.names = TRUE)
site_dirs <- site_dirs[!startsWith(basename(site_dirs), "_") & basename(site_dirs) != "pooled"]

sites <- list()
for (sd in site_dirs) {
  id <- sub("^IPG_", "", basename(sd))
  s  <- load_site(sd, id)
  if (!is.null(s)) sites[[id]] <- s
}
message("Device-level databases: ", paste(names(sites), collapse = ", "))

# ------------------------------------------------------------------------------
# 2. Build episodes under a rule set
# ------------------------------------------------------------------------------
#' @param merge_days implants within this many days of the previous implant
#'        event are merged into it (0 = no merging, v1 behaviour)
#' @param short_rule "censor" (v2: early re-implant censors the device) or
#'        "exclude" (v1: the episode is dropped)
#' @param min_days intervals shorter than this (after merging) are early revisions
#' @param upper_bound TRUE drops replacement intervals above 2 x expected longevity
build_episodes <- function(merge_days = 30, short_rule = "censor", min_days = 365,
                           upper_bound = FALSE, site_ids = names(sites),
                           cluster_model = "first", drop_mixed = FALSE) {
  bind_rows(lapply(site_ids, function(id) {
    s <- sites[[id]]
    d <- s$seq %>%
      inner_join(s$qp %>% select(person_id, obs_end), by = "person_id") %>%
      arrange(person_id, implant_date, implant_seq)

    # --- merge implant clusters -------------------------------------------------
    # A new event starts when the gap from the start of the current event exceeds
    # merge_days. Anchoring on the event start (not on the previous row) keeps a
    # chain of short gaps from growing one event indefinitely.
    d <- d %>%
      group_by(person_id) %>%
      group_modify(~ {
        x <- .x; ev <- integer(nrow(x)); start <- x$implant_date[1]; k <- 1L
        for (i in seq_len(nrow(x))) {
          if (as.numeric(x$implant_date[i] - start) > merge_days) {
            k <- k + 1L; start <- x$implant_date[i]
          }
          ev[i] <- k
        }
        x$event_id <- ev; x
      }) %>% ungroup()

    ev <- d %>%
      group_by(person_id, event_id) %>%
      summarise(mixed_models = n_distinct(model_name) > 1,
                cluster_models = paste(model_name, collapse = "+"),
                n_rows       = n(),
                implant_date = min(implant_date),
                model_name   = if (cluster_model == "first") first(model_name) else last(model_name),
                obs_end      = first(obs_end), .groups = "drop") %>%
      group_by(person_id) %>%
      filter(!(drop_mixed & any(mixed_models))) %>%
      ungroup() %>%
      arrange(person_id, event_id) %>%
      group_by(person_id) %>%
      mutate(next_date = lead(implant_date), is_last = row_number() == n()) %>%
      ungroup() %>%
      mutate(gap = as.numeric(next_date - implant_date),
             time_days = ifelse(is_last, as.numeric(obs_end - implant_date), gap),
             kind = case_when(is_last ~ "censored_end",
                              gap < min_days ~ "early_revision",
                              TRUE ~ "replaced"))

    if (short_rule == "exclude") ev <- ev %>% filter(kind != "early_revision")

    ev <- ev %>%
      mutate(status = as.integer(kind == "replaced"),
             over_bound = kind == "replaced" &
               time_days > upper_bound_days[as.character(model_name)])
    if (upper_bound) ev <- ev %>% filter(!over_bound)

    ev %>%
      group_by(person_id) %>%
      # v1 kept the raw sequence number even after dropping episodes; v2 renumbers
      mutate(implant_number = if (short_rule == "exclude") event_id else row_number()) %>%
      ungroup() %>%
      filter(!is.na(time_days), time_days > 0) %>%
      transmute(database_id = id, person_uid = paste0(id, ":", person_id),
                implant_number, device_model = model_name, time_days, status, kind,
                n_rows, mixed_models, cluster_models, over_bound)
  }))
}

# ------------------------------------------------------------------------------
# 3. Analysis helpers
# ------------------------------------------------------------------------------
km_by_model <- function(ep, label) {
  f <- ep %>% filter(implant_number == 1)
  bind_rows(lapply(intersect(model_order, unique(f$device_model)), function(m) {
    x <- f %>% filter(device_model == m)
    fit <- survfit(Surv(time_days, status) ~ 1, data = x)
    q <- quantile(fit, probs = 0.5, conf.int = TRUE)
    tibble(analysis = label, device_model = m,
           n_devices = nrow(x), n_replaced = sum(x$status),
           n_early_revision_censored = sum(x$kind == "early_revision"),
           median_years = unname(q$quantile) / DAYS_PER_YEAR,
           lcl_years = unname(q$lower) / DAYS_PER_YEAR,
           ucl_years = unname(q$upper) / DAYS_PER_YEAR,
           n_databases = n_distinct(x$database_id))
  }))
}

cox_seq <- function(ep, label, models = NULL) {
  x <- ep
  if (!is.null(models)) x <- x %>% filter(device_model %in% models)
  out <- tryCatch({
    fit <- coxph(Surv(time_days, status) ~ implant_number + strata(database_id) +
                   strata(device_model), data = x, cluster = person_uid)
    s <- summary(fit)
    tibble(hr = s$conf.int[1, 1], lcl = s$conf.int[1, 3], ucl = s$conf.int[1, 4],
           p = s$coefficients[1, ncol(s$coefficients)], status = "ok")
  }, error = function(e) tibble(hr = NA, lcl = NA, ucl = NA, p = NA,
                                status = conditionMessage(e)))
  bind_cols(tibble(analysis = label, n_devices = nrow(x), n_events = sum(x$status),
                   n_patients = n_distinct(x$person_uid),
                   n_databases = n_distinct(x$database_id)), out)
}

within_person <- function(ep, label) {
  ep %>% filter(status == 1) %>%
    arrange(person_uid, implant_number) %>%
    group_by(person_uid) %>%
    mutate(next_time = lead(time_days), next_number = lead(implant_number)) %>%
    ungroup() %>%
    filter(!is.na(next_time), next_number == implant_number + 1) %>%
    mutate(delta = next_time - time_days) %>%
    summarise(analysis = label, n_pairs = n(), n_databases = n_distinct(database_id),
              median_delta_days = median(delta), q1 = quantile(delta, .25),
              q3 = quantile(delta, .75), n_shorter = sum(delta < 0),
              wilcoxon_p = tryCatch(wilcox.test(delta)$p.value, error = function(e) NA))
}

# AUMC: reconstructed first devices exported by the v1 pooling (rules cannot be re-applied)
aumc_recon <- {
  p <- file.path(resultRoot, "pooled", "local_only", "pooled_device_episodes.csv")
  if (file.exists(p)) read_csv(p, show_col_types = FALSE) %>%
    filter(source == "reconstructed") %>%
    transmute(database_id, person_uid, implant_number = ipg_number, device_model,
              time_days, status, kind = ifelse(status == 1, "replaced", "censored_end"),
              n_rows = 1L, mixed_models = FALSE, cluster_models = device_model,
              over_bound = FALSE) else NULL
}

# ------------------------------------------------------------------------------
# 4. Run
# ------------------------------------------------------------------------------

km_all <- bind_rows(lapply(names(sets), function(n) km_by_model(sets[[n]], n)))
wr(km_all, "km_first_replacement_by_model.csv")

cox_all <- bind_rows(lapply(names(sets), function(n) bind_rows(
  cox_seq(sets[[n]], paste0(n, " | dual-channel"), dual_channel),
  cox_seq(sets[[n]], paste0(n, " | all devices")),
  cox_seq(sets[[n]], paste0(n, " | single-channel"), c("Activa SC", "Soletra")))))
wr(cox_all, "cox_implant_number.csv")

wp_all <- bind_rows(
  within_person(primary, "Primary | all devices"),
  within_person(primary %>% filter(device_model %in% dual_channel), "Primary | dual-channel"),
  within_person(sets[["(365d exclusion + upper bound, no merging)"]], "all devices"))
wr(wp_all, "within_person.csv")

seq_counts <- primary %>% count(device_model, implant_number, name = "n_devices") %>%
  pivot_wider(names_from = implant_number, values_from = n_devices, names_prefix = "n")
seq_counts_v1 <- sets[[4]] %>% count(device_model, implant_number, name = "n_devices") %>%
  pivot_wider(names_from = implant_number, values_from = n_devices, names_prefix = "n")
wr(bind_rows(mutate(seq_counts, rules = "primary"), mutate(seq_counts_v1, rules = "sensitivity")),
   "devices_by_implant_number.csv")

# ------------------------------------------------------------------------------
# 5. Patient flow
# ------------------------------------------------------------------------------
flow <- bind_rows(lapply(names(sites), function(id) {
  s <- sites[[id]]
  a <- read_site(file.path(resultRoot, paste0("IPG_", id)), "attrition.csv")
  fi <- s$first
  qp <- s$qp
  ep <- primary %>% filter(database_id == id)
  tibble(
    database_id = id,
    n_identified_attrition = a$person_cnt[a$step_id == min(a$step_id)],
    n_persons_in_seq = nrow(fi),
    n_first_before_2005 = sum(fi$first_date < STUDY_START),
    n_first_after_2025  = sum(fi$first_date > STUDY_END),
    n_in_study_period   = sum(fi$first_date >= STUDY_START & fi$first_date <= STUDY_END),
    n_qualified_attrition = a$person_cnt[a$step_id == max(a$step_id)],
    n_linked = nrow(qp),
    n_prior_obs_lt365_among_qualified = sum(as.numeric(qp$index_date - qp$obs_start) < 365, na.rm = TRUE),
    n_first_devices_analysed = sum(ep$implant_number == 1),
    n_merged_clusters_first = sum(ep$implant_number == 1 & ep$n_rows > 1),
    n_first_early_revision_censored = sum(ep$implant_number == 1 & ep$kind == "early_revision"),
    n_first_replaced = sum(ep$implant_number == 1 & ep$status == 1),
    n_devices_total = nrow(ep),
    n_mixed_model_clusters = sum(ep$mixed_models)
  )
}))
wr(flow, "patient_flow.csv")

over <- primary %>% filter(over_bound) %>% count(database_id, device_model, name = "n_above_2x_longevity")
wr(over, "intervals_above_upper_bound_kept.csv")

clusters <- primary %>% filter(n_rows > 1) %>%
  count(database_id, cluster_models, implant_number = pmin(implant_number, 3), name = "n_clusters")
wr(clusters, "merged_clusters.csv")

message("\nDone. Results in ", normalizePath(outDir))
