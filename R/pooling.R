# Pooling of site survival tables exported on the shared 30-day grid
# (km_table_on_grid() in common.R). Used by Aggregate.R and PooledAnalysis.R.
# Only aggregate counts are needed: n_risk, n_event and n_censor per grid point.

library(dplyr)

# Counts are summed across sites at each grid point and the curve is recomputed
# as a life table: events in (t[k-1], t[k]] over the number at risk at t[k-1],
# with censorings in the interval counted as half. Greenwood variance,
# log-log confidence limits.
pool_on_grid <- function(df, group_cols, z = qnorm(0.975)) {
  df %>%
    group_by(across(all_of(c(group_cols, "time_days")))) %>%
    summarise(
      n_sites  = n_distinct(database_id),
      n_risk   = sum(n_risk,   na.rm = TRUE),
      n_event  = sum(n_event,  na.rm = TRUE),
      n_censor = sum(n_censor, na.rm = TRUE),
      .groups  = "drop"
    ) %>%
    arrange(across(all_of(c(group_cols, "time_days")))) %>%
    group_by(across(all_of(group_cols))) %>%
    mutate(
      n_start  = dplyr::lag(n_risk, default = dplyr::first(n_risk)),
      n_eff    = pmax(n_start - n_censor / 2, 0),
      hazard   = pmin(ifelse(n_eff > 0, n_event / n_eff, 0), 1),
      estimate = cumprod(1 - hazard),
      cum_var  = cumsum(ifelse(n_eff > 0 & hazard < 1, hazard / (n_eff * (1 - hazard)), 0)),
      std_err  = estimate * sqrt(cum_var),
      ll_se    = ifelse(estimate > 0 & estimate < 1, sqrt(cum_var) / abs(log(estimate)), NA_real_),
      conf_low  = ifelse(is.na(ll_se), estimate, estimate^exp(z * ll_se)),
      conf_high = ifelse(is.na(ll_se), estimate, estimate^exp(-z * ll_se))
    ) %>%
    ungroup() %>%
    select(all_of(group_cols), time_days, n_sites, n_start, n_risk, n_event, n_censor,
           n_eff, estimate, std_err, conf_low, conf_high)
}

# Median and its CI read off a pooled curve: the time it reaches 0.5,
# interpolated linearly within the grid interval (life-table convention)
median_on_grid <- function(pooled, group_cols) {
  first_below <- function(t, s) {
    k <- which(s <= 0.5)[1]
    if (is.na(k)) return(NA_real_)
    if (k == 1 || s[k - 1] == s[k]) return(t[k])
    t[k - 1] + (s[k - 1] - 0.5) / (s[k - 1] - s[k]) * (t[k] - t[k - 1])
  }
  pooled %>%
    group_by(across(all_of(group_cols))) %>%
    summarise(
      n_sites         = max(n_sites),
      n_devices       = first(n_risk[time_days == min(time_days)]),
      n_events        = sum(n_event),
      median_days     = first_below(time_days, estimate),
      median_lcl_days = first_below(time_days, conf_low),
      median_ucl_days = first_below(time_days, conf_high),
      .groups = "drop"
    )
}
