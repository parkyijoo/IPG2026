if (nzchar(Sys.getenv("IPG_R_LIBS"))) .libPaths(Sys.getenv("IPG_R_LIBS"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(patchwork)
})

resultRoot   <- "collected"
outputFolder <- file.path(resultRoot, "pooled")
excludeSites <- character(0)
SMALL_CELL   <- 5      # min devices per database x model; counts 1-4 shown as "<5"

result_dir <- output_dir <- outputFolder
local_dir  <- character(0)
source("R/common.R")    # model_order, model_colors, days_to_years(), KM_GRID_DAYS
source("R/pooling.R")   # pool_on_grid(), median_on_grid()

db_colors <- c("YUHS" = "#4E79A7", "AUMC" = "#F28E2B", "GUGMC" = "#59A14F",
               "HYUMC" = "#E15759", "KUAH" = "#B07AA1", "SNUH" = "#76B7B2")

PATIENT_LEVEL_FILES <- c("IPG_implant_seq.csv", "qualified_person.csv", "cond_post.csv",
                         "device_episodes.csv")

write_pooled <- function(df, filename) {
  write_csv(df, file.path(outputFolder, filename))
  message("  Saved: ", filename)
  invisible(df)
}

read_site <- function(site_dir, filename) {
  p <- file.path(site_dir, filename)
  if (!file.exists(p)) return(NULL)
  suppressWarnings(read_csv(p, show_col_types = FALSE, progress = FALSE))
}


# --- 1. Site tables -------------------------------------------------------------

site_dirs <- list.dirs(resultRoot, recursive = FALSE, full.names = TRUE)
site_dirs <- site_dirs[!basename(site_dirs) %in% c(basename(outputFolder), "merged", excludeSites)]
if (!length(site_dirs)) stop("No site folders under ", resultRoot)

# The returned folders must hold aggregates only
found <- unlist(lapply(site_dirs, function(sd) {
  f <- c(file.path(sd, PATIENT_LEVEL_FILES), file.path(sd, "local_only"))
  f[file.exists(f)]
}))
if (length(found)) {
  stop("Record-level files in the collected results; remove them before pooling:\n  ",
       paste(found, collapse = "\n  "))
}

site_id <- function(sd) sub("^IPG_", "", basename(sd))

km_list <- list(); contrib <- list()
for (sd in site_dirs) {
  site <- site_id(sd)
  km   <- read_site(sd, "km_survival_table.csv")
  meta <- read_site(sd, "metadata.csv")
  version <- if (!is.null(meta) && "package_version" %in% names(meta)) meta$package_version[1] else NA

  status <- if (is.null(km)) "no km_survival_table.csv"
            else if (!"time_days" %in% names(km)) "pre-1.1.0 table (not on the shared grid); re-run needed"
            else "included"
  if (status == "included") {
    if ("estimator" %in% names(km)) km <- filter(km, estimator == "kaplan_meier")
    km_list[[site]] <- km %>%
      transmute(database_id = site, device_model = sub("^[^=]*=", "", as.character(strata)),
                time_days = as.numeric(time_days), n_risk = as.numeric(n_risk),
                n_event = as.numeric(n_event), n_censor = as.numeric(n_censor),
                estimate = as.numeric(estimate))
  }
  contrib[[site]] <- tibble::tibble(database_id = site, package_version = version, status = status)
  message(sprintf("  %-12s %s", site, status))
}
contributions <- bind_rows(contrib)
if (!length(km_list)) stop("No database returned a km_survival_table.csv on the shared grid")

dir.create(outputFolder, recursive = TRUE, showWarnings = FALSE)
write_pooled(contributions, "pooled_site_contributions.csv")

db_levels <- function(d) { d <- unique(as.character(d)); d[order(d != "YUHS", d)] }

km_all <- bind_rows(km_list) %>%
  mutate(device_model = factor(device_model,
                               levels = union(model_order, sort(unique(device_model)))),
         database_id = factor(database_id, levels = db_levels(database_id)))

# A database x model cell enters the analysis only with >= SMALL_CELL first devices
cells <- km_all %>%
  group_by(database_id, device_model) %>%
  summarise(n_devices = n_risk[which.min(time_days)], n_events = sum(n_event),
            .groups = "drop") %>%
  filter(n_devices > 0) %>%
  mutate(in_cohort = n_devices >= SMALL_CELL,
         drawn     = in_cohort & n_events >= SMALL_CELL)

km_cohort <- km_all %>% semi_join(filter(cells, in_cohort), by = c("database_id", "device_model"))

excluded <- bind_rows(lapply(site_dirs, function(sd) {
  x <- read_site(sd, "implausible_intervals_fig06.csv")
  if (is.null(x) || !nrow(x)) return(NULL)
  x %>% transmute(database_id = site_id(sd), device_model, plausibility,
                  n_episodes = as.integer(n_episodes))
}))
if (nrow(excluded)) excluded <- filter(excluded, database_id %in% names(km_list))
write_pooled(excluded, "pooled_implausible_intervals.csv")


# --- 2. Time to first replacement -----------------------------------------------

pooled <- pool_on_grid(km_cohort, "device_model")
write_pooled(pooled, "pooled_km_first_replacement.csv")

first_summary <- median_on_grid(pooled, "device_model") %>%
  mutate(across(c(median_days, median_lcl_days, median_ucl_days), days_to_years,
                .names = "{sub('_days', '_years', .col)}"))
write_pooled(first_summary, "pooled_km_summary_first_replacement.csv")

# Per database: the site's own survfit() median from km_summary.csv
by_db <- bind_rows(lapply(site_dirs, function(sd) {
  x <- read_site(sd, "km_summary.csv")
  if (is.null(x) || !nrow(x) || !site_id(sd) %in% names(km_list)) return(NULL)
  x %>% transmute(database_id = site_id(sd), device_model = as.character(strata),
                  n_devices = n, n_events, median_days, median_lcl_days, median_ucl_days)
})) %>%
  mutate(median_years = days_to_years(median_days), in_figure = n_devices >= SMALL_CELL)
write_pooled(by_db, "figure4_km_summary_by_database_model.csv")

# Flow per database: identified -> qualified -> first devices -> plausible -> analysed -> replaced
flow <- bind_rows(lapply(site_dirs, function(sd) {
  a <- read_site(sd, "attrition.csv")
  x <- read_site(sd, "implausible_intervals_fig06.csv")
  r <- read_site(sd, "episode_rule_summary.csv")   # v1.2.0 and later
  rs <- function(col) if (is.null(r) || !col %in% names(r)) NA_integer_ else
    as.integer(sum(r[[col]], na.rm = TRUE))
  tibble::tibble(
    database_id  = site_id(sd),
    n_identified = if (is.null(a)) NA_integer_ else as.integer(a$person_cnt[a$step_id == min(a$step_id)]),
    n_qualified  = if (is.null(a)) NA_integer_ else as.integer(a$person_cnt[a$step_id == max(a$step_id)]),
    n_implausible = if (is.null(x) || !nrow(x)) 0L else sum(as.integer(x$n_episodes)),
    n_merged_events      = rs("n_merged_events"),
    n_mixed_model_events = rs("n_mixed_model_events"),
    n_early_revision     = rs("n_early_revision"),
    n_above_upper_bound_kept = rs("n_above_upper_bound"))
})) %>%
  left_join(contributions %>% select(database_id, status), by = "database_id") %>%
  left_join(cells %>% group_by(database_id = as.character(database_id)) %>%
              summarise(n_first_devices = sum(n_devices),
                        n_analysed = sum(n_devices[in_cohort]),
                        n_replaced = sum(n_events[in_cohort]), .groups = "drop"),
            by = "database_id") %>%
  mutate(across(c(n_first_devices, n_analysed, n_replaced), ~ ifelse(is.na(.), 0L, as.integer(.)))) %>%
  arrange(database_id != "YUHS", database_id)
write_pooled(flow, "figure4_database_flow.csv")


# --- 3. Figure 4 ----------------------------------------------------------------
# A: distribution of time to replacement among replaced first devices, from the
#    pooled event counts per 30-day interval (linear within an interval)
# B: each database's own KM; drawn only for cells with >= 5 devices and
#    >= 5 replacements, and only while >= 5 devices are at risk

mask <- function(x) ifelse(x > 0 & x < SMALL_CELL, paste0("<", SMALL_CELL), as.character(x))

grid_quantile <- function(t, d, p) {
  cum <- cumsum(d); N <- sum(d)
  sapply(p, function(q) {
    k <- which(cum >= q * N)[1]
    t0 <- if (k == 1) 0 else t[k - 1]
    prev <- if (k == 1) 0 else cum[k - 1]
    t0 + (q * N - prev) / d[k] * (t[k] - t0)
  })
}

box_stats <- pooled %>%
  group_by(device_model) %>%
  filter(sum(n_event) > 0) %>%
  summarise(q = list(days_to_years(grid_quantile(time_days, n_event, c(.10, .25, .50, .75, .90)))),
            .groups = "drop") %>%
  mutate(p10 = sapply(q, `[`, 1), p25 = sapply(q, `[`, 2), p50 = sapply(q, `[`, 3),
         p75 = sapply(q, `[`, 4), p90 = sapply(q, `[`, 5)) %>%
  select(-q) %>%
  left_join(first_summary %>% select(device_model, n_devices, n_events), by = "device_model")

pA <- ggplot(box_stats, aes(x = device_model)) +
  geom_boxplot(aes(ymin = p10, lower = p25, middle = p50, upper = p75, ymax = p90,
                   fill = device_model), stat = "identity", width = 0.5, alpha = 0.7) +
  geom_text(aes(y = 8.3, label = sprintf("n = %d", n_devices)), size = 3.2, vjust = 0) +
  scale_fill_manual(values = model_colors, guide = "none") +
  scale_y_continuous(limits = c(0, 9), breaks = seq(0, 8, 2)) +
  labs(title = "Time from first implantation to first replacement, among replaced devices",
       x = NULL, y = "Time to replacement (years)") +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 12))

curves <- km_cohort %>%
  semi_join(filter(cells, drawn), by = c("database_id", "device_model")) %>%
  group_by(database_id, device_model) %>%
  filter(time_days <= max(time_days[n_event > 0]), n_risk >= SMALL_CELL) %>%
  ungroup() %>%
  mutate(time_years = days_to_years(time_days))

drawn_dbs <- levels(km_all$database_id)
drawn_dbs <- drawn_dbs[drawn_dbs %in% as.character(curves$database_id)]

lab_gap <- min(0.075, (0.36 - 0.03) / max(max(table(cells$device_model)) - 1, 1))
labels <- cells %>%
  arrange(device_model, database_id) %>%
  group_by(device_model) %>%
  mutate(y = 0.36 - (row_number() - 1) * lab_gap) %>%
  ungroup() %>%
  mutate(label = ifelse(n_devices < SMALL_CELL,
                        sprintf("%s  n <%d", database_id, SMALL_CELL),
                        sprintf("%s  n = %d, %s replaced", database_id, n_devices,
                                mask(n_events))))

x_max <- ceiling(max(curves$time_years) / 2) * 2

pB <- ggplot(curves, aes(time_years, estimate, colour = database_id)) +
  geom_step(linewidth = 0.75) +
  geom_text(data = filter(labels, drawn),
            aes(x = 0.2, y = y, label = label, colour = database_id),
            inherit.aes = FALSE, hjust = 0, size = 2.6, show.legend = FALSE) +
  geom_text(data = filter(labels, !drawn), aes(x = 0.2, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, size = 2.6, colour = "grey55") +
  facet_wrap(~ device_model, nrow = 2, drop = FALSE) +
  scale_colour_manual(values = db_colors, limits = drawn_dbs, name = "Database") +
  scale_x_continuous(breaks = seq(0, x_max, 2)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  coord_cartesian(xlim = c(0, x_max)) +
  labs(title = "Time to first replacement, estimated separately in each database",
       x = "Time since first implantation (years)", y = "Probability of no replacement") +
  theme_bw() +
  theme(legend.position = "right", panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"), plot.title = element_text(size = 12))

fig4 <- pA / pB + plot_layout(heights = c(1, 1.5)) + plot_annotation(tag_levels = "A")
for (fmt in c("pdf", "png")) {
  ggsave(file.path(outputFolder, fmt, paste0("figure04_time_to_first_replacement.", fmt)),
         fig4, width = 10, height = 11, dpi = 300, device = fmt)
}

write_pooled(cells %>% transmute(database_id, device_model,
                                 n_devices = mask(n_devices), n_replaced = mask(n_events),
                                 in_cohort, curve_drawn = drawn),
             "figure4_cell_counts_masked.csv")
write_pooled(box_stats %>% select(device_model, n_devices, p10, p25, p50, p75, p90),
             "figure4_panelA_quantiles_years.csv")

message("\nDone: ", normalizePath(outputFolder, mustWork = FALSE))
