# Optional: point R at a project library, e.g. Sys.setenv(IPG_R_LIBS = "C:/Renv/library/R-4.1.3")
if (nzchar(Sys.getenv("IPG_R_LIBS"))) .libPaths(Sys.getenv("IPG_R_LIBS"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(survival)
  library(patchwork)
})


SMALL_CELL    <- 5    
GRID_DAYS     <- 30   
DAYS_PER_YEAR <- 365.25

model_order  <- c("Activa PC", "Activa SC", "Vercise PC", "Infinity", "Soletra")
model_colors <- c("Activa PC" = "#2166AC", "Activa SC" = "#F4A582",
                  "Vercise PC" = "#4DAF4A", "Infinity" = "#E41A1C",
                  "Soletra" = "#984EA3")


db_order  <- c("YUHS", "AUMC", "GUGMC", "HYUMC", "KUAH", "SNUH")
db_colors <- c("YUHS" = "#4E79A7", "AUMC" = "#F28E2B", "GUGMC" = "#59A14F",
               "HYUMC" = "#E15759", "KUAH" = "#B07AA1", "SNUH" = "#76B7B2")

mask <- function(x) ifelse(x > 0 & x < SMALL_CELL, sprintf("<%d", SMALL_CELL),
                           as.character(x))


# ------------------------------------------------------------------------------
# 1. Cohort: first devices, same inclusion as v1
# ------------------------------------------------------------------------------
episodes <- read_csv(episodes_file, show_col_types = FALSE) %>%
  mutate(event_repl = as.integer(status == 1L))

first_all <- episodes %>%
  filter(implant_number == 1) %>%
  mutate(device_model = factor(device_model,
                               levels = intersect(model_order, unique(device_model))),
         database_id  = factor(database_id,
                               levels = intersect(db_order, unique(database_id))))

cells <- first_all %>%
  group_by(database_id, device_model) %>%
  summarise(n_devices = n(), n_events = sum(event_repl), .groups = "drop") %>%
  mutate(in_cohort = n_devices >= SMALL_CELL,                          # as v1
         drawn     = n_devices >= SMALL_CELL & n_events >= SMALL_CELL) # new in v2

first_dev <- first_all %>%
  semi_join(filter(cells, in_cohort), by = c("database_id", "device_model"))


# ------------------------------------------------------------------------------
# 2. Panel A - distribution of time to replacement among replaced devices
# ------------------------------------------------------------------------------
box_stats <- first_dev %>%
  filter(event_repl == 1L) %>%
  mutate(y = time_days / DAYS_PER_YEAR) %>%
  group_by(device_model) %>%
  summarise(p10 = quantile(y, .10), p25 = quantile(y, .25),
            p50 = median(y),        p75 = quantile(y, .75),
            p90 = quantile(y, .90), n_events = n(), .groups = "drop") %>%
  left_join(first_dev %>% count(device_model, name = "n_devices"),
            by = "device_model")

stopifnot(all(box_stats$n_events >= SMALL_CELL))
y_top <- ceiling(max(box_stats$p90) / 2) * 2

pA <- ggplot(box_stats, aes(x = device_model)) +
  geom_boxplot(aes(ymin = p10, lower = p25, middle = p50, upper = p75,
                   ymax = p90, fill = device_model),
               stat = "identity", width = 0.5, alpha = 0.7) +
  geom_text(aes(y = y_top + 0.3, label = sprintf("n = %d", n_devices)),
            size = 3.2, vjust = 0) +
  scale_fill_manual(values = model_colors, guide = "none") +
  scale_y_continuous(limits = c(0, y_top + 1), breaks = seq(0, y_top, 2)) +
  labs(title = "Time from first implantation to first replacement, among replaced devices",
       x = NULL, y = "Time to replacement (years)") +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(size = 12))


# ------------------------------------------------------------------------------
# 3. Panel B - Kaplan-Meier per database on the 30-day export grid
# ------------------------------------------------------------------------------
km_grid <- function(d) {
  fit  <- survfit(Surv(time_days, event_repl) ~ 1, data = d)
  # Stop at the grid point that holds the last replacement: past it the curve is
  # flat and carried by a shrinking handful of long-followed devices (as in v1).
  last <- ceiling(max(d$time_days[d$event_repl == 1L]) / GRID_DAYS) * GRID_DAYS
  grid <- seq(0, last, by = GRID_DAYS)
  s    <- summary(fit, times = grid, extend = TRUE)
  tibble::tibble(time_days = s$time, n_risk = s$n.risk, estimate = s$surv)
}

curves <- first_dev %>%
  semi_join(filter(cells, drawn), by = c("database_id", "device_model")) %>%
  group_by(database_id, device_model) %>%
  group_modify(~ km_grid(.x)) %>%
  ungroup() %>%
  filter(n_risk >= SMALL_CELL) %>%          # stop before the tail gets thin
  mutate(time_years = time_days / DAYS_PER_YEAR)

drawn_dbs <- levels(first_all$database_id)
drawn_dbs <- drawn_dbs[drawn_dbs %in% as.character(curves$database_id)]

# In-panel counts: every database that identified the model is listed, drawn or
# not, and every count obeys the same rule.
LAB_TOP <- 0.36
lab_rows <- max(table(cells$device_model))
LAB_GAP  <- min(0.075, (LAB_TOP - 0.03) / max(lab_rows - 1, 1))

labels <- cells %>%
  arrange(device_model, database_id) %>%
  group_by(device_model) %>%
  mutate(y = LAB_TOP - (row_number() - 1) * LAB_GAP) %>%
  ungroup() %>%
  mutate(label = ifelse(n_devices < SMALL_CELL,
                        sprintf("%s  n <%d", database_id, SMALL_CELL),
                        sprintf("%s  n = %d, %s replaced", database_id,
                                n_devices, mask(n_events))))

x_max <- ceiling(max(curves$time_years) / 2) * 2

pB <- ggplot(curves, aes(time_years, estimate, colour = database_id)) +
  geom_step(linewidth = 0.75) +
  geom_text(data = filter(labels, drawn),
            aes(x = 0.2, y = y, label = label, colour = database_id),
            inherit.aes = FALSE, hjust = 0, size = 2.6, show.legend = FALSE) +
  geom_text(data = filter(labels, !drawn),
            aes(x = 0.2, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, size = 2.6, colour = "grey55") +
  facet_wrap(~ device_model, nrow = 2, drop = FALSE) +
  scale_colour_manual(values = db_colors, limits = drawn_dbs, name = "Database") +
  scale_x_continuous(breaks = seq(0, x_max, 2)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  coord_cartesian(xlim = c(0, x_max)) +
  labs(title = "Time to first replacement, estimated separately in each database",
       x = "Time since first implantation (years)",
       y = "Probability of no replacement") +
  theme_bw() +
  theme(legend.position = "right", panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(size = 12))

fig <- pA / pB + plot_layout(heights = c(1, 1.5)) +
  plot_annotation(tag_levels = "A")

for (fmt in c("pdf", "png")) {
  dir.create(file.path(outputFolder, fmt), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(outputFolder, fmt, paste0("figure04_time_to_first_replacement_v4.", fmt)),
         fig, width = 10, height = 11, dpi = 300, device = fmt)
}


# ------------------------------------------------------------------------------
# 4. Shareable table behind the figure (masked)
# ------------------------------------------------------------------------------
write_csv(
  cells %>% transmute(database_id, device_model,
                      n_devices = mask(n_devices), n_replaced = mask(n_events),
                      in_cohort, curve_drawn = drawn),
  file.path(outputFolder, "figure4_v4_cell_counts_masked.csv"))
write_csv(box_stats %>% select(device_model, n_devices, p10, p25, p50, p75, p90),
          file.path(outputFolder, "figure4_v4_panelA_quantiles_years.csv"))

message("Figure 4 v4 saved. Curves drawn for: ",
        paste(sprintf("%s/%s", curves %>% distinct(database_id, device_model) %>%
                        pull(database_id),
                      curves %>% distinct(database_id, device_model) %>%
                        pull(device_model)), collapse = ", "))
