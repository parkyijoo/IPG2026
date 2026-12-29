# Runs the cohort SQL, extracts results to CSV, draws the site figures and
# writes run_status.csv. Called from CodeToRun.R.

PACKAGE_VERSION <- "1.2.0"

execute <- function(connectionDetails,
                    cdmDatabaseSchema,
                    databaseId,
                    outputFolder,
                    studyStartDate     = "2005-01-01",
                    studyEndDate       = "2025-12-31",
                    priorObservationDays = 365,
                    sensitivityPriorObservationDays = 0,
                    minCellCount       = 5) {

  localFolder <- file.path(outputFolder, "local_only")
  for (sub in c("pdf", "png")) {
    dir.create(file.path(outputFolder, sub), recursive = TRUE, showWarnings = FALSE)
  }
  dir.create(localFolder, recursive = TRUE, showWarnings = FALSE)

  # used by common.R and figures.R
  assign("result_dir",             outputFolder, envir = .GlobalEnv)
  assign("output_dir",             outputFolder, envir = .GlobalEnv)
  assign("local_dir",              localFolder,  envir = .GlobalEnv)
  assign("min_cell_count",         minCellCount, envir = .GlobalEnv)
  assign("sensitivity_prior_days", sensitivityPriorObservationDays, envir = .GlobalEnv)

  # Each step is logged to run_status.csv; a failed step does not stop the run.
  statusRows <- list()
  recordStep <- function(step, type, expr) {
    t0 <- Sys.time()
    warns <- character()
    out <- tryCatch(
      withCallingHandlers({
        value <- force(expr)
        list(status = "ok", message = "",
             n_rows = if (is.data.frame(value)) nrow(value) else NA_integer_)
      }, warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
      error = function(e) list(status = "failed", message = conditionMessage(e),
                               n_rows = NA_integer_))
    if (out$status == "ok" && length(warns) > 0) {
      out$status  <- "warning"
      out$message <- paste(unique(warns), collapse = " | ")
    }
    statusRows[[length(statusRows) + 1L]] <<- data.frame(
      step = step, type = type, status = out$status, n_rows = out$n_rows,
      elapsed_sec = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
      message = substr(out$message, 1, 500), stringsAsFactors = FALSE)
    if (out$status != "ok") message("    ", toupper(out$status), " - ", step, ": ", out$message)
    invisible(out$status)
  }
  writeRunStatus <- function() {
    df <- if (length(statusRows)) do.call(rbind, statusRows) else
      data.frame(step = character(), type = character(), status = character(),
                 n_rows = integer(), elapsed_sec = numeric(), message = character())
    readr::write_csv(df, file.path(outputFolder, "run_status.csv"))
    nfail <- sum(df$status == "failed")
    message("\n  run_status.csv written (", nrow(df), " steps, ", nfail, " failed, ",
            sum(df$status == "warning"), " with warnings)")
    if (nfail > 0) {
      message("  Failed steps: ", paste(df$step[df$status == "failed"], collapse = ", "))
      message("  Please send run_status.csv together with the results.")
    }
  }
  on.exit(writeRunStatus(), add = TRUE)

  message("============================================")
  message("  IPG Utilization-Pattern Study  v", PACKAGE_VERSION)
  message("  Database : ", databaseId)
  message("  CDM      : ", cdmDatabaseSchema)
  message("  Output   : ", outputFolder)
  message("  Prior obs: ", priorObservationDays, " d (primary), ",
          sensitivityPriorObservationDays, " d (sensitivity)")
  message("============================================\n")

  conn <- DatabaseConnector::connect(connectionDetails)
  on.exit(DatabaseConnector::disconnect(conn), add = TRUE)

  # --- SQL ---
  sqlPath <- file.path("sql", "CreateCohort.sql")
  message("  Running CreateCohort.sql ...")
  recordStep("CreateCohort.sql", "sql", {
    sql <- SqlRender::readSql(sqlPath)
    sql <- SqlRender::render(sql,
                             cdm_database_schema    = cdmDatabaseSchema,
                             study_start_date       = studyStartDate,
                             study_end_date         = studyEndDate,
                             prior_observation_days = priorObservationDays)
    sql <- SqlRender::translate(sql, targetDialect = connectionDetails$dbms)
    DatabaseConnector::executeSql(conn, sql, progressBar = TRUE)
    NULL
  })

  # --- Extract ---
  message("\nExtracting results ...\n")
  extractAndSave <- function(query, filename, patientLevel = FALSE, countCols = NULL) {
    dest <- if (patientLevel) localFolder else outputFolder
    recordStep(filename, if (patientLevel) "extract-patient-level" else "extract-aggregate", {
      df <- DatabaseConnector::querySql(conn, query)
      names(df) <- tolower(names(df))
      if (!patientLevel && !is.null(countCols) && minCellCount > 0) {
        for (cc in intersect(countCols, names(df))) {
          df[[cc]] <- ifelse(df[[cc]] > 0 & df[[cc]] < minCellCount, NA, df[[cc]])
        }
      }
      readr::write_csv(df, file.path(dest, filename))
      message("  Saved: ", if (patientLevel) "local_only/" else "", filename,
              "  (", nrow(df), " rows)")
      df
    })
  }

  # patient-level (local_only/)
  extractAndSave(
    "SELECT person_key, index_date, model_name, match_type,
            observation_period_start_date, observation_period_end_date,
            prior_obs_days, death_date,
            gender, age_at_index, age_group
     FROM #qualified_person",
    "qualified_person.csv", patientLevel = TRUE)

  extractAndSave(
    "SELECT k.person_key, s.implant_date, s.model_name, s.match_type,
            s.implant_seq, s.days_since_prev, s.device_count
     FROM #implant_seq s
     JOIN #person_key k ON k.person_id = s.person_id
     ORDER BY k.person_key, s.implant_seq",
    "IPG_implant_seq.csv", patientLevel = TRUE)

  extractAndSave(
    "SELECT index_date        AS implant_date,
            model_name,
            1                 AS implant_seq,
            NULL              AS days_since_prev,
            condition_concept_id,
            concept_name,
            first_event_date  AS condition_start_date,
            time_to_event     AS cond_days_from_index
     FROM #cond_incident",
    "cond_post.csv", patientLevel = TRUE)

  # aggregates
  extractAndSave(
    "SELECT model_name,
            COUNT(*)                                              AS n,
            SUM(CASE WHEN gender = 'Male'   THEN 1 ELSE 0 END)   AS n_male,
            SUM(CASE WHEN gender = 'Female' THEN 1 ELSE 0 END)   AS n_female,
            AVG(1.0 * age_at_index)                               AS mean_age
     FROM #qualified_person
     GROUP BY model_name",
    "baseline_characteristics.csv", countCols = c("n", "n_male", "n_female"))

  extractAndSave(
    sprintf(
      "SELECT model_name,
              COUNT(*) AS n,
              SUM(CASE WHEN prior_obs_days >= %1$d THEN 1 ELSE 0 END) AS n_meets_sensitivity,
              MIN(prior_obs_days) AS min_prior_obs_days,
              AVG(1.0 * prior_obs_days) AS mean_prior_obs_days,
              MAX(prior_obs_days) AS max_prior_obs_days
       FROM #qualified
       GROUP BY model_name", sensitivityPriorObservationDays),
    "prior_observation_distribution.csv", countCols = c("n", "n_meets_sensitivity"))

  extractAndSave("SELECT * FROM #baseline1",  "baseline0.csv")
  extractAndSave("SELECT * FROM #baseline7",  "baseline7.csv")
  extractAndSave("SELECT * FROM #baseline30", "baseline30.csv")

  extractAndSave("SELECT * FROM #basedrug1",   "basedrug1.csv")
  extractAndSave("SELECT * FROM #basedrug7",   "basedrug7.csv")
  extractAndSave("SELECT * FROM #basedrug30",  "basedrug30.csv")
  extractAndSave("SELECT * FROM #afterdrug1",  "afterdrug1.csv")
  extractAndSave("SELECT * FROM #afterdrug7",  "afterdrug7.csv")
  extractAndSave("SELECT * FROM #afterdrug30", "afterdrug30.csv")

  extractAndSave("SELECT * FROM #incidence_by_model",  "incidence_by_model.csv")
  extractAndSave("SELECT * FROM #incidence_overall",   "incidence_overall.csv")

  extractAndSave(
    sprintf(
      "SELECT 1 AS step_id, 'IPG records matched (deduplicated)' AS step_name,
              COUNT(DISTINCT person_id) AS person_cnt FROM #device_all
       UNION ALL
       SELECT 2, 'Same-day merged implant events',
              COUNT(DISTINCT person_id) FROM #implant_event
       UNION ALL
       SELECT 3, 'First implant only',
              COUNT(*) FROM #implant_seq WHERE implant_seq = 1
       UNION ALL
       SELECT 4, 'First implant within an observation period',
              COUNT(DISTINCT person_id) FROM #qual_obs
       UNION ALL
       SELECT 5, 'First implant within the study window',
              COUNT(DISTINCT person_id) FROM #qual_window
       UNION ALL
       SELECT 6, 'Meets prior observation requirement (primary)',
              COUNT(DISTINCT person_id) FROM #qualified
       UNION ALL
       SELECT 7, 'Would meet prior observation requirement (sensitivity)',
              COUNT(DISTINCT person_id) FROM #qual_window WHERE prior_obs_days >= %1$d
       UNION ALL
       SELECT 8, 'With follow-up > 0 day (after censoring)',
              COUNT(*) FROM #followup
       ORDER BY step_id", sensitivityPriorObservationDays),
    "attrition.csv", countCols = "person_cnt")

  # --- Figures ---
  message("\nGenerating figures ...\n")
  source("R/common.R")
  source("R/figures.R")

  recordStep("metadata.csv", "extract-aggregate", {
    readr::write_csv(
      data.frame(
        database_id            = databaseId,
        package_version        = PACKAGE_VERSION,
        cdm_database_schema    = cdmDatabaseSchema,
        study_start_date       = studyStartDate,
        study_end_date         = studyEndDate,
        prior_observation_days = priorObservationDays,
        sensitivity_prior_observation_days = sensitivityPriorObservationDays,
        min_cell_count         = minCellCount,
        scripts_present        = paste(FIGURES, collapse = ";"),
        execution_date         = as.character(Sys.Date()),
        r_version              = paste(R.version$major, R.version$minor, sep = "."),
        stringsAsFactors       = FALSE),
      file.path(outputFolder, "metadata.csv"))
    NULL
  })

  for (fig in FIGURES) {
    message("  ", fig, " ...")
    recordStep(fig, "figure", { get(fig)(); NULL })
  }

  message("\n  Patient-level files are in local_only/ and are not part of the results.",
          "\n  Send the contents of ", outputFolder, " except local_only/.")

  message("\n============================================")
  message("  Complete. Results saved to: ", outputFolder)
  message("============================================")
  invisible(outputFolder)
}
