# IPG Utilization-Pattern Study
# Edit sections 1 and 2 only.

# --- 1. Site-specific settings ---

databaseId        <- "SiteA"             # Site identifier
cdmDatabaseSchema <- "CDM_SCHEMA.dbo"    # CDM schema (e.g. "CohortDB.dbo")
dbms              <- "sql server"        # "sql server", "postgresql", "redshift", "oracle"

connectionDetails <- DatabaseConnector::createConnectionDetails(
  dbms     = dbms,
  server   = "localhost",
  port     = 1433,                       # SQL Server default port
  user     = "user",
  password = "password",
  pathToDriver = "./"
)

# --- 2. Study parameters (shared across all sites - do not change) ---

studyStartDate       <- "2005-01-01" # first IPG in Korea (Soletra, 2005)
studyEndDate         <- "2025-12-31"

# Prior observation is not an exclusion in SQL; it is applied in analysis.
priorObservationDays            <- 365
sensitivityPriorObservationDays <- 0

# Counts below this are masked in exported aggregates
minCellCount <- 5

# --- 3. Execute ---

source("R/Execute.R")

execute(
  connectionDetails    = connectionDetails,
  cdmDatabaseSchema    = cdmDatabaseSchema,
  databaseId           = databaseId,
  outputFolder         = file.path("result", databaseId),
  studyStartDate       = studyStartDate,
  studyEndDate         = studyEndDate,
  priorObservationDays = priorObservationDays,
  sensitivityPriorObservationDays = sensitivityPriorObservationDays,
  minCellCount         = minCellCount
)
