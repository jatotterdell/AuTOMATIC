library(DBI)
library(RPostgreSQL)

fp <- file.path("/mnt/share/PRJ-AuTOMATIC", "automatic-platinumc-vm-archive/data/dbbackups")
fn <- file.path(fp, "automatic-platinumc-dbs-2024-05-13-final-backup.sql")

con <- dbConnect(
  dbDriver("PostgreSQL"),
  dbname = fn,
  host = "localhost",
  port = 5432,
  user = "db_user",
  password = "db_password"
)
