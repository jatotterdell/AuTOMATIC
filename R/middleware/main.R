library(futile.logger)
library(tryCatchLog)
library(rstan)
# library(rmarkdown)
library(tidyverse)
library(lubridate)
# library(bookdown)
library(matrixStats)
library(HRW)
library(HDInterval)

source("functions.R")
source("decision_functions.R")
source("randomisation.R")
source("trial_params.R")

options(mc.cores = parallel::detectCores() - 1)
rstan_options(auto_write = TRUE)

theme_set(theme_bw(base_size = 9, base_family = "serif") +
            theme(legend.position = "top",
                  legend.box = "horizontal"))

# Note that REDCap sync is run at 20:00 Perth time
# which is 00:00 UTC time.
# So Sys.Date() in UTC time will align with most recent date of vaccination
# If participants due date is Sys.Date() - 28
# then they are past due if not vaccinated on todays_date
Sys.setenv(TZ = "UTC")

# Use today minus 1 week as reference date to give records
# a chance to "catch-up" if system has been down for a few days
todays_date <- Sys.Date()
refdate     <- todays_date - 7
pastduedate <- refdate - 28

# Exit codes
interim_completed_exit_code <- 100

# Fixed files and paths
raw_dat_path  <- "/data/input_files/accumulated_data.csv"
int_log_path  <- "/data/input_files/logfile.csv"
log_mod_path  <- "automatic_lr_model.stan"
tte_mod_path  <- "automatic_dtte_model.stan"
log_mod_sens_path <- "automatic_lr_model_sens.stan"
tte_mod_sens_path <- "automatic_dtte_model_sens.stan"
out_dir       <- "/data/output_files/"
log_dir       <- paste0(out_dir, "log/")
alloc_seq_dir <- out_dir

# Other pre-specified parameters
n_chains  <- 4
n_warmup  <- 500
n_samples <- 5000
n_randlist<- 2000

if(!dir.exists(out_dir)) {
  message("Creating out folder.")
  dir.create(out_dir)
}
if(!dir.exists(log_dir)) {
  message("Creating log folder.")
  dir.create(log_dir)
}

# Logging using futile.logger
options(keep.source = TRUE)
flog.threshold(INFO)
flog.appender(appender.file(paste0(log_dir, "run_", todays_date, ".log")))

tryCatchLog({
  source("process.R")}
)
