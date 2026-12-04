#-------------------------------------------------------------------------------
#   Run stan models using HPC cluster
#-------------------------------------------------------------------------------

message("============================================================")
message("Starting hpc_cis_analysis.R")
message("M = ",commandArgs(trailingOnly = TRUE))
message("Start time: ", Sys.time())
message("Slurm job ID: ", Sys.getenv("SLURM_JOB_ID"))
message("Slurm array job ID: ", Sys.getenv("SLURM_ARRAY_JOB_ID"))
message("Slurm array task ID: ", Sys.getenv("SLURM_ARRAY_TASK_ID"))
message("============================================================")

# For use with SBATCH on Slurm Scheduler. 
# DO NO RUN OUTSIDE OF SLURM.

# Housekeeping  ----------------------------------------------------------------
rm(list = ls())

# Load in packages
message("[", Sys.time(), "] Loading packages...")
library(cmdstanr)
library(posterior)
message("[", Sys.time(), "] Packages loaded")

# directories
mod_dir <- "hpc/stan_scripts"
input_dir <- "hpc/data"
out_dir <- "hpc/stan_outputs"


# Select specified dataset  ------------------------------------------------------

# Shell job id for selecting species and response of choice
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))

# Load in command arguments
message("[", Sys.time(), "] Load in command arguments... ")
arg <- commandArgs(trailingOnly = TRUE)
if (length(arg) < 1) {
  stop("Missing required arguments")
}
message("[", Sys.time(), "] Loaded in following arguments: ",arg)

# Select response type
message("[", Sys.time(), "] Selecting model response for arg ...")
mod_arg <- arg[1]
if(!mod_arg %in% c(
  "interval_density", 
  # "sample_den", 
  "interval_mean_wt", 
  "interval_mean_length",
  # "biomass_mean"
  "interval_biomass_mean",
  "production_mean",
  "ptob"
  )
  ) {
  stop(
    "mod argument must be 'interval_density', 'interval_mean_wt', ",
    "'interval_mean_length' 'interval_biomass_mean', 'production_mean', ", 
    "or 'ptob'"
    )
}
message("[", Sys.time(), "] Model arguement: ",mod_arg," extracted")


message("[", Sys.time(), "] Selecting input file for array task ", task,
        " and mod arg: ",mod_arg)
file_name <- list.files(
  input_dir,
  # pattern = "\\.rds$",
  pattern = paste0(mod_arg,".*\\.rds$"),
  full.names = TRUE
)[task]
message("[", Sys.time(), "] Input file: ", file_name)


# Load in data
message("[", Sys.time(), "] Loading data...")
data <- readRDS(file_name)
message("[", Sys.time(), "] Data loaded")

# Select model type

message(
  "[", Sys.time(), "] Selecting model type based on response arg: ", mod_arg
  )
if(mod_arg %in% c(
  # "sample_den", 
  "interval_density",
  # "biomass_mean",
  "interval_biomass_mean",
  "production_mean"
  )) {
  mod_name <- "tweedie_mvn_regyear_effects.stan" 
}

if(mod_arg %in% c(
  "ptob",
  "interval_mean_wt", 
  "interval_mean_length"
  )){
  mod_name <- "hurdle_mvn_regyear_effects.stan"
}
message("[", Sys.time(), "] ",mod_name," selected")

if(grepl("tweedie",mod_name)) {
  # Set selected value for m
  message("[", Sys.time(), "] Setting M value based on shell argument...")
  m_arg <- arg[2]
  if (is.na(m_arg)) {
    stop("Missing required argument M")
  }
  # if (length(m_arg) > 1) {
  #   stop("Multiple values supplied for argument M")
  # }
  M <- as.numeric(m_arg)
  if (is.na(M)) {
    stop("Argument 'value' must be numeric")
  }
  data$M <- M
  message("[", Sys.time(), "] Set M in data to ", M)
} else {
  message("[", Sys.time(), "] Hurdle model does not require M input.")
}


# Run models  ------------------------------------------------------------------

# Load in model
message("[", Sys.time(), "] Compiling/loading Stan model...")
mod <- cmdstan_model(file.path(mod_dir,mod_name))
message("[", Sys.time(), "] Stan model ready")

# Run model
n_iter <- 2000
n_warm <- 1000
chains <- 4

message("------------------------------------------------------------")
message(paste0("[", Sys.time(), "] Starting Stan sampling for ", mod_name))
message(paste0("Chains: ", chains))
message(paste0("Warmup iterations: ", n_warm))
message(paste0("Sampling iterations: ", n_iter))
message("------------------------------------------------------------")

start_time <- Sys.time()

out <- mod$sample(
  data = data,
  iter_sampling = n_iter, 
  iter_warmup = n_warm,
  chains = chains,
  parallel_chains = 4,
  adapt_delta = 0.95,
  init = 0.5
)

end_time <- Sys.time()

message("------------------------------------------------------------")
message("[", end_time, "] Stan sampling complete")
message("Sampling time: ", round(
  difftime(end_time, start_time, units = "mins"), 2
), " minutes")
message("------------------------------------------------------------")


# Diagnostics  -----------------------------------------------------------------

# Check for convergence or sampling issues
message("[", Sys.time(), "] Checking convergence and sampling diagnostics...")

# convergence
conv <- out$summary(NULL, c("rhat", "ess_bulk","ess_tail"))
high_rhat <- sum(conv$rhat > 1.01, na.rm = TRUE)
low_ess_bulk   <- sum(conv$ess_bulk < 400, na.rm = TRUE)
low_ess_tail   <- sum(conv$ess_tail < 400, na.rm = TRUE)

conv_issues <- high_rhat + low_ess_bulk + low_ess_tail

diag_tag <- NULL
if (conv_issues != 0) {
  max_rhat <- max(conv$rhat, na.rm = T)
  min_bulk <- min(conv$ess_bulk, na.rm = T)
  min_tail <- min(conv$ess_tail, na.rm = T)
  
  rhat_vars <- conv$variable[!is.na(conv$rhat) & conv$rhat > 1.01]
  bulk_vars <- conv$variable[!is.na(conv$ess_bulk) & conv$ess_bulk < 400]
  tail_vars <- conv$variable[!is.na(conv$ess_tail) & conv$ess_tail < 400]
  
  message("============================================================")
  message("WARNING")
  message("Convergence issues dectected:")
  message("  Rhat > 1.01: ", high_rhat)
  message("  Max Rhat: ", max_rhat)
  message("  Bulk ESS < 400: ", low_ess_bulk)
  message("  Min Bulk ESS: ", min_bulk)
  message("  Tail ESS < 400: ", low_ess_tail)
  message("  Min Tail ESS: ", min_tail)
  message("============================================================")
  
  message("High rhat varibles: ", rhat_vars)
  message("High ess_bulk varibles: ", bulk_vars)
  message("High ess_tail varibles: ", tail_vars)
  
  diag_tag <- "_NOCONVERG"
  # stop("convergence issues detected. Model outputs will not be saved")
}

# sampling
diag <- out$diagnostic_summary()
div <- sum(diag$num_divergent)
tree <- sum(diag$num_max_treedepth)

# combined issues
samp_issues <- div

if (samp_issues == 0) {
  message("============================================================")
  message("No issues dectected:")
  message("  Rhat > 1.01: ", high_rhat)
  message("  Bulk ESS < 400: ", low_ess_bulk)
  message("  Tail ESS < 400: ", low_ess_tail)
  message("  Divergent transitions: ", div)
  message("  Max tree depth exceeded: ", tree)
  message("============================================================")
} else {
  message("============================================================")
  message("WARNING")
  message(" Sampling issues detected:")
  message("  Rhat > 1.1: ", high_rhat)
  message("  Bulk ESS < 400: ", low_ess_bulk)
  message("  Tail ESS < 400: ", low_ess_tail)
  message("  Divergent transitions: ", div)
  message("  Max tree depth exceeded: ", tree)
  message("============================================================")
  
  diag_tag <- "_DIVERGENT"
}


# Export  ----------------------------------------------------------------------

# Name file and export

if(grepl("tweedie",mod_name)) {
  out_name <-  file_name |>
    gsub("hpc/data",out_dir,x=_) |>
    gsub(
      "_input_data",
      paste0("_stan_out_M",M,diag_tag),
      x=_)
} else {
  out_name <-  file_name |>
    gsub("hpc/data",out_dir,x=_) |>
    gsub(
      "_input_data",
      paste0("_stan_out",diag_tag),
      x=_)
}

out$save_object(out_name)
message("[", Sys.time(), "] Model successfully saved:")
message("  ", out_name)


# End script  ------------------------------------------------------------------

message("============================================================")
message("Finished hpc_csi_analysis.R run")
message("End time: ", Sys.time())
message("============================================================")

