message("============================================================")
message("Start hpc_model_fit_diagonstics.R")
message("Start time: ", Sys.time())
message("Slurm job ID: ", Sys.getenv("SLURM_JOB_ID"))
message("Slurm array job ID: ", Sys.getenv("SLURM_ARRAY_JOB_ID"))
message("Slurm array task ID: ", Sys.getenv("SLURM_ARRAY_TASK_ID"))
message("============================================================")

# For use with SBATCH on Slurm Scheduler. 
# DO NO RUN OUTSIDE OF SLURM.

## NEED TO DO  ###

# PPC MEAN GROUPS
# RESIDUAL QQ
# RESIDUAL VS FITTED
# RESIDUAL REGION-YEAR


# House keeping  ===============================================================
rm(list = ls())

### Load Packages and custum functions  ###
message("[", Sys.time(), "] Loading packages...")

library(cmdstanr)
library(dplyr)
library(ggplot2)
library(bayesplot)

# source("hpc/R_scripts/hpc_diag_functions.R")

message("[", Sys.time(), "] Packages loaded")

### Directories  ###
out_dir <- "hpc/stan_outputs"
data_dir <- "hpc/data"

## Export directories 
dir_list <- list(
  
  # Main directories
  int = "hpc/intermediate_diag",
  diag = "hpc/diagnostics",
  
  # Sub directories
  trace = "hpc/diagnostics/convergence/trace_plots",
  rhat = "hpc/diagnostics/convergence/rhat",
  ess_bulk = "hpc/diagnostics/convergence/ess_bulk",
  ess_tail = "hpc/diagnostics/convergence/ess_tail",
  ppc_stat = "hpc/diagnostics/ppc_plots/stat",
  ppc_den = "hpc/diagnostics/ppc_plots/density"
  
)


### Create any export directories that do not exist  ###
message("[", Sys.time(), "] Checking if export directories exist...")

lapply(dir_list, function(x) {
  if (!dir.exists(x)) {
    dir.create(x, recursive = TRUE)
    
    message("[", Sys.time(), "] Created directory ",x)
  }
})

message("[", Sys.time(), "] All export directories now exist")



# Load in data  ================================================================

###  Extract task id to select model file  ### 
message("[", Sys.time(), "] Extracting task id...")

arg <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))

if (length(arg) < 1) {
  stop("Missing required arguments")
}

message("[", Sys.time(), "] Task id ", arg, " loaded")

###  Select model file  ### 
message("[", Sys.time(), "] Selecting model file...")

out_file <- list.files(out_dir)[arg]

message("[", Sys.time(), "] ", out_file, " selected")

###  Load in model output  ### 
message("[", Sys.time(), "] Loading in model output...")

out <- readRDS(file.path(out_dir,out_file)) 

message("[", Sys.time(), "] Model output loaded")

### Find corresponding data list for model output  ###
message("[", Sys.time(), "] Searching for model input data file...")

mods <- gsub("_stan_out_M100.rds|_stan_out.rds","",out_file)
all_data_files <- list.files(data_dir)
data_file <- all_data_files[grepl(mods,all_data_files)]

if (length(data_file) > 1) {
  stop("Multiple data files contain model name: ", mods )
}

message("[", Sys.time(), "] ", data_file, " selected")


### Load in input data  ###
message("[", Sys.time(), "] Loading input data")

data_list <- readRDS(file.path(data_dir,data_file))

message("[", Sys.time(), "] ", data_file, " loaded")


### Extract model type  ###
message("[", Sys.time(), "] Extracting model type...")

if (grepl("_M",out_file)) {
  mod.type <- "tweedie"
}else{
  mod.type <- "hurdle"
}

message("[", Sys.time(), "] Extracted model type: ", mod.type)


### Create model indexing names  ###
message("[", Sys.time(), "] Creating model indexing names...")

sp <- stringr::str_split_fixed(mods, "_", n = 2)[1]
response <- stringr::str_split_fixed(mods, "_", n = 2)[2]

message(
  "[", Sys.time(), 
  "] Indices for species: ", sp, " and response: ", response, " created"
)


### Create plot title/file output names  ###
message("[", Sys.time(), "] Creating output names...")

response_name_list <- c(
  "ptob" = "ptob",
  "interval_mean_wt" = "mean_body_size",
  "interval_density" = "density",
  "interval_biomass_mean" = "biomass",
  "production_mean" = "production"
)

output_name <- paste(sp,response_name_list[response],sep = "_")

message("[", Sys.time(), "] COutput name assigned as ",output_name)



# Convergence  =================================================================


# Trace plots  -----------------------------------------------------------------
message("[", Sys.time(), "] Starting traceplot creation")

### Create a list of parameters to extract traceplots form  ###
message("[", Sys.time(), "] Creating trace plot list")

trace_list <- list(
  hurdle = NULL,
  gamma = c("gamma"),
  L_omega = c("L_omega"),
  variance = NULL
)

if (mod.type == "hurdle") {
  
  trace_list$hurdle <- c("delta","tau_hurdle")
  trace_list$variance <- c(
    "sigma","tau","theta_fixed","log_alpha_mean","sigma_log_alpha"
  )
  
  message("[", Sys.time(), "] Trace plot list created based on hurdle model")
} else {
  
  trace_list$variance <- c("sigma","tau","theta_fixed","phi","power")
  
  message("[", Sys.time(), "] Trace plot list created based on tweedie model")
}


### Save traceplots as multi-paged pdfs  ###
message("[", Sys.time(), "] Startig traceplot export...")

trace_file <- paste0("trace_plots_",output_name,".pdf")
trace_path <- file.path(dir_list$trace,trace_file)

pdf(trace_path, width = 8.5, height = 11)

for (i in seq_along(trace_list)) {
  if(is.null(trace_list[[i]])) next
  print(mcmc_trace(out$draws(variables = trace_list[[i]])))
}

dev.off()

message("[", Sys.time(), "] Traceplot export as ", trace_path) 



# Rhat and ess histograms  -----------------------------------------------------

### Extract rhat and ess values  ###
message("[", Sys.time(), "] Extracting rhat and ess values...")

conv <- out$summary(NULL,c("rhat","ess_bulk","ess_tail"))

message("[", Sys.time(), "] rhat and ess values extracted")


### Export histograms ###
message("[", Sys.time(), "] Exporting histograms...")

hist_limits <- c(
  "rhat" = 1.01,
  "ess_bulk" = 400,
  "tail_bulk" = 400
)


lapply(c("rhat","ess_bulk","ess_tail"), function(x){
  
  message("[", Sys.time(), "] Exporting histogram for ",x,"...")
  
  plot_df <- conv
  plot_df$value <- plot_df[[x]]
  
  plot <- ggplot(plot_df, aes(x = value)) +
    geom_histogram(fill = "steelblue", color = "white") +
    xlab(x)+
    labs(title=output_name) +
    geom_vline(xintercept = hist_limits[x], color = "red",linewidth = 2)+
    theme_classic()
  
  file_name <- paste(x,"_hist_",output_name,".png")
  file_path <- file.path(dir_list[[x]],file_name)
  
  ggsave(
    file_path,
    plot=plot,
    height = 6,
    width = 6,
    dpi = 300,
    bg = "white"
  )
  
  message("[", Sys.time(), "] Histograms exported as ",file_path)
  
  ### Export raw ggplot objects for combined plots
  message("[", Sys.time(), "] Exporting raw histogram object for ",x,"...")
  
  raw_name <- paste(x,"_hist_",output_name,".rds")
  saveRDS(conv,file.path(dir_list$int,raw_name))
  
  message("[", Sys.time(), "] Raw histogram object exported as ",raw_name)
  
})



# Tweedie model fit diagnostics  ===============================================

if (mod.type == "tweedie") {
  
  message("[", Sys.time(), "] Starting tweedie diagnostics...")
  
  ### Extract M value  ###
  message("[", Sys.time(), "] Extracting M value ...")
  
  M <- as.numeric(sub(".*_M([0-9.]+)\\..*", "\\1", out_file))
  
  if (is.na(M)) {
    stop("make sure M is included in file name")
  }
  
  message("[", Sys.time(), "]  M of ", M, " extracted")
  
  ### M value diagnostics  ###
  message("[", Sys.time(), "] Starting M value diagnostics......")
  
  lambda_draws <- posterior::as_draws_matrix(out$draws("lambda"))
  max_lambda <- quantile(lambda_draws, 0.999)
  M_required <- qpois(
    1 - 1e-10,
    lambda = max_lambda
  )
  
  print(data.frame(
    tolerance = c(1e-6, 1e-8, 1e-10, 1e-12),
    M = c(
      qpois(1 - 1e-6, max_lambda),
      qpois(1 - 1e-8, max_lambda),
      qpois(1 - 1e-10, max_lambda),
      qpois(1 - 1e-12, max_lambda)
    )
  )
  )
  
  if (M_required > M) {
    warning(
      "Provided M ", 
      M, 
      " is lower than recommened M of ", 
      M_required, 
      " at the level of 1e-10"
    )
    write.csv(NULL,file.path(dir_list$diag,paste0("LOW_M_",mods)))
  } else {
    
    message("[", Sys.time(), "] No issues with M")
    
  }
  
  ### Run model fit function  ###
  message("[", Sys.time(), "] Running model fit function...")
  
  diag <- tweedie_diagnostics(
    fit = out,
    y = data_list$y,
    st = data_list$st,
    yr = data_list$yr,
    rg = data_list$rg
  )
  
  message("[", Sys.time(), "] Model fit function ran successfully")
  
}




# Hurdle model fit diagnostics  ================================================
if (mod.type == "hurdle") {
  message("[", Sys.time(), "] Starting Hurdle diagnostics...")
  
  ### Run model fit function  ###
  message("[", Sys.time(), "] Running model fit function...")
  
  diag <- hurdle_diagnostics(
    fit = out,
    y = data_list$y,
    st = data_list$st,
    yr = data_list$yr,
    rg = data_list$rg
  )
  
  message("[", Sys.time(), "] Model fit function ran successfully")
}


# PPC ==========================================================================

message("[", Sys.time(), "] Starting PPC diagnositcs...")

### Extract simulated data  ###
message("[", Sys.time(), "] Extracting simulated data...")

y_rep <- out$draws("y_rep", format = "matrix")

message("[", Sys.time(), "] Simulated data extracted")



# PPC Density plots  -----------------------------------------------------------

### Create PPC density plots  ###
message("[", Sys.time(), "] Creating PPC density plot...")

ppc_den <- ppc_dens_overlay(
  data_list$y,
  y_rep[1:1000,]
) + 
  labs(title = output_name) 

message("[", Sys.time(), "] PPC density plot created")


### Export plot for repository  ###
message("[", Sys.time(), "] Exporting ppc density plot...")

ppc_den_name <- paste0("ppc_den_",output_name,".png")
ppc_den_path <- file.path(dir_list$ppc_den,ppc_den_name)
ggsave(
  ppc_den_path,
  ppc_den,
  height = 4,
  width =4,
  dpi = 300,
  bg = "white"
)

message("[", Sys.time(), "] ppc density plot exported as ",ppc_den_path)


### Export raw ggplot object to be combined  ###
message("[", Sys.time(), "] Exporting raw ppc den ggplot object...")

ppc_den_raw <- ppc_den +theme(legend.position = "none")
ppc_den_raw_name <- paste0("ppc_den_",output_name,".rds")
saveRDS(ppc_den_raw,file.path(dir_list$int,ppc_den_raw_name))

message("[", Sys.time(), "] Raw ppc den ggplot object expport as ",ppc_den_raw_name)



# PPC group means  -------------------------------------------------------------




# PPC statistic plot   ---------------------------------------------------------


### Create a list of statistics to calculate
upper90 <- function(x) quantile(x, probs = 0.90)
prop_zero <- function(x) mean(x == 0)
ppc_stats <- c("mean","median","sd","upper90","prop_zero")


lapply(ppc_stats, function(x) {
  
  message("[", Sys.time(), "] Exporting ppc ",x," plot...")
  
  plot <- ppc_stat(
    y = data_list$y,
    yrep = y_rep,
    stat = x
  )+ 
    labs(title = output_name)
  
  file_name <- paste0("ppc_",x,"_plot_",output_name,".png")
  file_path <- file.path(dir_list$ppc_stat,file_name)
  
  ggsave(
    file_path,
    plot=plot,
    height = 4,
    width = 4,
    dpi = 300,
    bg = "white"
    
  )
  
  message("[", Sys.time(), "] Exported ",file_path)
  
})


# PPC Summary table  -----------------------------------------------------------
ppc_summary <- function(y, y_rep) {
  # Ensure y_rep stays a matrix even if a group has only 1 observation
  if (!is.matrix(y_rep)) {
    y_rep <- matrix(y_rep, ncol = 1L)
  }
  
  data.frame(
    mean      = mean(rowMeans(y_rep) >= mean(y)),
    median    = mean(matrixStats::rowMedians(y_rep) >= median(y)),
    sd        = mean(matrixStats::rowSds(y_rep) >= sd(y)),
    max       = mean(matrixStats::rowMaxs(y_rep) >= max(y)),
    upper90   = mean(
      matrixStats::rowQuantiles(y_rep, probs = 0.90) >= 
        quantile(y, 0.90, names = FALSE)),
    prop_zero = mean(rowMeans(y_rep == 0) >= mean(y == 0))
  )
}

# group_ppc <- function(y, y_rep, yr, rg) {
#   # Split row indices by group once (avoids repeated string matching & regex parsing)
#   idx_list <- split(seq_along(y), list(rg = rg, yr = yr), drop = TRUE)
#   
#   res_list <- lapply(idx_list, function(idx) {
#     df <- ppc_summary(y[idx], y_rep[, idx, drop = FALSE])
#     df$rg <- rg[idx[1L]]
#     df$yr <- yr[idx[1L]]
#     df
#   })
#   
#   do.call(rbind, res_list)
# }


message("[", Sys.time(), "] Creating PPC summary tables....")

y_rep <- out$draws("y_rep", format = "draws_matrix")
y <- data_list$y
# yr <- data$yr
# rg <- data$rg[data$st]

ppc_summary <- ppc_summary(y, y_rep)
ppc_summary$species <- sp
ppc_summary$response <- response

message("[", Sys.time(), "] Creating PPC summary table created")


### Export table  ###
message("[", Sys.time(), "] Exporting PPC summary table...")

ppc_table_name <- paste0("ppc_summary_",mods,".csv")
write.csv(
  ppc_summary,
  file.path(
    dir_list$int,
    ppc_table_name
  ),
  row.names = F
)

message("[", Sys.time(), "] ppc summary exported",ppc_table_name)



# Export model fit diagnostics  ================================================

message("[", Sys.time(), "] Exporting model fit diagnostics...")

# ### Export PPC table  ###
# message("[", Sys.time(), "] Exporting ppc tables...")
# 
# ppc <-diag$ppc$summary %>% 
#   mutate(
#     species = sp,
#     response = response
#   )
# 
# write.csv(
#   ppc,
#   file.path(
#     dir_list$diag,
#     "tables",
#     paste0("ppc_",mods,".csv")
#   ),
#   row.names = F
# )
# 
# message("[", Sys.time(), "] ppc tables exported")


### Export hurdle diagnostics
message("[", Sys.time(), "] Exporting hurdle diagnostics...")

if (mod.type == "hurdle") {
  
  hurd <- diag$hurdle %>% as.data.frame() %>% 
    mutate(
      species = sp,
      response = response
    )
  
  write.csv(
    hurd,
    file.path(
      dir_list$diag,
      "tables",
      paste0("hurdle_",mods,".csv")
    ),
    row.names = F
  )
  
  message("[", Sys.time(), "] Hurdle diagnostics exported")
  
}else{
  
  message("[", Sys.time(), "] Tweedie model does not have hurdle diagnostics")
  
}


### Export plots  ###
message("[", Sys.time(), "] Exporting model fit plots...")

plot_names <- c(
  "ppc_density",
  "ppc_ecdf",
  "ppc_median",
  "ppc_sd",
  "ppc_zero",
  "ppc_max",
  "ppc_quantiles",
  "rqr_qq",
  "rqr_vs_fitted",
  "group_mean",
  "zero_probability",
  "zero_probability_group"
)


if (mod.type == "hurdle") {
  plot_names <- c(
    plot_names,
    "hurdle_residuals",
    "gamma_residuals"
  )
  
  message("[", Sys.time(), "] Additional hurdle plot names added")
  
} else{
  message("[", Sys.time(), "] Tweedie mode does not have additional plots")
}


lapply(plot_names, function(x) {
  
  ggsave(
    filename = file.path(
      dir_list$diag,
      "plots",
      paste0(x,"_",mods,".png")
    ),
    plot = diag$plots[[x]],
    width = 4,
    height = 6,
    dpi = 300
  )
  
})

message("[", Sys.time(), "] Plots exported")


# End of script  ===============================================================

message("============================================================")
message("Finished hpc_model_fit_diagonstics.R run")
message("End time: ", Sys.time())
message("============================================================")

