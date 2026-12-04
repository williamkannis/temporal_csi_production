#-------------------------------------------------------------------------------
#
#   Prepare data for HPC analysis scripts
#
#-------------------------------------------------------------------------------

# AUTHOR: William K. Annis

# CREATED: July 13, 2026

# DESCRIPTION: 


# Housekeeping  ----------------------------------------------------------------
rm(list = ls()) 

# Load in packages
library(dplyr)
library(purrr)
library(abind)

# directories
input_dir <- "prod_data"
export_dir <- "hpc_log/data"
export_fix_dir <- "hpc_log_fixed/data"

# Data
den_size_df <- 
  readRDS(file.path(input_dir,"fs_densize_2026-11-18.rds"))
prod_df <- 
  readRDS(file.path(input_dir,"fsprod_igr_2026-11-18.rds"))
phy_site <- 
  readRDS(file.path(input_dir,"phys_site_predictors_2026-11-18.rds"))
phy_reg_year <- 
  readRDS(file.path(input_dir,"phys_regionyear_predictors_2026-11-18.rds"))


# Prep data  -------------------------------------------------------------------

# Remove NA production estimates
prod_for <- prod_df %>% filter(!is.na(production_mean))

# Create a composite production measure using all species
prod_all <- prod_for %>% 
  group_by(site,cum,date,area,interval) %>% 
  summarise(
    across(contains("sample_den"),sum),
    across(contains("biomass"),sum),
    across(contains("production"),sum),
    .groups = "drop"
  ) %>% 
  mutate(species = "all") %>% 
  bind_rows(prod_for) %>% 
  mutate(
    ptob = production_mean/interval_biomass_mean,
    ptob = case_when(
      is.nan(ptob) ~ 0,
      T ~ ptob
    )
  ) %>% 
  
  # Add interval density and size response
  left_join(den_size_df)

# sample info to production data
prod_final <- phy_site %>% 
  distinct(wateryear,region,site,cum) %>% 
  filter(wateryear != 2024) %>%   ## TEMPORARY ASK NATE FOR NEWEST SHARK RIVER DATA (2025)
  left_join(prod_all, by = join_by(site,cum)) %>% 
  filter(!is.na(production_mean)) 
  
samp_df <- prod_final %>% 
  
  # transform response variables to improve convergence
  mutate(
    interval_mean_wt = interval_mean_wt*1000,
    production_mean = production_mean*1000,
    biomass_mean = biomass_mean*1000,
    ptob = ptob*1000 
  )

# Number of species response combinations
cb <- expand.grid(
  unique(samp_df$species),
  c(
    "ptob",
    "interval_density", 
    "interval_mean_wt", 
    "interval_biomass_mean", 
    "production_mean"
    )
)
n_cb <- nrow(cb)


# Model input lists  -----------------------------------------------------------

# Create a stan input data list for each species
input_list <- lapply(1:n_cb, function(i){
  
  # Extract species and response name
  s <- cb[i,1]
  r <- cb[i,2]
  
  # Create column y for response of choice
  samp_df$y <- samp_df[[r]]

  # Extract data for selected specices
  site_df <- samp_df %>% 
    filter(species == s) %>% 
    
    # Create site and year id for random effects
    arrange(region,site,cum) %>% 
    mutate(site_id = cur_group_id(),.by = c(region,site)) %>% 
    mutate(year_id = cur_group_id(),.by = c(wateryear)) %>% 
    mutate(reg_id = cur_group_id(),.by = c(region)) %>% 
    
    # merge in site level predictors
    left_join(phy_site,by = join_by(wateryear,region,site,cum))
  
  ## Region-site bridge
  reg_bridge <- site_df %>% 
    distinct(reg_id,site_id) %>% 
    pull(reg_id)
  
  ## Year-level data prep  ##
  
  # Add year id to year level predictors
  regyear_df <- site_df %>% 
    distinct(region,wateryear,reg_id,year_id) %>% 
    arrange(reg_id,year_id) %>% 
    left_join(phy_reg_year,by = join_by(region,wateryear))
  
  
  ## Predictor prep  ##
  
  # Select 1st-level predictors (create column of 1 for intercept)
  x_df_raw <- site_df %>% 
    mutate(
      int = 1,
      dsldd_int = log(dsldd_int+1)  # has tapered relationship with responses
      ) %>% 
    select(
      cum,
      site,
      int,
      depth,
      dsldd_int,
      plt_cov_int,
      peri_vol_int
    )
  
  # scale and center data
  x_df <- x_df_raw %>% 
    select(-cum,-site) %>% 
    mutate(across(!int,~as.numeric(scale(.x)))) 

  # Select 2nd level predictors (create column of 1 for intercept)
  z_df_raw <- regyear_df %>% 
    mutate(int = 1) %>% 
    select(
      wateryear,
      region,
      reg_id,
      int,
      wet_sum_365day,
      pisc_index
    )
  
  # Arrange predictors into an array, and scale and center data
  z_list <- lapply(1:max(reg_bridge), function(r){
    z_df <- z_df_raw %>% 
      filter(reg_id == r) %>% 
      select(
        -reg_id,
        -region,
        -wateryear
        ) %>% 
      mutate(across(!int,~as.numeric(scale(.x))))
  })
  z_bind <- abind(z_list,along = 3)
  z_data <- aperm(z_bind,c(3,1,2))
  dimnames(z_data)[[1]] <- site_df %>% 
    distinct(region,reg_id) %>% 
    arrange(reg_id) %>% 
    pull(region)
  dimnames(z_data)[[2]] <- site_df %>% 
    distinct(wateryear,year_id) %>% 
    arrange(year_id) %>% 
    pull(wateryear)
  

  ## Stan list  ##
  list(
    N = nrow(site_df),
    `T` = n_distinct(site_df$year_id),
    S = n_distinct(site_df$site_id),
    R = n_distinct(site_df$reg_id),
    K = ncol(x_df),
    H = ncol(x_df),
    L = ncol(z_data[1,,]),
    y = site_df$y,
    yr = site_df$year_id,
    st = site_df$site_id,
    rg = reg_bridge,
    x = x_df,
    x_raw = x_df_raw,
    x_hurdle = x_df,
    z = z_data,
    z_raw = z_df_raw
  )
}
)

# Prepare list for exporting
names(input_list) <- apply(cb, 1, paste, collapse = "_")


# Export  ----------------------------------------------------------------------

# Formatted and filtered production data
saveRDS(prod_final,file.path(input_dir, "fsprod_formatted.rds"))

# HPC analysis data
lapply(1:n_cb,function(i){
  file_name <- paste0(
    names(input_list)[i],
    "_input_data.rds"
  )
  saveRDS(
    input_list[[i]],
    file.path(export_dir,file_name)
    )
}
)


# Model input lists  -----------------------------------------------------------

# Create a stan input data list for each species
input_list_fixed <- lapply(1:n_cb, function(i){
  
  # Extract species and response name
  s <- cb[i,1]
  r <- cb[i,2]
  
  # Create column y for response of choice
  samp_df$y <- samp_df[[r]]
  
  # Extract data for selected specices
  site_df <- samp_df %>% 
    filter(species == s) %>% 
    
    # Create site and year id for random effects
    arrange(region,site,cum) %>% 
    mutate(site_id = cur_group_id(),.by = c(region,site)) %>% 
    mutate(year_id = cur_group_id(),.by = c(wateryear)) %>% 
    mutate(reg_id = cur_group_id(),.by = c(region)) %>% 
    
    # merge in site level predictors
    left_join(phy_site,by = join_by(wateryear,region,site,cum))
  
  ## Region-site bridge
  reg_bridge <- site_df %>% 
    distinct(reg_id,site_id) %>% 
    pull(reg_id)
  
  ## Year-level data prep  ##
  
  # Add year id to year level predictors
  regyear_df <- site_df %>% 
    distinct(region,wateryear,reg_id,year_id) %>% 
    arrange(reg_id,year_id) %>% 
    left_join(phy_reg_year,by = join_by(region,wateryear))
  
  
  ## Predictor prep  ##
  
  # Select 1st-level predictors (create column of 1 for intercept)
  x_df_raw <- site_df %>% 
    mutate(
      int = 1,
      dsldd_int = log(dsldd_int+1)  # has tapered relationship with responses
    ) %>% 
    select(
      cum,
      site,
      int,
      depth,
      dsldd_int,
      plt_cov_int,
      peri_vol_int
    )
  
  # scale and center data
  x_df_hurdle <- x_df_raw %>% 
    select(-cum,-site) %>% 
    mutate(across(!int,~as.numeric(scale(.x)))) 
  
  # Separate out fixed effect
  x_fixed <- x_df_hurdle$dsldd_int
  x_fixed_raw <- x_df_raw$dsldd_int
  x_df <- x_df_hurdle %>% select(-dsldd_int)
  x_df_raw <- x_df_raw %>% select(-dsldd_int)
  
  # Select 2nd level predictors (create column of 1 for intercept)
  z_df_raw <- regyear_df %>% 
    mutate(int = 1) %>% 
    select(
      wateryear,
      region,
      reg_id,
      int,
      wet_sum_365day,
      pisc_index
    )
  
  # Arrange predictors into an array, and scale and center data
  z_list <- lapply(1:max(reg_bridge), function(r){
    z_df <- z_df_raw %>% 
      filter(reg_id == r) %>% 
      select(
        -reg_id,
        -region,
        -wateryear
      ) %>% 
      mutate(across(!int,~as.numeric(scale(.x))))
  })
  z_bind <- abind(z_list,along = 3)
  z_data <- aperm(z_bind,c(3,1,2))
  dimnames(z_data)[[1]] <- site_df %>% 
    distinct(region,reg_id) %>% 
    arrange(reg_id) %>% 
    pull(region)
  dimnames(z_data)[[2]] <- site_df %>% 
    distinct(wateryear,year_id) %>% 
    arrange(year_id) %>% 
    pull(wateryear)
  
  
  ## Stan list  ##
  list(
    N = nrow(site_df),
    `T` = n_distinct(site_df$year_id),
    S = n_distinct(site_df$site_id),
    R = n_distinct(site_df$reg_id),
    K = ncol(x_df),
    H = ncol(x_df_hurdle),
    L = ncol(z_data[1,,]),
    y = site_df$y,
    yr = site_df$year_id,
    st = site_df$site_id,
    rg = reg_bridge,
    x = x_df,
    x_fixed = x_fixed,
    x_raw = x_df_raw,
    x_raw_fixed = x_fixed_raw,
    x_hurdle = x_df_hurdle,
    z = z_data,
    z_raw = z_df_raw
  )
}
)

# Prepare list for exporting
names(input_list_fixed) <- apply(cb, 1, paste, collapse = "_")


# Export  ----------------------------------------------------------------------

# Formatted and filtered production data
# saveRDS(prod_final,file.path(input_dir, "fsprod_formatted.rds"))

# HPC analysis data
lapply(1:n_cb,function(i){
  file_name <- paste0(
    names(input_list_fixed)[i],
    "_input_data.rds"
  )
  saveRDS(
    input_list_fixed[[i]],
    file.path(export_fix_dir,file_name)
  )
}
)


