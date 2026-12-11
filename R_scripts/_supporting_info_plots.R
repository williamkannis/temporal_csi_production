# ==============================================================================
#  Model output plots - supporting information
# ==============================================================================

# Creates the following plots:

#   * Figure SX   — Hurdle coefficient plot
#   * Figure SX   — Full hyperparameter coefficient plot
#   * Figure SX-X — Predicted coefficient at min/max annual predictor plot
#   * Figure SX-X — Region-year theta plots
#   * Figure SX   — Predicted response at annual predictor plot


# House Keeping  ===============================================================
rm(list = ls())

# Packages
library(dplyr)
library(stringr)
library(ggplot2)
library(cowplot)

# Directories
out_dir <- "outputs"
plot_dir <- "figures/supporting_info"
sp_dir <- "figures/species_plots"

# Data
out_list <- readRDS(file.path(out_dir,"model_output_summaries.rds"))
hurdle_df <- out_list$coef_hurdle
coef_df <- out_list$coef_gamma
predictions_theta <- out_list$predictions_theta
theta <- out_list$coef_theta
pred_annual <- out_list$predictions_annual_response


# Plot settings  ===============================================================

# Species colors
sp <- c(
  "all",
  "FUNCHR",
  "GAMHOL",
  "HETFOR",
  "JORFLO",
  "LUCGOO",
  "POELAT"
)
gg_color_hue <- function(n) {
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}
sp_colors <- c("black",gg_color_hue(6))
names(sp_colors) <- sp

# Region colors
rg_colors <- c(
  "TSL" = "#FFD700",
  "SRS" = "#1ABC9C",
  "WCA" = "#1B4F72"
  )


# Hurdle plots  ================================================================

pd <- position_dodge(width = .8)
h_responses <- c("ptob","interval_mean_wt")

hurdle_plot_list <- lapply(h_responses, function(r) {
  
  # Prepare data for plots
  plot_df <- hurdle_df %>% 
    filter(
      response == r,
      !x_var %in% c("int")
    ) %>% 
    mutate(
      x_var = factor(
        x_var,
        levels= rev(
          c(
            "depth",
            "plt_cov_int",
            "peri_vol_int",
            "dsldd_int"
          )
        )
      ),
      species = forcats::fct_rev(species),

      # dodge_group = interaction(
      #   species,
      #   z_var,
      #   sep = "_",
      #   lex.order = TRUE
      # )
    ) %>% 
    filter(x_var != "int")
  
  # Create plot 
  plot <- ggplot(
    data=plot_df, 
    aes(
      y=x_var,
      x=median,
      color = species,
      fill = species,
      alpha = overlap0,
      # group = dodge_group,
      # shape = z_var,
      linewidth = species,
      size = species
    )
  ) +
    geom_vline(xintercept = 0, color = "red",linewidth =2) + 
    
    # global 95CI
    geom_errorbarh(
      aes(
        xmin = lwr, 
        xmax = upr
      ),
      height =0,
      position = pd,
      # linewidth = 2,
    )+
    
    # Global coef median
    geom_point(
      position = pd,
      # size = 5
    )+ 
    
    # Set custom plotting parameters
    scale_alpha_manual(
      values = c(`TRUE` = 0.3, `FALSE` = 1),
      guide = "none"
    ) +
    scale_linewidth_manual(
      values = rev(c(3,rep(2,6)))
    )+
    scale_size_manual(
      values = rev(c(8,rep(5,6)))
    )+
    scale_color_manual(values =sp_colors)+
    scale_fill_manual(values =sp_colors)+
    
    # Theme and display settings
    xlab("")+
    theme(legend.position="none")+
    theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      plot.border  = element_blank(),
      axis.line.x = element_line(color = "black", linewidth = 2),
      panel.background = element_rect(fill = "transparent", color = NA),
      plot.background  = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(size = 18)
    )
})

# Arrange plots into one
hurdle_plot <- plot_grid(
  plotlist = hurdle_plot_list,
  ncol = 2,
  nrow = 1,
  align = "hv",
  axis = "none",
  byrow = TRUE
)

# Export
ggsave(
  file.path(
    plot_dir,
    "hurdle_coef",
    "_hurdle_coef_plot.png"
  ),
  hurdle_plot,
  dpi = 600,
  height = 16,
  width = 8
)



# Full coefficients  ===========================================================

pd <- position_dodge(width = .8)
responses <- c(
  "ptob","interval_mean_wt","interval_density",
  "interval_biomass_mean","production_mean"
)


coef_plot_list <- lapply(responses, function(r) {
  
  # Prepare data for plots
  plot_df <- coef_df %>% 
    filter(
      response == r,
      !x_var %in% c("int","dsldd_int")
      ) %>% 
    mutate(
      x_var = factor(
        x_var,
        levels= rev(
          c(
            "depth",
            "plt_cov_int",
            "peri_vol_int"
          )
        )
      ),
      species = forcats::fct_rev(species),
      z_var = factor(
        z_var,
        levels = rev(c("int","wet_sum_365day", "pisc_index"))
      ),
      dodge_group = interaction(
        species,
        z_var,
        sep = "_",
        lex.order = TRUE
      )
    ) %>% 
    filter(x_var != "int")
  
  # Create plot 
  plot <- ggplot(
    data=plot_df, 
    aes(
      y=x_var,
      x=median,
      color = species,
      fill = species,
      alpha = overlap0,
      group = dodge_group,
      shape = z_var,
      linewidth = species,
      size = species
    )
  ) +
    geom_vline(xintercept = 0, color = "red",linewidth =2) + 
    
    # global 95CI
    geom_errorbarh(
      aes(
        xmin = lwr, 
        xmax = upr
      ),
      height =0,
      position = pd,
      # linewidth = 2,
    )+
    
    # Global coef median
    geom_point(
      position = pd,
      # size = 5
    )+ 
    
    # Set custom plotting parameters
    scale_alpha_manual(
      values = c(`TRUE` = 0.3, `FALSE` = 1),
      guide = "none"
    ) +
    scale_linewidth_manual(
      values = rev(c(3,rep(2,6)))
    )+
    scale_shape_manual(
      values = c(18,25,16) 
    )+
    scale_size_manual(
      values = rev(c(8,rep(5,6)))
    )+
    scale_color_manual(values =sp_colors)+
    scale_fill_manual(values =sp_colors)+
    
    # Theme and display settings
    xlab("")+
    theme(legend.position="none")+
    theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      plot.border  = element_blank(),
      axis.line.x = element_line(color = "black", linewidth = 2),
      panel.background = element_rect(fill = "transparent", color = NA),
      plot.background  = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(size = 18)
    )
 })

# Arrange plots into one
coef_plot <- plot_grid(
    plotlist = coef_plot_list,
    ncol = 5,
    nrow = 1,
    align = "hv",
    axis = "none",
    byrow = TRUE
  )

# Export
ggsave(
  file.path(
    plot_dir,
    "full_coef",
    "_full_coef_plot.png"
  ),
  coef_plot,
  dpi = 600,
  height = 16,
  width = 20
)


# Full min and max plot  =======================================================

# Prepare min max data
minmax_slopes <-predictions_theta %>% 
  group_by(
    response,
    species,
    x_var,
    z_var
  ) %>% 
  mutate(
    overlap0 = case_when(
      pred_up*pred_lo > 0 ~ F,
      T ~T
    )
  ) %>% 
  ungroup() %>% 
  filter(
    !is.na(z_cat),
    x_var != "int"
  ) 

# Plot for each z_var and response
z_vars <- c("wet_sum_365day","pisc_index")
minmax_cb <- expand.grid(
  "response" =responses,
  z = z_vars
  )

minmax_plot_list <- lapply(1:nrow(minmax_cb), function(i) {
  
  # Prepare data for plots
  plot_df <- minmax_slopes %>% 
    filter(
      response == minmax_cb[i,"response"],
      z_var == minmax_cb[i,"z"],
      !x_var %in% c("int","dsldd_int"),
    ) %>% 
    mutate(
      x_var = factor(
        x_var,
        levels= rev(
          c(
            "depth",
            "plt_cov_int",
            "peri_vol_int"
          )
        )
      ),
      species = forcats::fct_rev(species),
      z_cat = factor(
        z_cat,
        levels = rev(c("min","max"))
      ),
      dodge_group = interaction(
        species,
        z_cat,
        sep = "_",
        lex.order = TRUE
      )
    ) 
  
  # Create plot 
  plot <- ggplot(
    data=plot_df, 
    aes(
      y=x_var,
      x=pred_md,
      color = species,
      fill = species,
      alpha = overlap0,
      group = dodge_group,
      shape = z_cat,
      linewidth = species,
      size = species
    )
  ) +
    geom_vline(xintercept = 0, color = "red",linewidth =2) + 
    
    # global 95CI
    geom_errorbarh(
      aes(
        xmin = pred_lo, 
        xmax = pred_up
      ),
      height =0,
      position = pd,
      # linewidth = 2,
    )+
    
    # Global coef median
    geom_point(
      position = pd,
      # size = 5
    )+ 
    
    # Set custom plotting parameters
    scale_alpha_manual(
      values = c(`TRUE` = 0.3, `FALSE` = 1),
      guide = "none"
    ) +
    scale_linewidth_manual(
      values = rev(c(3,rep(2,6)))
    )+
    scale_shape_manual(
      values = c("min" = 15,"max" = 17) 
    )+
    scale_size_manual(
      values = rev(c(8,rep(5,6)))
    )+
    scale_color_manual(values =sp_colors)+
    
    # Theme and display settings
    xlab("")+
    theme(legend.position="none")+
    theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      plot.border  = element_blank(),
      axis.line.x = element_line(color = "black", linewidth = 2),
      panel.background = element_rect(fill = "transparent", color = NA),
      plot.background  = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(size = 18)
    )
  
})
names(minmax_plot_list) <- paste(minmax_cb$response,minmax_cb$z) 

# Export a separate plot for each z - UPDATE TO CREATE SEPERATE FOLDERS
lapply(z_vars, function(z){
  
  plot_list <- minmax_plot_list[word(names(minmax_plot_list),2) == z]
  minmax_plot <- cowplot::plot_grid(
    plotlist = plot_list,
    ncol = 5,
    nrow = 1,
    align = "hv",
    axis = "none",
    byrow = TRUE
  )
  
  plot_name <- paste0("_minmax_coef_plot_",z,".png")
  ggsave(
    file.path(
      plot_dir,
      "minmax_coef",
      plot_name
    ),
    minmax_plot,
    dpi = 600,
    height = 16,
    width = 20
  )
  
})


# Theta plots  =================================================================


# Annual theta plot  -----------------------------------------------------------

# Plot settings
pd <- position_dodge(width = 0.7)
x_names <- c(
  "depth" = "Depth",
  "plt_cov_int" = "Plant cover",
  "peri_vol_int" = "Floating mat"
  
)

# Create plots for each xvar, species, and response
theta_cb <- theta %>% distinct(species,response,x_var)
theta_plot_list <- lapply(1:nrow(theta_cb),function(i){
  
  # Subset data
  s <- theta_cb[i,"species"]
  r <- theta_cb[i,"response"]
  x <- theta_cb[i,"x_var"]
  
  plot_df <- theta %>% 
    filter(
      species == s,
      response == r,
      x_var == x
    ) %>% 
    mutate(
      region = factor(region,levels=c("WCA","SRS","TSL")),
      wateryear = factor(wateryear)
    )

  
  # Create different label and middle psotion for intercept
  if (x != "int"){
    x_lab <- paste0(x_names[x], " effects")
    line_pos <- 0
  } else {
    x_lab <- "Intercept"
    
    line_pos <-coef_df %>% 
      filter(
        species == s,
        response == r,
        x_var == x,
        z_var == "int"
      ) %>% 
      pull(median)
    
    plot_df <- plot_df %>% 
      mutate(overlap0 = case_when(
        lwr <= line_pos & upr >= line_pos ~ T,
        T~F
      )
      )
  }
  
  # Create plot
  ggplot(
    plot_df, 
    aes(
      y = wateryear, 
      x = median, 
      color = region,
      alpha = overlap0,
      group = region
    )
  ) +
    geom_vline(xintercept = line_pos, color = "red") +
    
    # Effect and 95 CI
    geom_point(position = pd) +
    geom_errorbar(
      aes(xmin = lwr, xmax = upr), 
      position = pd, 
      width = 0.2
    )+
    
    # Set custom plotting parameters
    scale_color_manual(values = rg_colors)+
    scale_alpha_manual(
      values = c(`TRUE` = 0.3, `FALSE` = 1),
      guide = "none"
    ) +
    
    # Theme and display settings
    ylab("Year")+
    xlab(x_lab)+
    theme_classic()+
    theme(
      legend.position="none",
      # axis.text.x = element_text(size = 18),
      panel.border =  element_rect(
        color = "black", fill = NA, size = 2
        ),
    )
})
names(theta_plot_list) <- paste(
  theta_cb$species,
  theta_cb$response,
  theta_cb$x_var
  )


# CSI theta plots  -------------------------------------------------------------
theta_csi_cb <- predictions_theta %>% 
  distinct(species,response,z_var,x_var)

theta_csi_plot_list <- lapply(1:nrow(theta_csi_cb), function(i){
  
  # Extract predictions for selected variable combination
  selection <- theta_csi_cb[i,]
  pred_df <- predictions_theta %>% 
    semi_join(
      selection,
      by = join_by(response, species, x_var, z_var)
    )
  
  # Extract actual theta
  act_df <- theta %>% 
    semi_join(
      selection,
      by = join_by(response, species, x_var)
    )
  
  # Assign z data based on predictor
  act_df$z <- act_df[[selection$z_var]]
  
  # x axis name
  if(selection$z_var == "wet_sum_365day") x_name <- "Hydroperiods (days)"
  if(selection$z_var == "pisc_index") x_name <- "Predator abundance (CPUE)"
  
  # Create different y label and middle position for intercept
  if (selection$x_var != "int"){
    y_name <- paste0(x_names[selection$x_var], " effects")
    line_pos <- 0
  } else {
    y_name <- "Intercept"
    
    line_pos <-coef_df %>% 
      semi_join(
        selection,
        by = join_by(response, species, x_var)
      ) %>% 
      filter(z_var == "int") %>% 
      pull(median)
    
    act_df <- act_df %>% 
      mutate(overlap0 = case_when(
        lwr <= line_pos & upr >= line_pos ~ T,
        T~F
      )
      )
  }
  
  #### Create plots  ###
  g_plot <- ggplot(
    data=pred_df,
    aes(
      x = z_raw_range,
      y = pred_md
    )
  )+
    geom_abline(
      slope = 0,
      intercept = line_pos, 
      color = "black",
      linewidth = 1.5,
      linetype = "dotted"
    )+
    geom_smooth(color="black")+
    geom_ribbon(
      aes(ymin = pred_lo,ymax =pred_up),
      alpha=0.2,
      fill = "grey"
    )+
    geom_point(
      data=act_df,
      aes(
        x=z,
        y=median, 
        alpha = overlap0,
        color = median > line_pos
        # color = median
      ),
      # size = 2.5
    )+
    geom_errorbar(
      data=act_df,
      aes(
        x=z,
        ymin =lwr,
        ymax = upr,
        alpha = overlap0,
        color = median > line_pos
        # color = median
      ),
      # linewidth = 1,
      inherit.aes = FALSE
    )+
    scale_alpha_manual(
      values = c(`TRUE` = 0.3, `FALSE` = 1),
      guide = "none"
    ) +
    # scale_color_gradient(low = "red", high = "blue")+
    # scale_color_manual(values = c("black","grey"))+
    # scale_color_gradient2(
    #   low = "blue",       # Color for negative values
    #   # mid = "white",      # Color for zero
    #   high = "red",       # Color for positive values
    #   midpoint = 0        # Forces white to sit exactly at 0
    # )+
    scale_color_manual(
      values = c("TRUE" = "blue", "FALSE" = "red")
    ) +
    ylab(y_name)+
    xlab(x_name)+
    theme_classic()+
    theme(
      # axis.title.x = element_text(size = 18),
      # axis.title.y = element_text(size = 18),
      # axis.text.x = element_text(size = 18),  
      # axis.text.y = element_text(size = 18),
      legend.position = "none",
      panel.border =  element_rect(color = "black", fill = NA, size = 2),
      plot.margin = margin(r = 20, unit = "pt")
    )
  # print(g_plot)
  g_plot
  
  
})
names(theta_csi_plot_list) <- paste(
  theta_csi_cb$species,
  theta_csi_cb$response,
  theta_csi_cb$x_var,
  theta_csi_cb$z_var
)


# Combine plots  ---------------------------------------------------------------

# Extract legend
legend_region <- get_legend(
  theta_plot_list[[1]]+
    labs(color = "Region")+
    theme(legend.position = "bottom"),
  legend = "bottom"
)

# Combine region-year and csi plots
combined_theta_list <- lapply(names(theta_plot_list), function(x){
  
  theta_plot <- theta_plot_list[[x]]
  csi_plots <- theta_csi_plot_list[grep(x,names(theta_csi_plot_list))]
  
  csi_grid <- plot_grid(
      plotlist = csi_plots,
      ncol = 1,
      nrow = 2,
      align = "v",
      axis = "none",
      byrow = TRUE
    )
  
  plot_grid(
    theta_plot,csi_grid,
    ncol = 2,
    nrow = 1,
    # align = "v",
    axis = "none",
    byrow = TRUE,
    rel_widths = c(1, 1.5)
  )
  
  
})
names(combined_theta_list) <- names(theta_plot_list)

# Combine plots within species-reponses and export
sp_cmb <- expand.grid(sp=sp,response=responses)
lapply(1:nrow(sp_cmb), function(i){
  
  s <- sp_cmb[i,"sp"]
  r <- sp_cmb[i,"response"]
  
  # Extract plots
  plot_idx <-  grepl(paste(s,r),names(combined_theta_list))
  plot_list <- combined_theta_list[plot_idx]
  if(length(plot_list) > 4) {
    stop("more than 4 plots extracted")
  }
  if(length(plot_list) < 4) {
    stop("less than 4 plots extracted")
  }
  
  # Combine plots and legend
  plot <- plot_grid(
    plot_grid(
      plotlist = plot_list,
      ncol = 2,
      nrow = 2,
      # align = "hv",
      axis = "none",
      byrow = TRUE,
      labels = c("(a)","(b)","(c)","(d)"),
      # label_x = -0.02, 
      hjust = 0,       
      scale = 0.97
    ),
    legend_region,
    ncol = 1,
    nrow=2,
    rel_heights = c(1,.05)
    )
  
  # Seperate community and species-specifc directories
  if(s == "all") {
    dir_slc <- plot_dir
  } else {
    dir_slc <- sp_dir
  }
  
  # Export
  plot_name <- paste0("_theta_plot_",s,"_",r,".png")
  ggsave(
    file.path(
      dir_slc,
      "theta_plot",  # UPDATE TO /figure_sxx-xx
      plot_name
    ),
    plot,
    bg = "white",
    dpi = 600,
    height = 8,
    width = 16
  )
})


# Annual prediction CSI plots  =================================================


# Find only significant CSI's
sig_df <- coef_df %>% 
  filter(
    z_var != "int",
    x_var != "int",
    !overlap0
  ) %>% 
  mutate(sig = T) %>% 
  distinct(
    species,
    response,
    x_var,
    z_var,
    sig
  )

# Extract drivers with at least one credible CSI
# Remove non-significance CSIs
csi_pred_annual_df <- pred_annual %>% 
  semi_join(
    sig_df,
    by = join_by(species, response, x_var, z_var)
  ) %>% 
  filter(x_cat != "mean")


# Extract drivers without credible CSIs
mean_pred_annual_df <- pred_annual %>%
  
  # Change one set of mean parameters (doesn't matter which, both are equal)
  # to intercept. These will be used in absence of sig CSI
  filter(
    x_var == "depth",
    x_cat == "mean"
  ) %>%
  mutate(x_var = "int") %>%
  
  # Remove significant CSI
  anti_join(
    sig_df,
    by = join_by(species, response, z_var)
  )

# Combine general and CSI effects
pred_df <- mean_pred_annual_df %>%
  bind_rows(csi_pred_annual_df)

# All combination of species, plots, and drivers to plot
response_annual_cb <- pred_df %>% 
  group_by(species, response, z_var) %>% 
  distinct(species, response, z_var)

# Set min and max y value for each species and resonse
response_minmax <- pred_df %>% 
  group_by(species, response) %>% 
  summarise(
    y_max = max(pred_md, pred_lo, pred_up)*1.01,
    y_min = min(pred_md, pred_lo, pred_up)*1.01
  )

# axis names
y_names <- c(
  "ptob" = "Log P:B",
  "interval_mean_wt" = "Log body size",
  "interval_density" = "Log density",
  "interval_biomass_mean" = "Log biomass",
  "production_mean" = "Log production"
)
z_names <- c(
  "wet_sum_365day" = "Annual hydroperiod (days)",
  "pisc_index" = "Annual predator abundance (CPUE)"
)


pred_plots <- lapply(1:nrow(response_annual_cb), function(i){
  
  # Model details
  selection <- response_annual_cb[i,]
  response <- selection$response
  z_v <- selection$z_var
  
  # Extract response prediction for selected driver
  plot_df <- pred_df %>% 
    semi_join(
      selection,
      by = join_by(species,response,z_var)
    )  %>% 
    
    # Create grouping variable based on x variable and range
    mutate(
      group_idx = paste(x_cat,x_var,sep="_")
    )
  
  # Extract min and max y values
  minmax_select <- response_minmax %>% 
    semi_join(
      selection,
      by = join_by(species,response)
    ) 
  y_min <- floor(minmax_select$y_min)
  y_max <- ceiling(minmax_select$y_max)
  
  
  # Set colors based on z_range and var
  z_colors <- c(
    "mean_int" = "black",
    "min_depth" = "#FFD700",
    "max_depth" = "#1B4F72",
    "max_plt_cov_int"    = "#CC79A7",
    "min_plt_cov_int"   = "#009E73",
    "max_peri_vol_int"    = "#D55E00",
    "min_peri_vol_int"   = "#56B4E9"
  )
  
  # Labels 
  x_lab <- z_names[z_v]
  y_lab <- y_names[response]
  
  # Plotting
  plot <- ggplot(
    plot_df,
    aes(
      x = z_raw_range,
      y = pred_md,
      colour = group_idx,
      fill = group_idx,
      group = group_idx
    ),
  ) +
    
    # Predictions and credible intervals
    geom_smooth()+
    geom_ribbon(
      aes(
        ymin = pred_lo,
        ymax = pred_up
      ),
      alpha=0.2,
      colour = NA
    )+
    
    # Axes and other formatting
    ylim(y_min,y_max) +
    ylab("")+
    xlab("")+
    scale_color_manual(values = z_colors) +
    scale_fill_manual(values = z_colors) +
    theme_classic()+
    theme(
      legend.position = "none",
      panel.border =  element_rect(color = "black", fill = NA, size = 1),
      # axis.title.y = element_blank(),
      plot.margin = margin(5, 18, 0, 0)
    )
  
  # Reduce the number of breaks for dsd and peri
  # if(response %in% c("ptob", "interval_mean_wt")){
  #   plot <- plot + scale_y_continuous(
  #     breaks = function(x) seq(min(x), max(x), length.out = 3)
  #     )
  # }
  
  # Remove labels for plots that will be inside grid
  if(z_v == "wet_sum_365day"){
    plot <- plot + 
      ylab(y_lab)+
      theme(
        axis.text.y = element_text(size = 18),
        axis.title.y = element_text(angle = 90,size = 18)
      )
  } else {
    plot <- plot + theme(axis.text.y  = element_text(size = 0))
  }
  if(response == "production_mean"){
    plot <- plot + 
      xlab(x_lab)+
      theme(
        axis.text.x = element_text(size = 18),
        axis.title.x = element_text(size = 18),
      )
  } else{
    plot <- plot + 
      xlab("") +
      theme(
        axis.text.x  = element_text(size = 0),
        axis.title.x = element_text(size = 0),
      )
  }
  plot
})
names(pred_plots) <- paste(
  response_annual_cb$species,
  response_annual_cb$response,
  response_annual_cb$z_var
)

# Extract legend
legend_df <-rbind(
  data.frame(
    Coefficent = "Global",
    y = 1:5,
    x = 1:5
    ),
  data.frame(
    Coefficent = "Min depth",
    y = 1:5,
    x = 1:5
  ),
  data.frame(
    Coefficent = "Max depth",
    y = 1:5,
    x = 1:5
  ),
  data.frame(
    Coefficent = "Min plant cover",
    y = 1:5,
    x = 1:5
  ),
  data.frame(
    Coefficent = "Max plant cover",
    y = 1:5,
    x = 1:5
  ),
  data.frame(
    Coefficent = "Min floating mat",
    y = 1:5,
    x = 1:5
  ),
  data.frame(
    Coefficent = "Max floating mat",
    y = 1:5,
    x = 1:5
  )
)
legend_df$Coefficent <- factor(
  legend_df$Coefficent,
  levels = unique(legend_df$Coefficent))

legend_colors <-  c(
  "Global" = "black",
  "Min depth" = "#FFD700",
  "Max depth" = "#1B4F72",
  "Max plant cover"    = "#CC79A7",
  "Min plant cover"   = "#009E73",
  "Max floating mat"    = "#D55E00",
  "Min floating mat"   = "#56B4E9"
)

pred_legend <- get_legend(
  ggplot(
    legend_df,
    aes(y=y,x=x,color = Coefficent, fill = Coefficent))+
    geom_smooth()+
    theme_classic()+
    scale_color_manual(values = legend_colors) +
    scale_fill_manual(values = legend_colors) +
    theme(legend.position = "bottom")+
    guides(color = guide_legend(nrow = 1)),
  "bottom"
)


# Make into grid for each species
# ordering for grid
pred_order <- tidyr::crossing(
  resp = forcats::fct_inorder(
    c(
      "ptob",
      "interval_mean_wt",
      "interval_density",
      "interval_biomass_mean",
      "production_mean"
      
    )
  )
  ,
  pred = forcats::fct_inorder(
    c(
      "wet_sum_365day",
      "pisc_index"
    )
  )
) %>% 
  tidyr::unite("combined", resp, pred, sep = " ") |>
  pull(combined)


# Export plots for each species
lapply(sp,function(s) {
  
  # Extract species of interest
  name_list <- names(pred_plots)[word(names(pred_plots),1) == s]
  plot_list <- pred_plots[name_list]
  
  # Create plot order
  names(plot_list) <- word(names(plot_list),start=2, end =3)
  plot_list <- plot_list[pred_order]
  
  # Plot
  plot <- cowplot::plot_grid(
    plotlist = plot_list,
    ncol = 2,
    nrow = 5,
    # nrow = 4,
    align = "hv",
    axis = "none",
    byrow = T
  )
  
  # Export species-specific plots into separate directory with a simple legend.
  # Create legend for community in illustrator
  if(s == "all") {
    slc_dir <- plot_dir
  } else {
    slc_dir <- sp_dir
    plot <- cowplot::plot_grid(
      plotlist = list(plot,pred_legend),
      ncol = 1,
      nrow = 2,
      axis = "none",
      byrow = T,
      rel_heights = c(1,.05)
    )
  }
  
  # Export
  plot_name <- paste0("_annual_response_pred_",s,".png")
  ggsave(
    filename = file.path(
      slc_dir,
      "annual_response_prediction",
      plot_name
    ),
    plot = plot,
    width = 12,
    height = 10,
    dpi = 600,
    bg = "white"
  )
  
})
