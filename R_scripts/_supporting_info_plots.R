
library(ggplot2)

theta <- out_list$coef_theta


plot_df <- theta %>% 
  filter(
    species == "all",
    response == "production_mean",
    x_var == "plt_cov_int"
  )

pd <- position_dodge(width = 0.7)
ggplot(plot_df, aes(y = wateryear, x = median, color = region)) +
  geom_vline(xintercept = 0, color = "red") +
  geom_point(position = pd) +
  geom_errorbar(aes(xmin = lwr, xmax = upr), position = pd, width = 0.2)


# Theta plots  ----------------------------------------------------------------- 

theta_cb <- predictions_theta %>% 
  distinct(species,response,z_var,x_var)

theta_plots <- lapply(1:nrow(theta_cb), function(i){
  
  # Extract predictions for selected variable combination
  selection <- theta_cb[i,]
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
      intercept = 0, 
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
        color = median > 0
        # color = median
      ),
      size = 2.5
    )+
    geom_errorbar(
      data=act_df,
      aes(
        x=z,
        ymin =lwr,
        ymax = upr,
        alpha = overlap0,
        color = median > 0
        # color = median
      ),
      linewidth = 1,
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
    ylab("")+
    xlab(x_name)+
    theme_classic()+
    theme(
      axis.title.x = element_text(size = 18),
      axis.text.x = element_text(size = 18),  
      axis.text.y = element_text(size = 18),
      legend.position = "none",
      panel.border =  element_rect(color = "black", fill = NA, size = 1),
      plot.margin = margin(r = 20, unit = "pt")
    )
  # print(g_plot)
  g_plot
  
  
})
names(theta_plots) <- paste(
  theta_cb$species,
  theta_cb$response,
  theta_cb$z_var,
  theta_cb$x_var,
  sep = "_"
)


plotter <- function(species,response,z,x) {
  name <- paste(species,response,z,x,sep="_")
  theta_plots[[name]]
}
# plotter("LUCGOO","production_mean","wet_sum_365day","dsldd_int")
# 
# p <-list(
#   plotter("all","interval_density","wet_sum_365day","depth"),
#   plotter("all","interval_biomass_mean","wet_sum_365day","depth"),
#   plotter("all","production_mean","wet_sum_365day","depth"),
#   NULL,
#   plotter("all","interval_density","pisc_index","plt_cov_int"),
#   plotter("all","interval_biomass_mean","pisc_index","plt_cov_int"),
#   plotter("all","production_mean","pisc_index","plt_cov_int"),
#   plotter("all","ptob","wet_sum_365day","plt_cov_int")#,
#   # plotter("all","interval_density","wet_sum_365day","dsldd_int"),
#   # plotter("all","interval_biomass_mean","wet_sum_365day","dsldd_int"),
#   # plotter("all","production_mean","wet_sum_365day","dsldd_int"),
#   # plotter("all","ptob","wet_sum_365day","dsldd_int")
#   
# )
# 
# a <-cowplot::plot_grid(
#   plotlist = p,
#   ncol = 4,
#   nrow = 3,
#   align = "hv",
#   axis = "none",
#   byrow = TRUE
# )
# 
# ggsave(
#   file.path(
#     plot_dir,
#     "csi_plot",
#     "csi_plot_all.png"
#   ),
#   dpi = 600,
#   height = 8,
#   width = 16
# )
