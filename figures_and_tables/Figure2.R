library(ggplot2)

############################################################
## Calibration data
############################################################

plot_dat <- data.frame(
  
  Hospital = rep(c("Hospital 1","Hospital 2","Hospital 3","Hospital 4"), each = 10),
  
  Outcome = rep(c("-Original charge",
                  "-log(1+charge)"),
                each = 5,
                times = 4),
  
  Bin = rep(1:5, times = 8),
  
  Empirical = c(
    
    ## ---------- Hospital 1 ----------
    0.1320,0.0831,0.0806,0.0806,0.1240,
    0.1120,0.0925,0.0930,0.0996,0.1050,
    
    ## ---------- Hospital 2 ----------
    0.1230,0.1130,0.0721,0.0697,0.1250,
    0.1010,0.1060,0.0901,0.0910,0.1110,
    
    ## ---------- Hospital 3 ----------
    0.1040,0.1020,0.1160,0.0848,0.0980,
    0.0987,0.1050,0.1070,0.0925,0.1040,
    
    ## ---------- Hospital 4 ----------
    0.1230,0.0996,0.0980,0.0798,0.2030,
    0.1070,0.0918,0.1050,0.0865,0.0855
  )
)

a<-matrix(plot_dat$Empirical,5,8)
colMeans(abs(a-0.1))

plot_dat$Hospital <- factor(
  plot_dat$Hospital,
  levels = c("Hospital 1", "Hospital 2", "Hospital 3", "Hospital 4")
)
plot_dat$Outcome <- factor(
  plot_dat$Outcome,
  levels = c("-Original charge", "-log(1+charge)")
)



############################################################
## Plot
############################################################

ggplot(plot_dat,
       aes(x = Bin,
           y = Empirical,
           color = Outcome,
           linetype = Outcome,
           group = Outcome)) +
  
  geom_line(linewidth = 1.2) +
  
  geom_hline(
    yintercept = 0.10,
    linetype = "dotted",
    color = "grey50",
    linewidth = 0.8
  )+
  
  facet_wrap(~Hospital,
             nrow = 2,
             ncol = 2,scales = "free_y") +
  
  scale_x_continuous(
    breaks = 1:5,
    labels = paste0("Bin ",1:5)
  ) +
  
  
  scale_color_manual(
    values = c(
      "-Original charge" = "#D55E00",
      "-log(1+charge)" = "#0072B2"
    )
  ) +
  
  scale_linetype_manual(
    values = c(
      "-Original charge" = "dashed",
      "-log(1+charge)" = "solid"
    )
  ) +
  
  labs(
    x = "Fitted conditional quantile",
    y = "Empirical coverage probability",
    color = "",
    linetype = ""
  ) +
  
  theme_bw(base_size = 11) +
  
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    
    strip.background = element_rect(fill = "gray"),
    strip.text = element_text(face = "bold", size = 14),
    
    panel.grid.minor = element_blank(),
    
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  ) 



