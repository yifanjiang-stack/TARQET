library(ggplot2)
library(dplyr)

##############################
## Hospital 2
##############################

hospital2 <- data.frame(
  tau = c(0.01,0.02,0.03,0.04,0.05,0.06,0.07,0.08,0.09,0.10,
          0.11,0.12,0.13,0.14,0.15,0.16,0.17,0.18,0.19,0.20,
          0.21,0.22,0.23,0.24,0.25,0.26,0.27,0.28,0.29,0.30),
  loss = c(0.5595519,0.5533813,0.5503227,0.5543405,0.5573636,
           0.5555427,0.5575224,0.5592376,0.5399800,0.5391260,
           0.5391704,0.5387834,0.5376596,0.5366234,0.5356236,
           0.5353224,0.5357436,0.5338902,0.5328518,0.5346020,
           0.5340402,0.5340817,0.5350708,0.5350079,0.5367904,
           0.5347995,0.5360460,0.5399569,0.5507693,0.5556035)
)

##############################
## Hospital 3
##############################

hospital3 <- data.frame(
  tau = c(0.01,0.02,0.03,0.04,0.05,0.06,0.07,0.08,0.09,0.10,
          0.11,0.12,0.13,0.14,0.15,0.16,0.17,0.18,0.19,0.20,
          0.21,0.22,0.23,0.24,0.25,0.26,0.27,0.28,0.29,0.30),
  loss = c(0.5474098,0.5287909,0.5249431,0.5259657,0.5250328,
           0.5246406,0.5364055,0.5421155,0.5457472,0.5470856,
           0.5487177,0.5584509,0.5583958,0.5578965,0.5576622,
           0.5579900,0.5561086,0.5551803,0.5533344,0.5520198,
           0.5526396,0.5539906,0.5547945,0.5536129,0.5536373,
           0.5521214,0.5521214,0.5521214,0.5521214,0.5541199)
)

##############################
## Hospital 4
##############################

hospital4 <- data.frame(
  tau = c(0.01,0.02,0.03,0.04,0.05,0.06,0.07,0.08,0.09,0.10,
          0.11,0.12,0.13,0.14,0.15,0.16,0.17,0.18,0.19,0.20,
          0.21,0.22,0.23,0.24,0.25,0.26,0.27,0.28,0.29,0.30),
  loss = c(0.5458328,0.5376781,0.5320821,0.5292983,0.5230112,
           0.5224495,0.5219459,0.5240770,0.5277572,0.5483932,
           0.5503454,0.5496207,0.5578927,0.5581896,0.5697061,
           0.5805517,0.5934754,0.7249593,0.7222126,0.7187361,
           0.7161686,0.7134833,0.7107910,0.7073190,0.7055693,
           0.7044547,0.7020344,0.7018556,0.7018556,0.7018556)
)

##############################
## Combine
##############################

hospital2$Hospital  <- "Hospital 2"
hospital3$Hospital  <- "Hospital 3"
hospital4$Hospital <- "Hospital 4"

df <- bind_rows(hospital2, hospital3, hospital4)

df$Hospital <- factor(df$Hospital,
                      levels=c("Hospital 2","Hospital 3","Hospital 4"))

##############################
## selected tau
##############################

tau_star <- data.frame(
  Hospital=c("Hospital 2","Hospital 3","Hospital 4"),
  tau_star=c(0.19,0.06,0.07)
)

df <- left_join(df, tau_star, by="Hospital")

df$selected <- abs(df$tau-df$tau_star)<1e-8

##############################
## labels
##############################

lab <- data.frame(
  Hospital=c("Hospital 2","Hospital 3","Hospital 4"),
  tau_star=c(0.19,0.06,0.07),
  label=c(
    "tau['Hospital 2']==0.19",
    "tau['Hospital 3']==0.06",
    "tau['Hospital 4']==0.07"
  )
)

##############################
## plot
##############################

ggplot(df,
       aes(x=tau,y=loss))+
  
  geom_line(size=0.7,color="black")+
  
  geom_point(size=2,color="black")+
  
  geom_vline(data=tau_star,
             aes(xintercept=tau_star),
             colour="red",
             linetype="dashed",
             linewidth=0.6)+
  
  geom_point(data=subset(df,selected),
             colour="red",
             size=2.8)+
  
  geom_text(data=lab,
            aes(x=tau_star,
                y=Inf,
                label=label),
            parse=TRUE,
            colour="red",
            vjust=1.3,
            size=4)+
  
  facet_wrap(~Hospital,
             nrow=1,
             scales="free_y")+
  
  labs(
    x=expression(tau),
    y=expression("Profiled loss "*L[k](tau))
  )+
  
  theme_bw(base_size=13)+
  theme(
    strip.background=element_rect(fill="grey90"),
    strip.text=element_text(face="bold",size=14),
    panel.grid.minor=element_blank(),
    panel.border=element_rect(colour="grey60"),
    axis.title=element_text(size=14),
    axis.text=element_text(size=12)
  )
