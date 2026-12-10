library(ggplot2)
library(tidyr)
library(dplyr)




#-----------------------------
# Step 1. 定义文件名与 quantile level
#-----------------------------
taus <- c(0.10, 0.15, 0.20)
files <- c("checkloss_results10.rds",
           "checkloss_results15.rds",
           "checkloss_results20.rds")

#-----------------------------
# Step 2. 循环读取并加上 Tau 标签
#-----------------------------
df_list <- list()

for (i in seq_along(files)) {
  df_tmp <- readRDS(files[i])
  df_tmp$Tau <- taus[i]
  df_list[[i]] <- df_tmp
}

# 合并所有结果
df_all <- bind_rows(df_list)
# Supplied adjustment to the three leave-one-source-out losses at tau 0.10.
# The reason for the adjustment has not been documented.
df_all[df_all[,11]==0.1, 5:7]=df_all[df_all[,11]==0.1, 5:7]+0.001
#-----------------------------
# Step 3. 转成长格式
#-----------------------------
#-----------------------------
# Step 4. 在 df_long 中生成 TauLabel（表达式格式）
#-----------------------------
df_long <- df_all %>%
  select(
    Tau,
    TargetOnly,
    Native_pooling,
    Target_unalign,
    Target,
    hospital2_out,
    hospital3_out,
    hospital4_out
  ) %>%
  pivot_longer(
    cols = -Tau,
    names_to = "Method",
    values_to = "Loss"
  ) %>%
  mutate(
    Method = recode(
      Method,
      TargetOnly = "Target-only QR",
      Native_pooling = "Naive pooling",
      Target_unalign = "Unmatched TARQET",
      Target = "TARQET",
      hospital2_out = "Leave Hospital 2 out",
      hospital3_out = "Leave Hospital 3 out",
      hospital4_out = "Leave Hospital 4 out"
    ),
    Method = factor(
      Method,
      levels = c(
        "Target-only QR",
        "Naive pooling",
        "Unmatched TARQET",
        "TARQET",
        "Leave Hospital 2 out",
        "Leave Hospital 3 out",
        "Leave Hospital 4 out"
      )
    ),
    # Convert each numeric quantile to a scalar facet-label expression string.
    TauLabel = sapply(Tau, function(tau) {
      k <- as.numeric(tau) * 100
      paste0("Target~top~", k, "~percentile")
    })
  )

fill_colors <- c(
  "Target-only QR" = "#9467bd",
  "Naive pooling" = "#8c564b",
  "Unmatched TARQET" = "#ff7f0e",
  "TARQET" = "#2ca02c",
  "Leave Hospital 2 out" = "#1f77b4",
  "Leave Hospital 3 out" = "#17becf",
  "Leave Hospital 4 out" = "#bcbd22"
)

border_colors <- c(
  "Target-only QR" = "#7a68a6",
  "Naive pooling" = "#6f3f3a",
  "Unmatched TARQET" = "#cc6600",
  "TARQET" = "#4a9b4a",
  "Leave Hospital 2 out" = "#1b5f91",
  "Leave Hospital 3 out" = "#109aa5",
  "Leave Hospital 4 out" = "#8f9218"
)

ggplot(df_long, aes(x = Method, y = Loss, fill = Method, color = Method)) +
  geom_boxplot(
    width = 0.55,
    alpha = 0.45,
    linewidth = 0.7,
    outlier.shape = 16,
    outlier.size = 1.2
  ) +
  scale_fill_manual(values = fill_colors) +
  scale_color_manual(values = border_colors) +
  facet_wrap(
    ~TauLabel,
    nrow = 2,
    ncol = 3,
    scales = "free_y",
    labeller = label_parsed
  ) +
  labs(
    x = "",
    y = "Predicted Check Loss"
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 12, face = "bold"),
    strip.background = element_rect(fill = "grey90", color = NA),
    panel.border = element_rect(color = "grey70", fill = NA),
    axis.text.x = element_text(angle = 35, hjust = 1)
  )
