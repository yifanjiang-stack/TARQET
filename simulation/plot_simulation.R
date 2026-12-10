
library(ggplot2)
library(dplyr, warn.conflicts = FALSE)
library(tidyr)

setwd(getOption("tarqet.results_dir", "../results"))
# Aggregate replication rows. Returns a tibble, one row per grouping combination, with group
#   labels and averaged L1, L2, CheckTest, Predicloss metrics as calculated below.
# df: replicate-level data frame with grouping columns setting, x_axis, method, error_type,
#   source_number, tau0 and L1, L2, CheckTest, Predicloss
summarize_avg_home_errors <- function(df) {
  # averages across replications for each x point and method
  agg <- df |>
    dplyr::group_by(setting,  x_axis, method, error_type, source_number, tau0) |>
    dplyr::summarise(
      avg_L1 = mean(L1),
      avg_L2 = mean(L2/(10^(1/2))),
      avg_CheckTest = mean(CheckTest/(10^(1/4))),
      avg_Predicloss= mean(Predicloss),
      .groups = "drop"
    ) |>
    dplyr::arrange(setting, x_axis, method)
  print(agg)
  invisible(agg)
}

res_homog<-readRDS(file = "res_homog_sd_grid.rds")
avg_homog  <- summarize_avg_home_errors(res_homog)


#### 固定颜色和样式
method_colors <- c(
  "Oracle-TARQET" = "#1f77b4",
  "Target-only"   = "#9467bd",
  "TARQET"        = "#2ca02c",
  "Unmatched-TARQET" = "#ff7f0e"
)

method_linetypes <- c(
  "Oracle-TARQET" = "dotdash",
  "Target-only"   = "dashed",
  "TARQET"        = "solid",
  "Unmatched-TARQET" = "dotted"
)

method_shapes <- c(
  "Oracle-TARQET" = 17,
  "Target-only"   = 15,
  "TARQET"        = 16,
  "Unmatched-TARQET" = 18
)

# ---- 把数据中所有 TransQR 换成 TARQET ----
avg_homog <- avg_homog %>%
  mutate(method = gsub("TransQR", "TARQET", method))

# ---- 把 MSE 和 Predict Loss 合并成长表 ----
df_plot <- avg_homog %>%
  dplyr::select(error_type, x_axis, method, avg_L2, avg_CheckTest) %>%
  pivot_longer(
    cols = c(avg_L2, avg_CheckTest),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(metric = recode(
    metric,
    "avg_L2" = "MSE",
    "avg_CheckTest" = "Predict Loss"
  ))



method_labels <- c(
  "Oracle-TARQET" = "True-Alignment TARQET",
  "Target-only" = "Target-only",
  "TARQET" = "TARQET",
  "Unmatched-TARQET" = "Unmatched-TARQET"
)

p1 <- ggplot(
  df_plot,
  aes(
    x = x_axis,
    y = value,
    color = method,
    shape = method,
    linetype = method
  )
) +
  geom_point(size = 2.5) +
  geom_line(aes(group = method), linewidth = 0.9) +
  facet_grid(metric ~ error_type, scales = "free_y") +
  scale_color_manual(
    values = method_colors,
    labels = method_labels
  ) +
  scale_linetype_manual(
    values = method_linetypes,
    labels = method_labels
  ) +
  scale_shape_manual(
    values = method_shapes,
    labels = method_labels
  ) +
  labs(
    x = expression(sigma[S]),
    y = NULL,
    color = "Method",
    shape = "Method",
    linetype = "Method"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    strip.background = element_rect(fill = "gray90", color = NA),
    strip.text = element_text(face = "bold", size = 12),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p1


####



res_homog_M<-readRDS(file = "res_homog_M.rds")
avg_homog_M  <- summarize_avg_home_errors(res_homog_M)

# ---- 把数据中所有 TransQR 换成 TARQET ----
avg_homog_M <- avg_homog_M %>%
  mutate(method = gsub("TransQR", "TARQET", method))



# ---- 把 MSE 和 Predict Loss 合并成长表 ----
df_plot <- avg_homog_M %>%
  dplyr::select(error_type, source_number, method, avg_L2, avg_CheckTest) %>%
  pivot_longer(cols = c(avg_L2, avg_CheckTest),
               names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric,
                         "avg_L2" = "MSE",
                         "avg_CheckTest" = "Predict Loss"))

# ---- 绘图 ----
p2<-ggplot(df_plot, aes(x = factor(source_number), y = value,
                    color = method, shape = method, linetype = method)) +
  geom_point(size = 2.5) +
  geom_line(aes(group = method), linewidth = 0.9) +
  facet_grid(metric ~ error_type, scales = "free_y") +  # 一行是MSE, 一行是Predict Loss
  scale_color_manual(
    values = method_colors,
    labels = method_labels
  ) +
  scale_linetype_manual(
    values = method_linetypes,
    labels = method_labels
  ) +
  scale_shape_manual(
    values = method_shapes,
    labels = method_labels
  ) +
  labs(
    x = "Source number",
    y = NULL,
    color = "Method", shape = "Method", linetype = "Method"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    strip.background = element_rect(fill = "gray90", color = NA),
    strip.text = element_text(face = "bold", size = 12),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )
p2

