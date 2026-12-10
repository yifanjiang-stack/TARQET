library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
setwd(getOption("tarqet.results_dir", "../results"))

# Aggregate replication rows. Returns a tibble, one row per grouping combination, with group
#   labels and averaged L1, L2, CheckTest, Predicloss metrics as calculated below.
# df: replicate-level data frame with grouping columns setting, zmis, x_axis, method,
#   error_type, source_number, tau0 and L1, L2, CheckTest, Predicloss
summarize_avg_errors <- function(df) {
  # averages across replications for each x point and method
  agg <- df |>
    dplyr::group_by(setting,zmis, x_axis, method, error_type, source_number, tau0) |>
    dplyr::summarise(
      avg_L1 = mean(L1),
      avg_L2 = mean(L2/10^(1/2)),
      avg_CheckTest = mean(CheckTest/10^(1/4)),
      avg_Predicloss=mean(Predicloss),
      .groups = "drop"
    ) |>
    dplyr::arrange(setting, x_axis, method)
  print(agg)
  invisible(agg)
}
res_hetero_M<-readRDS(file ="res_hetero_M.rds")
avg_hetero_M <- summarize_avg_errors(res_hetero_M)


res_hetero_g<-readRDS(file ="res_hetero_g.rds")
avg_hetero_g <- summarize_avg_errors(res_hetero_g)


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

method_labels <- c(
  "Oracle-TARQET" = "True-Alignment TARQET",
  "Target-only" = "Target-only",
  "TARQET" = "TARQET",
  "Unmatched-TARQET" = "Unmatched-TARQET"
)

# --------------------------------------
# 1️⃣ 第一个数据：avg_hetero_g (x = gamma0)
# --------------------------------------

# ---- 把数据中所有 TransQR 换成 TARQET ----
avg_hetero_g <- avg_hetero_g %>%
  mutate(method = gsub("TransQR", "TARQET", method))

df_g_long <- avg_hetero_g %>%
  dplyr::select(x_axis, method, avg_L2, avg_CheckTest) %>%
  pivot_longer(cols = c(avg_L2, avg_CheckTest),
               names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric,
                         "avg_L2" = "MSE",
                         "avg_CheckTest" = "Predict Loss"))

p1 <- ggplot(df_g_long, aes(x = x_axis, y = value,
                            color = method, shape = method, linetype = method)) +
  geom_point(size = 2.5) +
  geom_line(aes(group = method), linewidth = 0.9) +
  facet_wrap(~ metric, ncol = 1, scales = "free_y",
             labeller = as_labeller(c("MSE" = "MSE", "Predict Loss" = "Predict Loss"))) +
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
  labs(x = expression(gamma[0]), y = NULL, color = "Method",
       shape = "Method", linetype = "Method") +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "gray90", color = NA),
    strip.text = element_text(face = "bold", size = 12),
    axis.title = element_text(face = "bold")
  )

# --------------------------------------
# 2️⃣ 第二个数据：avg_hetero_M (x = source_number)
# --------------------------------------
# ---- 把数据中所有 TransQR 换成 TARQET ----
avg_hetero_M <- avg_hetero_M %>%
  mutate(method = gsub("TransQR", "TARQET", method))

df_M_long <- avg_hetero_M %>%
  dplyr::select(source_number, method, avg_L2, avg_CheckTest) %>%
  pivot_longer(cols = c(avg_L2, avg_CheckTest),
               names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric,
                         "avg_L2" = "MSE",
                         "avg_CheckTest" = "Predict Loss"))

p2 <- ggplot(df_M_long, aes(x = source_number, y = value,
                            color = method, shape = method, linetype = method)) +
  geom_point(size = 2.5) +
  geom_line(aes(group = method), linewidth = 0.9) +
  facet_wrap(~ metric, ncol = 1, scales = "free_y",
             labeller = as_labeller(c("MSE" = "MSE", "Predict Loss" = "Predict Loss"))) +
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
  labs(x = "Source number", y = NULL, color = "Method",
       shape = "Method", linetype = "Method") +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "gray90", color = NA),
    strip.text = element_text(face = "bold", size = 12),
    axis.title = element_text(face = "bold")
  )

# --------------------------------------
# 3️⃣ 合并两列图并共享图例
# --------------------------------------
# 右侧的图（p2）修改：facet 标签放在右边
p2_rightlabel <- p2 +
  facet_wrap(~ metric,
             ncol = 1,
             scales = "free_y",
             strip.position = "right") +  # ✅ 把标签放到右边
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "gray90", color = NA),
    strip.text.y.right = element_text(face = "bold", size = 12),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 10, 5, 5)
  )

# 左边图不带 facet 标签
p1_clean <- p1 +
  theme(
    strip.text.x = element_blank(),
    strip.text.y = element_blank(),
    strip.background = element_blank(),
    plot.margin = margin(5, 5, 5, 10)
  )

# 合并图形
combined_plot <- p1_clean + p2_rightlabel +
  plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")

combined_plot





