#### real data analysis ###
# Load required packages
library(dplyr)
library(readr)

# Set file path


# Read the dataset
source("../scripts/read_review_cohort.R", local = TRUE)
cohort1 <- read_review_cohort()


library(ggplot2)


######
# ---------- set name ----------
target_hospitals <- c("Hospital 1", "Hospital 2", "Hospital 3", "Hospital 4")

cohort_sub <- cohort1 %>%
  filter(Hospital_Name %in% target_hospitals) %>%
  mutate(
    Hospital_Name = factor(Hospital_Name, levels = c("Hospital 1", "Hospital 2", "Hospital 4","Hospital 3")),
    log_charge = included_charges_30d
  )

# Compute the 90th percentile of charges at each site.
quantiles <- cohort_sub %>%
  group_by(Hospital_Name) %>%
  summarise(q10 = quantile(log_charge, 0.9, na.rm = TRUE)) %>%
  ungroup()

# Count encounters with charges strictly above that percentile.
counts_below <- cohort_sub %>%
  inner_join(quantiles, by = "Hospital_Name") %>%
  group_by(Hospital_Name) %>%
  summarise(below_count = sum(log_charge > q10, na.rm = TRUE))

quantiles <- left_join(quantiles, counts_below, by = "Hospital_Name")

# ---------- plot ----------
p1 <- ggplot(cohort_sub, aes(x = log_charge)) +
  geom_density(fill = "skyblue", alpha = 0.4, color = "blue") +
  facet_wrap(~ Hospital_Name, ncol = 2, scales = "free_y") +
  geom_vline(data = quantiles, aes(xintercept = q10),
             linetype = "dashed", color = "red", size = 1) +
  geom_text(
    data = quantiles,
    aes(
      x = q10,
      y = Inf,
      label = paste0(">90% quantile: n = ", below_count)
    ),
    hjust = -0.05,
    vjust = 1.5,
    color = "red",
    size = 4,
    fontface = "bold"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "30-day Hospital Charges",
    y = "Density",
    title = ""
  )


# ---------- save ----------
ggsave("density_by_hospital_with_counts.pdf", plot = p1,
       width = 8, height = 4, dpi = 300)