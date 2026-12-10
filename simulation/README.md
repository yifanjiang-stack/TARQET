# Simulation sources

The homogeneous and heteroscedastic figure drivers use their corresponding generator, shared matching, fast fitting, inference and reporting helpers. The separate Table S.2 driver in `figures_and_tables/` uses `simulate_data_inference.R` and `transfer_quantile_multi.R` with the matching and inference files. All final study calls use 500 replications per setting. The root README gives the inputs, method functions, seeds, expected outputs and settings for each display.
