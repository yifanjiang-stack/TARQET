# Run from the package root. Demonstrate source matching and transfer on the
# encoded synthetic files using their stored charge as the numeric response.
source("simulation/matching_quantile.R")
source("simulation/transfer_quantile_multi.R")
source("simulation/inference_fast.R")

# i is one integer site index (1 to 4). Return the n_i by p encoded predictor
# matrix and length-n_i response, keeping the identical column order at each site.
read_synthetic_site <- function(i) {
  data <- readRDS(sprintf("data/synthetic_hospital%d.rds", i))
  list(X = as.matrix(data[setdiff(names(data), "charge")]), y = data$charge)
}
sites <- lapply(1:4, read_synthetic_site)
target <- sites[[1]]
Xs <- lapply(sites[-1], "[[", "X")
ys <- lapply(sites[-1], "[[", "y")
tau <- 0.10
levels_source <- numeric(length(Xs))
for (i in seq_along(Xs)) {
  alignment <- quantile_match_step(Xs[[i]], ys[[i]], target$X, target$y,
                                   tau0 = tau, tau_grid = seq(0.05, 0.30, 0.05))
  levels_source[i] <- alignment$tau_hat
}
model <- atrans_qr_full_multi(target$X, target$y, Xs, ys, tau, levels_source)
inference <- atrans_qr_inference(model, target$X, target$y, tau)
print(levels_source)
print(inference$coef_table)
