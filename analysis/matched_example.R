source("analysis/projection.R")

matched <- read.csv("data/revision_matched_pair.csv")

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261213)
selection_noise <- rnorm(nrow(matched))
fit <- with(matched, fit_projection(x, y, sx, sy, noise = selection_noise))
stopifnot(length(fit$selected) == 400, fit$moment_ok)

bias_bounds <- c(0, 0.30 * 0.30)
print(list(
  selected = length(fit$selected),
  estimate = fit$beta,
  moment_interval = fit$moment,
  rms_interval = fit$rms,
  full_score_set = fit$score,
  sensitivity_interval = sweep(fit$moment, 2L, rev(bias_bounds), "-")
))

I <- 1:120
stopifnot(identical(I, which(matched$affected)))
sub_fit <- with(
  matched[I, ],
  fit_projection(x, y, sx, sy, noise = selection_noise[I])
)
stopifnot(length(sub_fit$selected) == length(I), sub_fit$moment_ok)

sub_sensitivity <- sweep(sub_fit$moment, 2L, c(0.30, 0), "-")
stopifnot(sub_sensitivity[1, 1] <= 0.25, sub_sensitivity[1, 2] >= 0.55)
print(list(
  group = "first 120",
  estimate = sub_fit$beta,
  moment_interval = sub_fit$moment,
  sensitivity_interval = sub_sensitivity
))

clust <- read.csv("data/revision_mrclust.csv")
idx <- match(paste0("v", seq_len(nrow(matched))), clust$observation)
stopifnot(
  nrow(clust) == nrow(matched),
  !anyNA(idx),
  max(abs(clust$theta[idx] - matched$y / matched$x)) < 1e-10,
  max(abs(clust$theta_se[idx] - matched$sy / abs(matched$x))) < 1e-10
)

membership <- table(
  fitted_mean = clust$cluster_mean[idx],
  first_120 = matched$affected
)
print(membership)
higher <- clust$cluster_mean[idx] == max(clust$cluster_mean)
stopifnot(
  sum(higher) == 126L,
  sum(higher & matched$affected) == 104L,
  sum(higher & !matched$affected) == 22L
)
