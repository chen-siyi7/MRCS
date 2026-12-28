source("analysis/check_dominance.R")
source("analysis/weak_profile.R")
block <- if (length(args) > 2L) as.integer(args[3L]) else 1L
stopifnot(block %in% 1:3)
stopifnot(requireNamespace("pbivnorm", quietly = TRUE))
invisible(profile_quantiles(1 - .95, 4.42, 1))

add_profile_checks <- function(draws, P, theta) {
  flag <- P[, "share"] > .5
  covered <- raw <- draws["hybrid", ]
  width <- width_raw <- draws["width_hybrid", ]
  better <- limited <- covered
  size <- size_limited <- width
  moved <- rep(FALSE, nrow(P))
  if (any(flag)) {
    active <- P[flag, , drop = FALSE]
    new <- profile_envelope(active, keep_arg = TRUE)
    total <- refine_profile(active, new, turn = FALSE)
    adj <- add_turning_point(active, total)
    limited[flag] <- total[, 1] <= theta & theta <= total[, 2]
    size_limited[flag] <- total[, 2] - total[, 1]
    better[flag] <- adj[, 1] <= theta & theta <= adj[, 2]
    size[flag] <- adj[, 2] - adj[, 1]
    moved[flag] <- adj[, 1] < total[, 1] | adj[, 2] > total[, 2]
    stopifnot(
      all(adj[, 1] <= total[, 1]),
      all(adj[, 2] >= total[, 2]),
      all(is.finite(adj) == is.finite(total)),
      all(new[active[, "D"] > 0, ] == total[active[, "D"] > 0, ]),
      !any(adj[, 1] < total[, 1] & adj[, 2] > total[, 2])
    )

    old <- profile_envelope(active, paired = FALSE, extra = attr(new, "arg"))
    covered[flag] <- new[, 1] <= theta & theta <= new[, 2]
    width[flag] <- new[, 2] - new[, 1]
    raw[flag] <- old[, 1] <= theta & theta <= old[, 2]
    width_raw[flag] <- old[, 2] - old[, 1]
    stopifnot(
      all(new[, 1] >= old[, 1] - 1e-9),
      all(new[, 2] <= old[, 2] + 1e-9)
    )
  }
  hybrid <- draws["hybrid", ]

  if (block == 3L) {
    jointly <- is.finite(size) & is.finite(width)
    draws <- rbind(
      draws,
      jointly_bounded = jointly,
      wider10 = jointly & size > 1.1 * width,
      wider25 = jointly & size > 1.25 * width,
      positive_from_unbounded = is.finite(size) & !is.finite(width)
    )
  }
  rbind(
    draws,
    profile = covered,
    central = raw,
    profile_used = flag,
    profile_gain = covered & !hybrid,
    profile_loss = !covered & hybrid,
    profile_unbounded = is.infinite(width),
    central_unbounded = is.infinite(width_raw),
    width_profile = width,
    width_central = width_raw,
    refined = better,
    total_only = limited,
    extended = moved,
    refined_gain = better & !covered,
    refined_loss = !better & covered,
    refined_unbounded = is.infinite(size),
    width_refined = size,
    width_total_only = size_limited
  )
}
if (block == 1L) {
  cases <- data.frame(
    share = c(.50, .60, .90, .98, .90, .90, .90, .90),
    strength = c(14, 14, 14, 14, 3, 7, 14, 14),
    rho = c(.5, .5, .5, .5, .5, .5, -.3, 0)
  )
  seeds <- c(11600000L, 11700000L)
  ref <- compare(design(9300043L), .5, 11500043L, nrep * 10L, TRUE)
  if (nrep == 1000L) {
    r <- read.csv("data/dominance_fixed.csv")
    stopifnot(isTRUE(all.equal(ref[names(r)], r, check.attributes = FALSE)))
  }
  write.csv(ref, "data/profile_fixed.csv", row.names = FALSE)
} else if (block == 3L) {
  source("analysis/turning_design.R")
  cases <- turning_cases
  seeds <- c(16100000L, 16200000L)
} else {
  cases <- data.frame(
    share = c(rep(.9, 7), .60, .98, .9, .9),
    strength = c(1, 2, 3, 4, 5, 7, 14, 3, 3, 3, 3),
    rho = c(rep(.5, 9), -.3, 0)
  )
  seeds <- c(12400000L, 12500000L)
}
one <- function(j) {
  rows <- lapply(seq_len(nrow(cases)), function(i) {
    if (block == 3L) {
      d <- turning_design(seeds[1] + j, cases[i, ])
      return(data.frame(
        background = j,
        scenario = i,
        ratio = cases$ratio[i],
        noisy = cases$noisy[i],
        true_D = d$D,
        root_gap = d$gap,
        beta_k = d$beta_k,
        compare(d, cases$rho[i], seeds[2] + j, nrep, TRUE)
      ))
    }
    d <- design(seeds[1] + j, cases$share[i], cases$strength[i])
    data.frame(
      background = j,
      scenario = i,
      compare(d, cases$rho[i], seeds[2] + j, nrep, TRUE)
    )
  })
  do.call(rbind, rows)
}
out <- parallel::mclapply(
  seq_len(24),
  one,
  mc.cores = cores,
  mc.set.seed = FALSE
)
if (!all(vapply(out, is.data.frame, logical(1)))) {
  print(out[[which(!vapply(out, is.data.frame, logical(1)))[1]]])
  stop("At least one architecture failed")
}
out <- do.call(rbind, out)
stopifnot(
  max(abs(out$profile - out$hybrid - out$profile_gain + out$profile_loss)) <
    1e-10
)
if (block == 1L && nrep == 1000L) {
  r <- read.csv("data/dominance_grid.csv")
  stopifnot(isTRUE(all.equal(out[names(r)], r, check.attributes = FALSE)))
}
stopifnot(
  max(abs(out$refined - out$profile - out$refined_gain + out$refined_loss)) <
    1e-10
)
dest <- c(
  "data/profile_replay.csv",
  "data/profile_new.csv",
  "data/profile_turning.csv"
)[block]
write.csv(out, dest, row.names = FALSE)
print(aggregate(
  out[c(
    "rms",
    "hybrid",
    "no_gate",
    "central",
    "profile",
    "refined",
    "profile_used",
    "unbounded_hybrid",
    "unbounded_no_gate",
    "profile_unbounded"
  )],
  list(out$scenario),
  mean
))
print(aggregate(
  out[startsWith(names(out), "median_width")],
  list(out$scenario),
  median
))
