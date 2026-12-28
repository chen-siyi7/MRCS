check <- function(k, cutoff, eta, b, Gamma = b * k, sy = 1, pre = 0) {
  vinit <- 1 + eta^-2
  moments <- function(x) {
    a <- (cutoff - x) / eta
    z <- (-cutoff - x) / eta
    rho <- pnorm(a, lower.tail = FALSE) + pnorm(z)
    pa <- dnorm(a)
    pz <- dnorm(z)
    m1 <- (pa - pz) / rho
    m2 <- 1 + (a * pa - z * pz) / rho
    m3 <- ((a * a + 2) * pa - (z * z + 2) * pz) / rho
    m4 <- 3 + ((a^3 + 3 * a) * pa - (z^3 + 3 * z) * pz) / rho
    g <- x - m1 / eta
    u2 <- x^2 - 2 * x * m1 / eta + m2 / eta^2
    u3 <- x^3 - 3 * x^2 * m1 / eta + 3 * x * m2 / eta^2 - m3 / eta^3
    u4 <- x^4 -
      4 * x^3 * m1 / eta +
      6 * x * x * m2 / eta^2 -
      4 * x * m3 / eta^3 +
      m4 / eta^4
    vh <- vinit - (u2 - g^2)
    d <- g^2 - vh
    noisefree <- Gamma * g - b * d
    var_around_means <- sy^2 * g^2 + (noisefree - (k * Gamma - b * k^2))^2
    working <- g^2 * (sy^2 + b^2 * vh)
    h <- (Gamma - b * g)^2 - b^2 * vh

    estimated_initial <- sy^2 *
      u2 +
      vinit * (Gamma^2 - 4 * b * Gamma * g + 4 * b * b * u2) -
      2 * b * b * vinit^2
    lost <- (Gamma^2 + sy^2) *
      (u2 - g^2) +
      b^2 * (u4 - u2^2) -
      2 * b * Gamma * (u3 - g * u2)
    cbind(
      rho = rho,
      g = g,
      g2 = g^2,
      vh = vh,
      d = d,
      full_score_var = var_around_means,
      working_var = working,
      squared_hat = vh * h,
      rb_variance = estimated_initial - lost
    )
  }
  integrate_both <- function(f) {
    if (pre <= 0) {
      return(
        integrate(f, k - 13, k + 13, rel.tol = 1e-9, subdivisions = 200L)$value
      )
    }
    integrate(f, k - 14, -pre, rel.tol = 1e-9, subdivisions = 200L)$value +
      integrate(f, pre, k + 14, rel.tol = 1e-9, subdivisions = 200L)$value
  }
  prob <- integrate_both(function(x) dnorm(x, k) * moments(x)[, 'rho'])
  mm <- vapply(
    colnames(moments(k))[-1],
    function(name) {
      integrate_both(function(x) {
        m <- moments(x)
        dnorm(x, k) * m[, 'rho'] * m[, name]
      }) /
        prob
    },
    numeric(1)
  )
  c(
    k = k,
    lambda = cutoff,
    beta = b,
    Gamma = Gamma,
    selection = prob,
    EG = mm[['g']],
    ED = mm[['d']],
    floor_ratio = .05 * mm[['g2']] / k^2,
    exact = mm[['full_score_var']],
    working = mm[['working_var']],
    working_ratio = mm[['working_var']] / mm[['full_score_var']],
    expected_sq_correction = mm[['squared_hat']],
    rb_exact_estimate = mm[['rb_variance']],
    corrected_ratio = mm[['rb_variance']] / mm[['full_score_var']],
    working_coverage = 2 *
      pnorm(qnorm(.975) * sqrt(mm[['working_var']] / mm[['full_score_var']])) -
      1
  )
}
options(digits = 6, width = 180)
cases <- rbind(
  check(.1, 4.42, 1, 1),
  check(1, 4.42, 1, 1),
  check(2, 4.42, 1, 1),
  check(3, 4.42, 1, 1),
  check(2, 0, 1, 1),
  check(2, 4.42, 1, 1, Gamma = 2 * .3)
)
print(cases)
stopifnot(max(abs(cases[, 'corrected_ratio'] - 1)) < 1e-7)
pre <- check(4, qnorm(1 - 5e-8 / 2), 1, .3, pre = qnorm(1 - 5e-8 / 2))
print(pre[c('k', 'lambda', 'selection', 'EG', 'ED')])
