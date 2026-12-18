#' Minimum Discordances for Exact McNemar Rejection
#'
#' Computes the minimum number of discordant pairs required to reject the null
#' hypothesis in a two-sided conditional exact McNemar test under the
#' negative-control planning model.
#'
#' @param a Numeric scalar in `(0, 1)`. Two-sided significance cutoff.
#'
#' @return Integer scalar giving the minimum discordance threshold \eqn{k}.
#' @export
#'
#' @examples
#' cutoff(0.01)
cutoff <- function(a = 0.01) {
  stopifnot(length(a) == 1L, a > 0, a < 1)
  ceiling(1 - log2(a))
}

#' Upper Binomial Tail Probability
#'
#' Convenience wrapper for \eqn{Pr(Binomial(n, p) >= k)}.
#'
#' @param n Non-negative integer. Number of trials.
#' @param p Numeric scalar in `[0, 1]`. Success probability.
#' @param k Integer scalar. Minimum number of successes.
#'
#' @return Numeric vector or scalar of upper-tail probabilities.
#' @importFrom stats pbinom
#' @export
#'
#' @examples
#' tailB(22, 0.44, k = 8)
tailB <- function(n, p, k = cutoff(0.01)) {
  stats::pbinom(k - 1, n, p, lower.tail = FALSE)
}

#' Minimum Pairs Needed Under Uniform Primary Assay
#'
#' Calculates the smallest number of matched pairs required to achieve target
#' power \code{t} when all pairs receive only the primary assay A and controls
#' are assumed negative.
#'
#' @param p Numeric scalar in `[0, 1]`. Treated-unit positivity on assay A.
#' @param k Integer scalar. Minimum discordance threshold.
#' @param t Numeric scalar in `(0, 1)`. Target statistical power.
#'
#' @return Numeric scalar giving the minimum number of pairs, or \code{Inf}
#'   when \code{p == 0}.
#' @importFrom stats qnbinom
#' @export
#'
#' @examples
#' need_pairs(0.44, k = 8, t = 0.80)
need_pairs <- function(p, k = cutoff(0.01), t = 0.80) {
  if (p == 0) return(Inf)
  k + stats::qnbinom(t, size = k, prob = p)
}

#' Exact McNemar Power for Partial Secondary Sampling
#'
#' Computes exact rejection probability under the negative-control planning
#' model when \code{n} independent matched pairs receive primary assay A and
#' \code{m} of them also receive secondary assay B.
#'
#' @param n Non-negative integer. Total number of matched pairs.
#' @param m Non-negative integer (\code{<= n}). Pairs receiving both assays.
#' @param p Numeric scalar in `[0, 1]`. Treated-unit positivity on assay A.
#' @param g Numeric scalar in `[0, 1 - p]`. Exclusive yield \eqn{Pr(A-, B+)} on
#'   treated units.
#' @param k Integer scalar (\code{>= 1}). Minimum discordance threshold.
#'
#' @return Numeric scalar giving exact power.
#' @importFrom stats dbinom
#' @export
#'
#' @examples
#' mix_power(30, 4, p = 0.30, g = 0.20, k = 8)
mix_power <- function(n, m, p, g, k = cutoff(0.01)) {
  stopifnot(
    length(n) == 1L, length(m) == 1L, n >= m, m >= 0,
    n == floor(n), m == floor(m),
    p >= 0, g >= 0, p + g <= 1, k >= 1
  )
  if (n < k) return(0)
  if (m == 0 || g == 0) return(tailB(n, p, k))
  if (n == m) return(tailB(n, p + g, k))
  j <- 0:min(n - m, k - 1)
  tailB(n - m, p, k) + sum(stats::dbinom(j, n - m, p) * tailB(m, p + g, k - j))
}

#' Least-Cost Balanced Allocation Frontier
#'
#' Finds, for each admissible number of pairs \code{n}, the smallest feasible
#' number of upgraded pairs \code{m} meeting power and detection targets via
#' integer bisection, sorted by total cost.
#'
#' @param p Numeric scalar in `[0, 1]`. Treated-unit positivity on assay A.
#' @param g Numeric scalar in `[0, 1 - p]`. Exclusive yield of assay B.
#' @param cap Integer scalar. Maximum pairs per stratum.
#' @param step Integer scalar. Block-size step for \code{n} and \code{m}.
#' @param k Integer scalar. Minimum discordance threshold.
#' @param target Numeric scalar in `(0, 1)`. Target paired-test power.
#' @param detect_target Numeric scalar in `[0, 1)`. Minimum probability of at
#'   least one treated detection.
#' @param max_assays Numeric scalar. Maximum total specimens across strata.
#' @param cA,cB Positive numeric scalars. Per-unit costs of assays A and B.
#' @param cUnit Non-negative numeric scalar. Base cost per experimental unit.
#' @param strata Integer scalar (\code{>= 1}). Number of strata.
#'
#' @return A data frame of feasible allocations ordered by \code{cost},
#'   \code{m}, and \code{n} (empty if infeasible).
#' @export
#'
#' @examples
#' frontier(p = 0.30, g = 0.20, cap = 30)
frontier <- function(p, g, cap = 60, step = 2, k = cutoff(0.01),
                     target = 0.80, detect_target = 0, max_assays = Inf,
                     cA = 1, cB = 1, cUnit = 0, strata = 1) {
  stopifnot(
    cap >= step, step >= 1, step == floor(step),
    cA > 0, cB > 0, cUnit >= 0, strata >= 1,
    target > 0, target < 1, detect_target >= 0, detect_target < 1
  )
  rows <- list()
  for (n in seq(step, cap, by = step)) {
    h <- min(n / step, floor((max_assays / (2 * strata) - n) / step))
    ok <- function(j) {
      mix_power(n, j * step, p, g, k) >= target &&
        mix_power(n, j * step, p, g, 1) >= detect_target
    }
    if (h < 0 || !ok(h)) next
    l <- -1
    while (h - l > 1) {
      mid <- floor((l + h) / 2)
      if (ok(mid)) h <- mid else l <- mid
    }
    m <- step * h
    rows[[length(rows) + 1L]] <- data.frame(
      n = n, m = m,
      plants = 2 * strata * n,
      assays = 2 * strata * (n + m),
      cost = 2 * strata * (n * (cUnit + cA) + m * cB),
      power = mix_power(n, m, p, g, k),
      detection = mix_power(n, m, p, g, 1)
    )
  }
  if (!length(rows)) return(data.frame())
  z <- do.call(rbind, rows)
  rownames(z) <- NULL
  z[order(z$cost, z$m, z$n), ]
}

#' Minimum Exclusive Yield at Fixed Capacity
#'
#' Inverts \code{\link{mix_power}} to find the smallest exclusive yield
#' \eqn{g^*} required to reach target power \code{t} at fixed \code{n} and
#' \code{m}.
#'
#' @param n,m Non-negative integers (\code{m <= n}). Total and upgraded pairs.
#' @param p Numeric scalar in `[0, 1]`. Treated-unit positivity on assay A.
#' @param k Integer scalar. Minimum discordance threshold.
#' @param t Numeric scalar in `(0, 1)`. Target power.
#'
#' @return Numeric scalar \eqn{g^*}, \code{0} if assay A alone suffices, or
#'   \code{NA_real_} if infeasible even at \eqn{g = 1 - p}.
#' @importFrom stats uniroot
#' @export
#'
#' @examples
#' break_even(20, 20, p = 0.44, k = 8, t = 0.80)
break_even <- function(n, m, p, k = cutoff(0.01), t = 0.80) {
  f <- function(g) mix_power(n, m, p, g, k) - t
  if (f(0) >= 0) return(0)
  if (f(1 - p) < 0) return(NA_real_)
  stats::uniroot(f, c(0, 1 - p), tol = 1e-12)$root
}

#' Equal-Cost Exchange Comparison
#'
#' Evaluates the exact power difference between upgrading an existing A-only
#' pair with assay B and recruiting one additional independent A-only pair.
#'
#' @param n,m Non-negative integers (\code{n > m}). Total and upgraded pairs.
#' @param p Numeric scalar in `[0, 1]`. Treated-unit positivity on assay A.
#' @param g Numeric scalar in `[0, 1 - p]`. Exclusive yield of assay B.
#' @param k Integer scalar (\code{>= 2}). Minimum discordance threshold.
#'
#' @return A one-row data frame containing pivotal probabilities, the
#'   closed-form exchange difference (\code{formula}), and the direct
#'   difference (\code{direct}).
#' @export
#'
#' @examples
#' exchange(30, 0, p = 0.30, g = 0.20, k = 8)
exchange <- function(n, m, p, g, k = cutoff(0.01)) {
  stopifnot(n > m, k >= 2)
  u <- mix_power(n - 1, m, p, g, k - 1) - mix_power(n - 1, m, p, g, k)
  v <- mix_power(n - 1, m, p, g, k - 2) - mix_power(n - 1, m, p, g, k - 1)
  delta <- (g - p * (1 - p)) * u - p^2 * v
  direct <- mix_power(n, m + 1, p, g, k) - mix_power(n + 1, m, p, g, k)
  data.frame(
    n = n, m = m, p = p, g = g,
    one_short = u, two_short = v,
    formula = delta, direct = direct
  )
}