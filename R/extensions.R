#' Two-Sided Exact Conditional McNemar P-Value
#'
#' @param b,c Non-negative integers. Treated-only and control-only discordant
#'   pair counts.
#'
#' @return Numeric vector or scalar of two-sided exact p-values.
#' @importFrom stats pbinom
#' @export
#'
#' @examples
#' mcP(9, 0)
mcP <- function(b, c) {
  pmin(1, 2 * stats::pbinom(pmin(b, c), b + c, 0.5))
}

#' Exact McNemar Power for Homogeneous Bidirectional Discordance
#'
#' @param N Positive integer. Maximum number of pairs.
#' @param b,c Non-negative numeric scalars (\code{b + c <= 1}). Treated-only
#'   and control-only discordance probabilities.
#' @param a Numeric scalar in `(0, 1)`. Two-sided significance cutoff.
#'
#' @return Numeric vector of length \code{N} giving exact rejection
#'   probabilities for \code{1:N} pairs.
#' @importFrom stats dbinom
#' @export
#'
#' @examples
#' general_power(25, b = 0.44, c = 0.01, a = 0.01)[25]
general_power <- function(N, b, c, a = 0.01) {
  stopifnot(b >= 0, c >= 0, b + c <= 1)
  if (b + c == 0) return(rep(0, N))
  r <- vapply(0:N, function(d) {
    x <- 0:d
    sum(stats::dbinom(x, d, b / (b + c))[mcP(x, d - x) <= a])
  }, 0.0)
  vapply(1:N, function(n) sum(stats::dbinom(0:n, n, b + c) * r[1:(n + 1)]), 0.0)
}

#' Exact Bivariate Discordance Recursion
#'
#' Allows heterogeneous pair-specific treated-only (\code{b}) and control-only
#' (\code{c}) discordance probabilities.
#'
#' @param b,c Numeric vectors of equal length with non-negative entries and
#'   pairwise sum \code{<= 1}.
#' @param a Numeric scalar in `(0, 1)`. Two-sided significance cutoff.
#'
#' @return Numeric scalar giving unconditional exact rejection probability.
#' @export
#'
#' @examples
#' b <- c(rep(0.30, 26), rep(0.50, 4))
#' c <- rep(0.01, 30)
#' mixed_general(b, c, a = 0.01)
mixed_general <- function(b, c, a = 0.01) {
  stopifnot(length(b) == length(c), all(b >= 0 & c >= 0 & b + c <= 1))
  H <- matrix(1, 1, 1)
  for (i in seq_along(b)) {
    Fmat <- matrix(0, i + 1, i + 1)
    j <- seq_len(i)
    Fmat[j, j] <- (1 - b[i] - c[i]) * H
    Fmat[j + 1, j] <- Fmat[j + 1, j] + b[i] * H
    Fmat[j, j + 1] <- Fmat[j, j + 1] + c[i] * H
    H <- Fmat
  }
  stopifnot(abs(sum(H) - 1) < 1e-10)
  sum(H[mcP(row(H) - 1, col(H) - 1) <= a])
}

#' Beta-Binomial Clustered-Alternative Power
#'
#' @param L Positive integer. Blocks per trial.
#' @param R Positive integer. Number of independent trials.
#' @param p Numeric scalar in `(0, 1)`. Mean positivity.
#' @param rho Numeric scalar in `[0, 1)`. Intraclass correlation.
#' @param k Integer scalar. Minimum discordance threshold.
#'
#' @return Numeric scalar giving power under the clustered alternative.
#' @export
#'
#' @examples
#' cluster_power(12, 2, p = 0.44, rho = 0.05, k = 8)
cluster_power <- function(L, R, p, rho, k = cutoff(0.01)) {
  stopifnot(p > 0, p < 1, rho >= 0, rho < 1)
  if (!rho) return(tailB(L * R, p, k))
  a <- p * (1 / rho - 1)
  b <- (1 - p) * (1 / rho - 1)
  j <- 0:min(L, k - 1)
  w <- exp(lchoose(L, j) + lbeta(j + a, L - j + b) - lbeta(a, b))
  z <- c(1, rep(0, k - 1))
  for (i in seq_len(R)) {
    y <- numeric(k)
    for (h in j) y[(h + 1):k] <- y[(h + 1):k] + w[h + 1] * z[seq_len(k - h)]
    z <- y
  }
  max(0, 1 - sum(z))
}

#' Joint Power for Two Separate Compartment Tests
#'
#' @param N Positive integer. Maximum number of pairs.
#' @param prob Numeric vector of length 4 summing to 1:
#'   \code{c(neither, only_A, only_B, both)}.
#' @param k Integer scalar. Minimum discordance threshold per test.
#'
#' @return Matrix with \code{N} rows and columns \code{A}, \code{B},
#'   \code{both}, and \code{either}.
#' @export
#'
#' @examples
#' joint_power(20, c(0.56, 0.33, 0, 0.11), k = 9)[20, ]
joint_power <- function(N, prob, k = 9) {
  stopifnot(length(prob) == 4L, min(prob) >= 0, abs(sum(prob) - 1) < 1e-10)
  S <- matrix(0, k + 1, k + 1)
  S[1, 1] <- 1
  Tmat <- matrix(0, k + 1, k + 1)
  Tmat[cbind(1:(k + 1), pmin(2:(k + 2), k + 1))] <- 1
  z <- matrix(0, N, 4, dimnames = list(NULL, c("A", "B", "both", "either")))
  for (i in seq_len(N)) {
    S <- prob[1] * S + prob[2] * t(Tmat) %*% S +
      prob[3] * S %*% Tmat + prob[4] * t(Tmat) %*% S %*% Tmat
    u <- sum(S[k + 1, ])
    v <- sum(S[, k + 1])
    w <- S[k + 1, k + 1]
    z[i, ] <- c(u, v, w, u + v - w)
  }
  z
}

#' Relative Precision Probability for Negative Binomial Counts
#'
#' @param n Positive integer vector. Sample size (number of independent units).
#' @param mu Positive numeric scalar. Mean count per unit.
#' @param phi Positive numeric scalar. Dispersion parameter
#'   (\eqn{Var = mu + phi * mu^2}).
#' @param e Positive numeric scalar. Relative tolerance.
#'
#' @return Numeric vector giving the probability that the sample mean falls
#'   within \code{e} of \code{mu}.
#' @importFrom stats pnbinom
#' @export
#'
#' @examples
#' prec_prob(c(24, 128), mu = 1, phi = 2, e = 0.25)
prec_prob <- function(n, mu, phi, e = 0.25) {
  lo <- ceiling(n * mu * (1 - e) - 1e-9)
  hi <- floor(n * mu * (1 + e) + 1e-9)
  stats::pnbinom(hi, size = n / phi, mu = n * mu) -
    stats::pnbinom(lo - 1, size = n / phi, mu = n * mu)
}