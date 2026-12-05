# ============================================================================
# PCA-based emulation of multivariate (trajectory) output: explainer figure
# ============================================================================
# Reproduces figures/pca-emulator-explainer.png (base R only, fixed seed).
#   Rscript R/pca_emulator_explainer.R  # run from the repository root
#
# Toy simulator: a 10-year output trajectory (T = 41 time points) that depends
# on two scenario inputs u = (r_ART, r_PrEP) in [0, 1]^2, plus run-to-run noise.
# Design as in the paper: a 20-point Latin hypercube in u, 10 replicates each.
#
#   f_sim(u) = phi_0 + sum_{k=1}^p phi_k w_k(u) + eps
#   1. Centre the n x T output matrix and take its SVD: Y - 1 phi_0' = U D V'.
#   2. Basis phi_k = d_k v_k / sqrt(n); weights w_k = sqrt(n) u_k (unit variance).
#   3. Fit an independent GP to each weight w_k(u), k = 1..p (p = 2).
#   4. Predict at a new u: f(u) = phi_0 + sum_k phi_k w_k(u), with variance
#      sum_k phi_k^2 s_k^2(u).
#
# The figure is laid out as the equation: the emulator prediction at a held-out
# u, "=", the mean phi_0, "+", phi_1 above the GP surface w_1(u), "+", phi_2
# above w_2(u).
# ============================================================================

set.seed(2026)

col_blue  <- "#1a6f8f"
col_amber <- "#b86f00"
col_red   <- "#b83232"
col_dark  <- "#0d485e"

# ---------------------------------------------------------------------------
# Toy simulator
# ---------------------------------------------------------------------------
tt <- seq(0, 10, by = 0.25)                       # years after the checkpoint
simulate <- function(u, noise = TRUE) {
  plateau <- 6 + 9 * u[1] + 3 * u[2] + 4 * u[1] * u[2]   # long-run change
  tau     <- 1.5 + 4 * u[2]                               # speed of response
  y <- 29.4 + plateau * (1 - exp(-tt / tau))
  if (noise) {
    y <- y + rnorm(1, 0, 0.6) * sqrt(tt / 10) +           # run-level drift
      as.numeric(stats::filter(rnorm(length(tt), 0, 0.12), rep(1 / 3, 3),
                               circular = TRUE))
  }
  y
}

# 20-point Latin hypercube in [0, 1]^2, 10 replicates per point.
n_design <- 20; n_rep <- 10
lhs <- sapply(1:2, function(j) (sample(n_design) - runif(n_design)) / n_design)
U_in <- lhs[rep(1:n_design, each = n_rep), ]
Y <- t(apply(U_in, 1, simulate))                  # n x T
n <- nrow(Y)

# ---------------------------------------------------------------------------
# 1-2. SVD basis
# ---------------------------------------------------------------------------
mu  <- colMeans(Y)
Yc  <- sweep(Y, 2, mu)
sv  <- svd(Yc)
q   <- 2
phi <- sweep(sv$v[, 1:q], 2, sv$d[1:q] / sqrt(n), `*`)      # T x q
W   <- sv$u[, 1:q] * sqrt(n)                                 # n x q
# Fix signs so PC1 points "up" for readability.
for (k in 1:q) if (sum(phi[, k]) < 0) { phi[, k] <- -phi[, k]; W[, k] <- -W[, k] }
var_expl <- sv$d^2 / sum(sv$d^2)

# ---------------------------------------------------------------------------
# 3. Independent GPs on the weights (squared-exponential kernel + nugget)
# ---------------------------------------------------------------------------
sqdist <- function(A, B) outer(rowSums(A^2), rowSums(B^2), "+") - 2 * A %*% t(B)
kern <- function(A, B, ls, s2) {
  s2 * exp(-sqdist(sweep(A, 2, ls, "/"), sweep(B, 2, ls, "/")) / 2)
}
gp_fit <- function(X, y) {
  nll <- function(par) {
    ls <- exp(par[1:2]); s2 <- exp(par[3]); g <- exp(par[4])
    K <- kern(X, X, ls, s2) + diag(g, nrow(X))
    R <- tryCatch(chol(K), error = function(e) NULL)
    if (is.null(R)) return(1e10)
    a <- backsolve(R, forwardsolve(t(R), y))
    0.5 * sum(y * a) + sum(log(diag(R)))
  }
  par <- optim(c(log(0.5), log(0.5), log(var(y)), log(0.05 * var(y))), nll,
               method = "L-BFGS-B", lower = log(c(0.05, 0.05, 1e-3, 1e-6)),
               upper = log(c(5, 5, 100, 10)))$par
  list(X = X, y = y, ls = exp(par[1:2]), s2 = exp(par[3]), g = exp(par[4]))
}
gp_predict <- function(fit, Xs) {
  K  <- kern(fit$X, fit$X, fit$ls, fit$s2) + diag(fit$g, nrow(fit$X))
  Ks <- kern(Xs, fit$X, fit$ls, fit$s2)
  R  <- chol(K)
  a  <- backsolve(R, forwardsolve(t(R), fit$y))
  v  <- forwardsolve(t(R), t(Ks))
  list(mean = as.numeric(Ks %*% a), var = pmax(fit$s2 - colSums(v^2), 0))
}
gps <- lapply(1:q, function(k) gp_fit(U_in, W[, k]))

# ---------------------------------------------------------------------------
# 4. Predict at a held-out scenario
# ---------------------------------------------------------------------------
u_new <- matrix(c(0.7, 0.3), 1)
pred  <- lapply(gps, gp_predict, Xs = u_new)
w_hat <- sapply(pred, `[[`, "mean")
w_var <- sapply(pred, `[[`, "var")
y_hat <- mu + phi %*% w_hat
y_sd  <- sqrt(phi^2 %*% w_var)
Y_new <- t(replicate(n_rep, simulate(u_new[1, ])))

# ---------------------------------------------------------------------------
# Figure: laid out as the equation
#   f(u_new)  =  phi_0  +  [phi_1 over w_1(u)]  +  [phi_2 over w_2(u)]
# The emulator and phi_0 panels sit vertically centred between the two rows.
# ---------------------------------------------------------------------------
dir.create("figures", showWarnings = FALSE)
png("figures/pca-emulator-explainer.png", width = 3300, height = 1250, res = 250)
# Panels: 1 emulator, 2 "=", 3 phi_0, 4 "+", 5 phi_1, 6 w_1, 7 "+", 8 phi_2, 9 w_2
lay <- rbind(c(0, 2, 0, 4, 5, 7, 8),
             c(1, 2, 3, 4, 5, 7, 8),
             c(1, 2, 3, 4, 6, 7, 9),
             c(0, 2, 0, 4, 6, 7, 9))
layout(lay, widths = c(1, 0.22, 1, 0.22, 1, 0.22, 1))
par(family = "sans", cex.lab = 1.05, cex.main = 1.85, col.main = col_dark,
    font.main = 2, las = 1, mgp = c(2.2, 0.6, 0), cex.axis = 0.9)
op_panel <- function(sym) {
  par(mar = c(0, 0, 0, 0)); plot.new()
  text(0.5, 0.5, sym, cex = 4, col = col_dark, font = 2)
}
line_mar <- c(3.4, 3.8, 3.2, 0.6)

## 1. emulator prediction at a held-out scenario
par(mar = line_mar)
plot(tt, y_hat, type = "n", axes = FALSE, xlab = "years", ylab = "output",
     ylim = range(c(Y_new, y_hat + 2.2 * y_sd, y_hat - 2.2 * y_sd)),
     main = sprintf("f(u) at a new u = (%.1f, %.1f)", u_new[1], u_new[2]))
axis(1, col = "grey60"); axis(2, col = "grey60")
polygon(c(tt, rev(tt)), c(y_hat + 2 * y_sd, rev(y_hat - 2 * y_sd)),
        col = "#1a6f8f33", border = NA)
matlines(tt, t(Y_new), lty = 1, col = "#00000040", lwd = 1)
lines(tt, y_hat, col = col_blue, lwd = 3)
legend("bottomright", bty = "n", cex = 0.85,
       legend = c("emulator", "95% band", "new runs"),
       col = c(col_blue, "#1a6f8f55", "#00000060"), lwd = c(3, 8, 1))

## 2. "="
op_panel("=")

## 3. phi_0: mean of the simulations
par(mar = line_mar)
matplot(tt, t(Y), type = "l", lty = 1, col = "#00000018", lwd = 1,
        xlab = "years", ylab = "output", axes = FALSE,
        main = bquote(bold(phi[0] ~ .(sprintf("(mean of %d runs)", n)))))
axis(1, col = "grey60"); axis(2, col = "grey60")
lines(tt, mu, col = col_blue, lwd = 3)

## 4. "+"
op_panel("+")

## 5-9. basis functions over GP weight surfaces
g  <- seq(0, 1, length.out = 21)
Xg <- as.matrix(expand.grid(g, g))
pal <- colorRampPalette(c("#2c3e91", "#2a9d8f", "#e9c46a"))(60)
yl <- range(c(phi, 0)) * 1.1
for (k in 1:q) {
  par(mar = line_mar)
  plot(tt, phi[, k], type = "n", ylim = yl, axes = FALSE,
       xlab = "years", ylab = "",
       main = bquote(bold(phi[.(k)] ~ "(" * .(sprintf("%.0f", 100 * var_expl[k])) *
                            "% of variance)")))
  axis(1, col = "grey60"); axis(2, col = "grey60")
  abline(h = 0, col = "grey80")
  lines(tt, phi[, k], col = col_blue, lwd = 3)

  z  <- matrix(gp_predict(gps[[k]], Xg)$mean, length(g))
  zf <- (z[-1, -1] + z[-1, -length(g)] + z[-length(g), -1] +
           z[-length(g), -length(g)]) / 4
  par(mar = c(1.4, 0.8, 3.2, 0.4))
  pm <- persp(g, g, z, theta = -35, phi = 25, expand = 0.75,
              zlim = range(c(z, W[, k])), col = pal[cut(zf, 60)],
              border = "#ffffff55", ticktype = "detailed", nticks = 3,
              cex.axis = 0.7, cex.lab = 0.9,
              xlab = "r_ART", ylab = "r_PrEP", zlab = "")
  title(main = bquote(bold(w[.(k)](u) ~ "(GP)")), line = 0.6, cex.main = 1.6)
  pts <- trans3d(U_in[, 1], U_in[, 2], W[, k], pm)
  points(pts, pch = 16, cex = 0.4, col = "#00000066")

  if (k < q) op_panel("+")
}

dev.off()

cat(sprintf("variance explained: PC1 %.1f%%, PC2 %.1f%%, total %.1f%%\n",
            100 * var_expl[1], 100 * var_expl[2], 100 * sum(var_expl[1:2])))
for (k in 1:q) cat(sprintf("GP w%d: ls = (%.2f, %.2f), s2 = %.2f, nugget = %.3f\n",
                           k, gps[[k]]$ls[1], gps[[k]]$ls[2], gps[[k]]$s2, gps[[k]]$g))
