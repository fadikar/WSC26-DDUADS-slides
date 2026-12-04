# ============================================================================
# Morris screening explainer figure
# ============================================================================
# Reproduces figures/morris-explainer.png (base R only, fixed seed).
#   Rscript R/morris_explainer.R        # run from the repository root
#
# Both panels use the same toy function of k = 2 inputs,
#   f(x1, x2) = 2 x1 + 3 (x2 - 0.5)^2,
# so x1 has a linear (additive) effect and x2 a nonlinear one.
# Panel (a): the first 4 of r = 20 one-at-a-time Morris trajectories on a
#            p = 6 level grid, over the contours of f.
# Panel (b): (mu*, sigma) from all r = 20 trajectories (r, p as in the paper).
# ============================================================================

set.seed(2026)

# Deck colors (theme/custom.css .hl-* classes).
col_blue   <- "#1a6f8f"
col_amber  <- "#b86f00"
col_green  <- "#2a7a45"
col_red    <- "#b83232"
col_purple <- "#6b3fa0"
col_dark   <- "#0d485e"

p     <- 6                         # grid levels
grid  <- (0:(p - 1)) / (p - 1)     # 0, 0.2, ..., 1
Delta <- p / (2 * (p - 1))         # standard Morris step, 0.6 here

# One trajectory of k + 1 points. Each step moves a single input by +/- Delta,
# in random order, starting from a random grid point that keeps all points
# inside [0, 1].
morris_trajectory <- function(k) {
  base  <- sample(grid[grid <= 1 - Delta + 1e-9], k, replace = TRUE)
  sign  <- sample(c(-1, 1), k, replace = TRUE)
  start <- ifelse(sign > 0, base, base + Delta)
  order <- sample(k)
  X <- matrix(start, nrow = k + 1, ncol = k, byrow = TRUE)
  for (s in seq_len(k)) {
    X[(s + 1):(k + 1), order[s]] <- X[s, order[s]] + sign[order[s]] * Delta
  }
  list(X = X, order = order, sign = sign)
}

# Elementary effects for one trajectory: EE_i = [f(x + Delta e_i) - f(x)] / Delta.
elementary_effects <- function(traj, f) {
  y  <- apply(traj$X, 1, f)
  ee <- numeric(ncol(traj$X))
  for (s in seq_along(traj$order)) {
    i <- traj$order[s]
    ee[i] <- (y[s + 1] - y[s]) / (traj$sign[i] * Delta)
  }
  ee
}

# ---------------------------------------------------------------------------
# Toy function and Morris design (shared by both panels)
# ---------------------------------------------------------------------------
f <- function(x) 2 * x[1] + 3 * (x[2] - 0.5)^2

k <- 2
r <- 20
trajs   <- replicate(r, morris_trajectory(k), simplify = FALSE)
EE      <- t(sapply(trajs, elementary_effects, f = f))
mu_star <- colMeans(abs(EE))
sigma   <- apply(EE, 2, sd)
roles   <- c(col_blue, col_red)

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
dir.create("figures", showWarnings = FALSE)
png("figures/morris-explainer.png", width = 2600, height = 900, res = 220)
layout(matrix(1:2, 1), widths = c(0.43, 0.57))
par(mar = c(4.2, 4.4, 3.2, 1), mgp = c(2.6, 0.8, 0),
    family = "sans", cex.lab = 1.15, cex.main = 1.15, col.main = col_dark,
    font.main = 2, las = 1)

## (a) trajectories
gx <- seq(0, 1, length.out = 120)
z  <- outer(gx, gx, Vectorize(function(a, b) f(c(a, b))))
plot(NA, xlim = c(-0.05, 1.05), ylim = c(-0.05, 1.05), asp = 1,
     xlab = expression(x[1]), ylab = expression(x[2]), axes = FALSE)
title(main = "(a) One-at-a-time trajectories", line = 2.1)
mtext(bquote(italic(f) == 2 * x[1] + 3 * (x[2] - 0.5)^2 * "," ~~ p == 6 * "," ~~
             Delta == .(Delta) * "," ~~ "4 of" ~ r == .(r) ~ "shown"),
      side = 3, line = 0.5, cex = 0.85, col = "grey30")
.filled <- colorRampPalette(c("#ffffff", "#d7e8ef"))(12)
image(gx, gx, z, col = .filled, add = TRUE, useRaster = TRUE)
contour(gx, gx, z, nlevels = 8, drawlabels = FALSE, col = "#9fc3d1",
        lwd = 0.8, add = TRUE)
axis(1, at = grid, labels = format(grid), col = "grey60")
axis(2, at = grid, labels = format(grid), col = "grey60")
segments(grid, 0, grid, 1, col = "grey85", lty = 3)
segments(0, grid, 1, grid, col = "grey85", lty = 3)
points(rep(grid, p), rep(grid, each = p), pch = 16, cex = 0.45, col = "grey60")

traj_cols <- c(col_blue, col_amber, col_green, col_purple)
for (t in seq_along(traj_cols)) {
  tr <- trajs[[t]]$X + (t - 2.5) * 0.012     # separate overlapping paths
  arrows(tr[-3, 1], tr[-3, 2], tr[-1, 1], tr[-1, 2], length = 0.09,
         angle = 22, lwd = 2.6, col = traj_cols[t])
  points(tr, pch = 21, bg = "white", col = traj_cols[t], cex = 1.3, lwd = 2)
}

## (b) mu* vs sigma for the same function
lim <- max(c(mu_star, sigma)) * 1.3
plot(mu_star, sigma, xlim = c(0, lim), ylim = c(0, lim * 0.75),
     xlab = expression(mu^"*" ~ "(overall influence)"),
     ylab = expression(sigma ~ "(nonlinearity / interaction)"),
     type = "n", axes = FALSE)
title(main = "(b) Screening the same function", line = 2.1)
mtext(bquote(r == .(r) ~ "trajectories," ~ r(k + 1) == .(r * (k + 1)) ~ "runs"),
      side = 3, line = 0.5, cex = 0.85, col = "grey30")
axis(1, col = "grey60"); axis(2, col = "grey60")
nb <- 0.18 * lim
rect(-1, -1, nb, nb, col = "#eeeeee", border = NA)
text(0.02 * lim, nb * 0.93, "negligible:\nfix", adj = c(0, 1), cex = 0.85,
     col = "grey35")
text(lim * 0.98, 0.07 * lim, "linear, additive", adj = c(1, 0), cex = 0.85,
     col = col_blue, font = 3)
text(lim * 0.98, lim * 0.72, "nonlinear or\ninteracting", adj = c(1, 1),
     cex = 0.85, col = col_red, font = 3)
abline(0, 1, col = "grey70", lty = 2)
points(mu_star, sigma, pch = 21, bg = roles, col = "white", cex = 2.4, lwd = 1.5)
text(mu_star, sigma, c(expression(x[1]), expression(x[2])), pos = c(2, 3),
     offset = 0.8, col = roles, cex = 1.15, font = 2)

dev.off()

cat(sprintf("Delta = %.2f; runs = r(k+1) = %d\n", Delta, r * (k + 1)))
print(round(rbind(mu_star = mu_star, sigma = sigma), 2))
