# ============================================================================
# Simulation-based inference (neural posterior estimation) explainer figure
# ============================================================================
# Reproduces figures/sbi-explainer.png (base R only, fixed seed).
#   Rscript R/sbi_explainer.R           # run from the repository root
#
# Toy problem shared by both panels:
#   prior      theta ~ Uniform(-1, 1)
#   simulator  y = m(theta) + eps,  m(theta) = theta^2 + 0.15 theta,
#              eps ~ N(0, 0.06^2)
# m is non-injective, so one observation is explained by two regions of theta.
#
# Panel (a): N = 1000 simulated pairs (theta_i, y_i) from the prior and the
#            simulator, with the observed value y_obs.
# Panel (b): a conditional density estimator q_phi(theta | y), trained by
#            maximum likelihood on the simulated pairs and evaluated at y_obs,
#            against the exact posterior (computed on a grid).
#
# NPE uses a neural network for q_phi (a mixture density network or a
# normalizing flow). To keep this script dependency free, q_phi here is a
# two-component Gaussian mixture whose weights, means, and scales are
# quadratic functions of y. The fitting objective, max sum log q_phi(theta_i | y_i),
# is the same one NPE uses.
# ============================================================================

set.seed(2026)

col_blue  <- "#1a6f8f"
col_amber <- "#b86f00"
col_red   <- "#b83232"
col_dark  <- "#0d485e"

m     <- function(theta) theta^2 + 0.15 * theta
sd_e  <- 0.06
y_obs <- 0.36

# ---------------------------------------------------------------------------
# 1. Simulate from the prior and the simulator
# ---------------------------------------------------------------------------
N     <- 1000
theta <- runif(N, -1, 1)
y     <- m(theta) + rnorm(N, 0, sd_e)

# ---------------------------------------------------------------------------
# 2. Train q_phi(theta | y) by maximum likelihood
# ---------------------------------------------------------------------------
y_c <- mean(y); y_s <- sd(y)
feat <- function(yy) { u <- (yy - y_c) / y_s; cbind(1, u, u^2) }
H <- feat(y)
K <- 2; P <- ncol(H)

unpack <- function(phi) {
  list(a  = phi[1:P],                                   # logit of weight 1
       mu = matrix(phi[P + 1:(K * P)], P, K),
       ls = matrix(phi[P + K * P + 1:(K * P)], P, K))
}

log_q <- function(phi, th, Hm) {
  pr <- unpack(phi)
  w1 <- plogis(Hm %*% pr$a)
  lw <- cbind(log(w1), log1p(-w1))
  mu <- Hm %*% pr$mu
  s  <- exp(Hm %*% pr$ls)
  lc <- lw + dnorm(th, mu, s, log = TRUE)
  mx <- pmax(lc[, 1], lc[, 2])
  mx + log(exp(lc[, 1] - mx) + exp(lc[, 2] - mx))
}

phi0 <- c(rep(0, P),
          c(0.5, 0, 0), c(-0.5, 0, 0),                  # component means
          rep(c(log(0.3), 0, 0), K))                    # component log-scales
fit <- optim(phi0, function(phi) -sum(log_q(phi, theta, H)),
             method = "BFGS", control = list(maxit = 5000, reltol = 1e-12))
phi_hat <- fit$par

# ---------------------------------------------------------------------------
# 3. Evaluate at y_obs; exact posterior on a grid for comparison
# ---------------------------------------------------------------------------
tg     <- seq(-1, 1, length.out = 801)
q_obs  <- exp(log_q(phi_hat, tg, feat(rep(y_obs, length(tg)))))
q_obs  <- q_obs / (sum(q_obs) * diff(tg[1:2]))          # renormalize on [-1, 1]
exact  <- dnorm(y_obs, m(tg), sd_e)
exact  <- exact / (sum(exact) * diff(tg[1:2]))
near   <- abs(y - y_obs) < 0.03

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
dir.create("figures", showWarnings = FALSE)
png("figures/sbi-explainer.png", width = 2600, height = 900, res = 220)
layout(matrix(1:2, 1), widths = c(0.5, 0.5))
par(mar = c(4.2, 4.4, 3.2, 1), mgp = c(2.6, 0.8, 0),
    family = "sans", cex.lab = 1.15, cex.main = 1.15, col.main = col_dark,
    font.main = 2, las = 1)

## (a) simulated pairs
plot(theta, y, type = "n", xlim = c(-1, 1), ylim = range(y),
     xlab = expression(theta ~ "(parameter)"),
     ylab = expression(y ~ "(simulated output)"), axes = FALSE)
title(main = "(a) Simulate from the prior", line = 2.1)
mtext(bquote(theta[i] %~% "U(-1, 1),"~~ y[i] == m(theta[i]) + epsilon[i] * ","
             ~~ N == .(N)), side = 3, line = 0.5, cex = 0.85, col = "grey30")
axis(1, col = "grey60"); axis(2, col = "grey60")
points(theta[!near], y[!near], pch = 16, cex = 0.5, col = "#9aa5ab80")
points(theta[near], y[near], pch = 16, cex = 0.75, col = col_blue)
curve(m(x), -1, 1, add = TRUE, lwd = 2, col = col_dark)
abline(h = y_obs, col = col_red, lwd = 2, lty = 2)
text(-0.98, y_obs, expression(y[obs]), pos = 3, col = col_red, cex = 1.05,
     font = 2)
text(0.98, m(0.98), expression(m(theta)), pos = 2, col = col_dark, cex = 1.05)

## (b) learned vs exact posterior
plot(tg, exact, type = "n", xlim = c(-1, 1),
     ylim = c(0, max(exact, q_obs) * 1.45),
     xlab = expression(theta), ylab = "density", axes = FALSE)
title(main = expression(bold("(b) Learned posterior at") ~ bold(y[obs])),
      line = 2.1)
mtext(expression("two regions of" ~ theta ~ "match" ~ y[obs] * ", so the posterior has two modes"),
      side = 3, line = 0.5, cex = 0.85, col = "grey30")
axis(1, col = "grey60"); axis(2, col = "grey60")
hist_near <- hist(theta[near], breaks = seq(-1, 1, by = 0.05), plot = FALSE)
rect(hist_near$breaks[-length(hist_near$breaks)], 0,
     hist_near$breaks[-1], hist_near$density, col = "#1a6f8f22", border = "white")
segments(-1, 0.5, 1, 0.5, col = "grey60", lty = 3, lwd = 1.5)       # prior
lines(tg, exact, col = "grey25", lwd = 2, lty = 2)
lines(tg, q_obs, col = col_blue, lwd = 3)
legend("top", bty = "n", cex = 0.85, ncol = 2,
       legend = c(expression(q[hat(phi)](theta ~ "|" ~ y[obs])),
                  "exact posterior", "prior",
                  expression("simulations near" ~ y[obs])),
       col = c(col_blue, "grey25", "grey60", "#1a6f8f55"),
       lwd = c(3, 2, 1.5, 8), lty = c(1, 2, 3, 1))

dev.off()

cat(sprintf("optim convergence = %d, -loglik = %.1f, simulations near y_obs = %d\n",
            fit$convergence, fit$value, sum(near)))
