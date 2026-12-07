# =============================================================================
# Slide 14: predictive densities for the ART × PrEP decision-space table
# -----------------------------------------------------------------------------
# Extends the DDUADS-workflow stage-03 surrogate (SVD + hetGP per checkpoint)
# to draw the full predictive distribution for each named scenario and render
# it as an inline sparkline density in the slide.
#
# What it does:
#   1. Loads the fitted surrogate bundle from DDUADS-workflow
#      (03_intervention_scenario_surrogate/output/surrogate.Rdata).
#   2. For each row of the slide table, calls predict_hiv_composite_surrogate()
#      to draw 10,000 samples from the Gaussian-mixture predictive
#      distribution at year 30 (incidence per 100 PY). The mixture pools the
#      GP predictive draws across all 100 calibrated checkpoints, so the
#      resulting distribution marginalizes over calibration, surrogate, and
#      simulator uncertainty.
#   3. Estimates a kernel density on a shared x- and y-scale and writes one
#      SVG per scenario with mean (dashed line + dot), median tick, and
#      90% CI bar, so the four densities are visually comparable.
#
# Inputs:
#   --workflow   path to DDUADS-workflow checkout (default: ../DDUADS-workflow)
#   --n-draws    total pooled draws per scenario (default 10000 = 100 × 100)
#
# Outputs (figures/slide14_densities/):
#   density_01.svg ... density_04.svg   one sparkline per table row
#
# Requirements: R with data.table, hetGP (same as stage 03).
#
# Usage:
#   Rscript R/slide14_predictive_densities.R
#   Rscript R/slide14_predictive_densities.R --workflow /path/to/DDUADS-workflow
#   Rscript R/slide14_predictive_densities.R --workflow /path/to/DDUADS-workflow --n-draws 20000
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1L]
}
# Resolve workflow path: --workflow flag, DDUADS_WORKFLOW env var, or sibling checkout.
default_workflow <- get_arg("--workflow", Sys.getenv("DDUADS_WORKFLOW", unset = ""))
if (!nzchar(default_workflow)) {
  default_workflow <- file.path(dirname(getwd()), "DDUADS-workflow")
}
workflow_dir <- default_workflow
n_total_draws <- as.integer(get_arg("--n-draws", "10000"))
surrogate_rdata <- file.path(workflow_dir, "03_intervention_scenario_surrogate", "output", "surrogate.Rdata")
out_dir <- file.path("figures", "slide14_densities")

if (!file.exists(surrogate_rdata)) {
  stop(sprintf("Surrogate bundle not found: %s\nPass --workflow /path/to/DDUADS-workflow", surrogate_rdata))
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({ library(data.table); library(hetGP) })

# ---- Scenarios: must match index.qmd Slide 14 table -------------------------
# Native scale: art.yearly.adjustment, prep.yearly.adjustment
# e.g. -0.2 = 20% yearly reduction; 0 = no change
scenarios <- list(
  list(label = "No change",                    art =  0.0, prep =  0.0),
  list(label = "20% ART reduction",            art = -0.2, prep =  0.0),
  list(label = "20% ART + 20% PrEP reduction", art = -0.2, prep = -0.2),
  list(label = "40% ART + 40% PrEP reduction", art = -0.4, prep = -0.4)
)

# ---- Draw from composite surrogate -----------------------------------------
load(surrogate_rdata)  # gp_incidence_fit, predict_hiv_composite_surrogate, etc.
n_checkpoints <- length(gp_incidence_fit)
n_per_ckpt <- max(1L, n_total_draws %/% n_checkpoints)
cat(sprintf("Drawing %d × %d = %d samples per scenario (year-30 incidence)\n",
            n_checkpoints, n_per_ckpt, n_checkpoints * n_per_ckpt))

set.seed(2026)
all_draws <- vector("list", length(scenarios))
for (i in seq_along(scenarios)) {
  s <- scenarios[[i]]
  arr <- predict_hiv_composite_surrogate(c(s$art, s$prep), gp_incidence_fit,
                                         n_samples_per_checkpoint = n_per_ckpt)
  # arr: ticks (11 = years 20..30) × scenarios (1) × draws
  # Year 30 is tick 11; use tick 11 to match table semantics (10-year horizon)
  all_draws[[i]] <- as.vector(arr[11, 1, ])
  cat(sprintf("  %d. %-35s  N=%5d  mean=%.2f  sd=%.2f  median=%.2f  90%%=[%.2f, %.2f]\n",
              i, s$label, length(all_draws[[i]]),
              mean(all_draws[[i]]), sd(all_draws[[i]]), median(all_draws[[i]]),
              quantile(all_draws[[i]], 0.05), quantile(all_draws[[i]], 0.95)))
}

# ---- Shared-axis kernel densities ------------------------------------------
all_vals <- unlist(all_draws)
x_lo <- max(floor(min(all_vals) - 0.5), 0)
x_hi <- ceiling(max(all_vals) + 0.5)
x_grid <- seq(x_lo, x_hi, length.out = 512L)
dens_list <- lapply(all_draws, function(d) density(d, from = x_lo, to = x_hi, n = 512L, bw = "nrd0"))
y_max <- max(vapply(dens_list, function(d) max(d$y), numeric(1)))
y_pad <- y_max * 1.08
cat(sprintf("Shared axes: x=[%.1f, %.1f], y_max=%.4f\n", x_lo, x_hi, y_max))

# ---- Render one SVG per scenario -------------------------------------------
W <- 220; H <- 52
pad_l <- 2; pad_r <- 2; pad_t <- 4; pad_b <- 12
plot_w <- W - pad_l - pad_r
plot_h <- H - pad_t - pad_b
cols <- c("#2d7eb8", "#c17a15", "#b86f00", "#b83232")
x_ticks <- c(2, 4, 6, 8, 10, 12)

for (i in seq_along(scenarios)) {
  d <- dens_list[[i]]
  draws <- all_draws[[i]]
  col <- cols[i]
  m <- mean(draws); med <- median(draws)
  q05 <- unname(quantile(draws, 0.05)); q95 <- unname(quantile(draws, 0.95))
  x_to_svg <- function(x) pad_l + (x - x_lo) / (x_hi - x_lo) * plot_w
  y_to_svg <- function(y) pad_t + plot_h - (y / y_pad) * plot_h
  baseline_y <- y_to_svg(0)
  xs <- x_to_svg(d$x); ys <- y_to_svg(d$y)
  poly_pts <- paste0(paste(sprintf("%.2f,%.2f", xs, ys), collapse = " "),
                     sprintf(" %.2f,%.2f %.2f,%.2f", xs[length(xs)], baseline_y, xs[1], baseline_y))
  stroke_pts <- paste(sprintf("%.2f,%.2f", xs, ys), collapse = " ")
  mx <- x_to_svg(m); my <- y_to_svg(approx(d$x, d$y, xout = m)$y)
  ci_x1 <- x_to_svg(q05); ci_x2 <- x_to_svg(q95)
  med_x <- x_to_svg(med)
  ci_y <- baseline_y - 1.2

  x_ticks_svg <- ""
  for (xt in x_ticks) {
    if (xt < x_lo || xt > x_hi) next
    xx <- x_to_svg(xt)
    x_ticks_svg <- paste0(x_ticks_svg, sprintf(
      '\n  <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#aaa" stroke-width="0.55" opacity="0.7"/>',
      xx, baseline_y, xx, baseline_y + 2.8))
    x_ticks_svg <- paste0(x_ticks_svg, sprintf(
      '\n  <text x="%.2f" y="%.2f" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="5.8" fill="#666">%d</text>',
      xx, baseline_y + 9.2, xt))
  }

  svg <- sprintf('
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" role="img" aria-label="Predictive density: %s (mean %.2f)">
  <polygon points="%s" fill="%s" fill-opacity="0.20" stroke="none"/>
  <polyline points="%s" fill="none" stroke="%s" stroke-width="1.5" stroke-linejoin="round" stroke-linecap="round"/>
  <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="0.85" stroke-dasharray="3,2.2" opacity="0.65"/>
  <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="2.4" stroke-linecap="round" opacity="0.38"/>
  <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="1.0" opacity="0.5"/>
  <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="1.0" opacity="0.5"/>
  <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#1a1a1a" stroke-width="1.9" opacity="0.92"/>
  <circle cx="%.2f" cy="%.2f" r="2.0" fill="%s" stroke="white" stroke-width="0.65"/>
  <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#999" stroke-width="0.55" opacity="0.65"/>
  %s
</svg>',
  W, H, W, H, scenarios[[i]]$label, m,
  poly_pts, col,
  stroke_pts, col,
  mx, my, mx, baseline_y, col,
  ci_x1, ci_y, ci_x2, ci_y, col,
  ci_x1, ci_y - 3.0, ci_x1, ci_y + 3.0, col,
  ci_x2, ci_y - 3.0, ci_x2, ci_y + 3.0, col,
  med_x, ci_y - 3.8, med_x, ci_y + 3.8,
  mx, my, col,
  pad_l, baseline_y, pad_l + plot_w, baseline_y,
  x_ticks_svg
  )
  fn <- file.path(out_dir, sprintf("density_%02d.svg", i))
  writeLines(svg, fn)
  cat(sprintf("Wrote %s\n", fn))
}

cat("\nDone. Re-render slides with: quarto render\n")
