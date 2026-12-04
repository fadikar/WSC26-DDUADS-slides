# ============================================================================
# Crop the calibrated-trajectory panel out of the full calibration figure
# ============================================================================
# Reproduces figures/calibrated_trajectories_wsc.png from
# figures/calibrated_full_panel_wsc.png (2700 x 1200 px): the middle panel
# (mean HIV prevalence over 20 years) with its axis labels and legend.
#   Rscript R/crop_calibrated_trajectories.R   # run from the repository root
# Requires the 'png' package.
# ============================================================================

img <- png::readPNG("figures/calibrated_full_panel_wsc.png")
stopifnot(dim(img)[1] == 1200, dim(img)[2] == 2700)

rows <- 44:1150      # panel spans rows 64-1131; keep a small white margin
cols <- 1290:2302    # panel spans columns 1306-2296

png::writePNG(img[rows, cols, , drop = FALSE],
              "figures/calibrated_trajectories_wsc.png")
