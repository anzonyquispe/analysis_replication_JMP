#' =============================================================================
#' Generate Additional Plots: MSE and Coverage for All Simulations
#' With zoomed-in y-axes for better visualization
#' =============================================================================

# Load utilities
source("code/R/utils/metrics.R")

# Create figures directory if it doesn't exist
dir.create("reports/figures", showWarnings = FALSE, recursive = TRUE)

#' =============================================================================
#' Simulation 1: MSE and Coverage Bar Plots (Zoomed)
#' =============================================================================

cat("Generating Simulation 1 plots (zoomed)...\n")

# Load simulation 1 results
sim1 <- readRDS("reports/simulation_1_results.rds")

# Extract data
methods <- colnames(sim1$theta_estimates)
theta0 <- sim1$theta0
n_methods <- length(methods)

# Compute metrics for each method
sim1_metrics <- data.frame(
  Method = character(),
  Bias = numeric(),
  MSE = numeric(),
  Coverage = numeric(),
  stringsAsFactors = FALSE
)

for (m in 1:n_methods) {
  ci_matrix <- cbind(sim1$ci_lower[, m], sim1$ci_upper[, m])
  metrics <- compute_metrics(sim1$theta_estimates[, m], theta0, ci_matrix)
  sim1_metrics <- rbind(sim1_metrics, data.frame(
    Method = methods[m],
    Bias = abs(metrics$bias),
    MSE = metrics$mse,
    Coverage = metrics$coverage,
    stringsAsFactors = FALSE
  ))
}

# Shorter labels for plotting
sim1_metrics$Label <- c("Oracle", "2SLS", "Boosted\n(no CF)", "SSIV", "DML+XGB")

# Plot MSE - zoomed to show cross-fitting methods better
png("reports/figures/simulation_1_mse.png", width = 900, height = 550, res = 120)
par(mar = c(5, 4, 3, 1))

# Create two panels
layout(matrix(c(1, 2), nrow = 1), widths = c(2, 1))

# Left panel: all methods
par(mar = c(5, 4, 3, 0.5))
bp1 <- barplot(sim1_metrics$MSE,
               names.arg = sim1_metrics$Label,
               col = c("steelblue", "coral", "coral", "steelblue", "steelblue"),
               main = "Simulation 1: MSE by Method",
               ylab = "MSE",
               las = 1,
               ylim = c(0, max(sim1_metrics$MSE) * 1.1))
text(bp1, sim1_metrics$MSE + 0.008,
     labels = sprintf("%.3f", sim1_metrics$MSE), cex = 0.7)

# Right panel: zoomed view (cross-fitting methods only)
par(mar = c(5, 4, 3, 1))
cf_idx <- c(1, 4, 5)  # Oracle, SSIV, DML
bp2 <- barplot(sim1_metrics$MSE[cf_idx],
               names.arg = sim1_metrics$Label[cf_idx],
               col = "steelblue",
               main = "Zoomed: CF Methods",
               ylab = "MSE",
               las = 1,
               ylim = c(0, max(sim1_metrics$MSE[cf_idx]) * 1.3))
text(bp2, sim1_metrics$MSE[cf_idx] + 0.0003,
     labels = sprintf("%.4f", sim1_metrics$MSE[cf_idx]), cex = 0.7)
dev.off()
cat("  Saved: reports/figures/simulation_1_mse.png\n")

# Plot Coverage - zoomed around 90-100%
png("reports/figures/simulation_1_coverage.png", width = 900, height = 550, res = 120)
layout(matrix(c(1, 2), nrow = 1), widths = c(2, 1))

# Left panel: all methods (0-100%)
par(mar = c(5, 4, 3, 0.5))
bp1 <- barplot(sim1_metrics$Coverage * 100,
               names.arg = sim1_metrics$Label,
               col = c("steelblue", "coral", "coral", "steelblue", "steelblue"),
               main = "Simulation 1: Coverage (95% CI)",
               ylab = "Coverage (%)",
               ylim = c(0, 110),
               las = 1)
abline(h = 95, col = "red", lty = 2, lwd = 2)
text(bp1, sim1_metrics$Coverage * 100 + 5,
     labels = sprintf("%.0f%%", sim1_metrics$Coverage * 100), cex = 0.7)

# Right panel: zoomed view (cross-fitting methods, 80-100%)
par(mar = c(5, 4, 3, 1))
bp2 <- barplot(sim1_metrics$Coverage[cf_idx] * 100,
               names.arg = sim1_metrics$Label[cf_idx],
               col = "steelblue",
               main = "Zoomed: CF Methods",
               ylab = "Coverage (%)",
               ylim = c(80, 100),
               las = 1,
               xpd = FALSE)
abline(h = 95, col = "red", lty = 2, lwd = 2)
text(bp2, sim1_metrics$Coverage[cf_idx] * 100 + 1,
     labels = sprintf("%.0f%%", sim1_metrics$Coverage[cf_idx] * 100), cex = 0.7)
legend("bottomright", legend = "95% nominal", lty = 2, col = "red", lwd = 2, bty = "n", cex = 0.8)
dev.off()
cat("  Saved: reports/figures/simulation_1_coverage.png\n")

#' =============================================================================
#' Simulation 2 (DML1): MSE and Coverage vs K - with zoomed panels
#' =============================================================================

cat("Generating Simulation 2 plots (zoomed)...\n")

# Load simulation 2 results
sim2 <- readRDS("reports/simulation_2_results.rds")

# Extract K values and metrics
K_values <- c(1, 5, 10, "n")
K_labels_short <- c("1", "5", "10", "n")

# Get metrics from results
sim2_bias <- abs(as.numeric(sim2$results$Bias[1:4]))
sim2_mse <- as.numeric(sim2$results$MSE[1:4])
sim2_coverage <- as.numeric(sim2$results$Coverage[1:4])

# Oracle values (last row)
oracle_mse <- as.numeric(sim2$results$MSE[5])
oracle_coverage <- as.numeric(sim2$results$Coverage[5])

# Plot MSE vs K - two panels: full view and zoomed (K=1,5,10 only)
png("reports/figures/simulation_2_mse_vs_k.png", width = 900, height = 500, res = 120)
layout(matrix(c(1, 2), nrow = 1), widths = c(1, 1))

# Left panel: all K values
par(mar = c(5, 4, 3, 1))
plot(1:4, sim2_mse, type = "b", pch = 19, col = "blue", lwd = 2,
     xaxt = "n", xlab = "K (number of folds)", ylab = "MSE",
     main = "DML1: MSE vs K (Full View)",
     ylim = c(0, max(sim2_mse) * 1.1))
axis(1, at = 1:4, labels = K_labels_short)
abline(h = oracle_mse, col = "red", lty = 2, lwd = 1.5)
text(4, sim2_mse[4] * 0.9, sprintf("MSE = %.1f", sim2_mse[4]), cex = 0.8, col = "blue")
legend("topleft", legend = c("DML1", "Oracle MSE"),
       col = c("blue", "red"), lty = c(1, 2), pch = c(19, NA), lwd = 2, bty = "n")

# Right panel: zoomed (K=1, 5, 10 only)
par(mar = c(5, 4, 3, 1))
plot(1:3, sim2_mse[1:3], type = "b", pch = 19, col = "blue", lwd = 2,
     xaxt = "n", xlab = "K (number of folds)", ylab = "MSE",
     main = "DML1: MSE vs K (Zoomed, K≤10)",
     ylim = c(0, max(sim2_mse[1:3]) * 1.3))
axis(1, at = 1:3, labels = K_labels_short[1:3])
abline(h = oracle_mse, col = "red", lty = 2, lwd = 1.5)
points(1:3, sim2_mse[1:3], pch = 19, col = "blue", cex = 1.5)
text(1:3, sim2_mse[1:3] + 0.015, sprintf("%.3f", sim2_mse[1:3]), cex = 0.8, col = "blue")
legend("topleft", legend = c("DML1", "Oracle MSE"),
       col = c("blue", "red"), lty = c(1, 2), pch = c(19, NA), lwd = 2, bty = "n")
dev.off()
cat("  Saved: reports/figures/simulation_2_mse_vs_k.png\n")

# Plot Coverage vs K - two panels
png("reports/figures/simulation_2_coverage_vs_k.png", width = 900, height = 500, res = 120)
layout(matrix(c(1, 2), nrow = 1), widths = c(1, 1))

# Left panel: all K values
par(mar = c(5, 4, 3, 1))
plot(1:4, sim2_coverage * 100, type = "b", pch = 19, col = "blue", lwd = 2,
     xaxt = "n", xlab = "K (number of folds)", ylab = "Coverage (%)",
     main = "DML1: Coverage vs K (Full View)",
     ylim = c(0, 100))
axis(1, at = 1:4, labels = K_labels_short)
abline(h = 95, col = "red", lty = 2, lwd = 2)
abline(h = oracle_coverage * 100, col = "darkgreen", lty = 3, lwd = 1.5)
text(4, sim2_coverage[4] * 100 + 8, sprintf("%.0f%%", sim2_coverage[4] * 100), cex = 0.8, col = "blue")
legend("bottomleft", legend = c("DML1", "95% nominal", "Oracle"),
       col = c("blue", "red", "darkgreen"), lty = c(1, 2, 3), pch = c(19, NA, NA), lwd = 2, bty = "n")

# Right panel: zoomed (K=1, 5, 10 only), y-axis 60-100%
par(mar = c(5, 4, 3, 1))
plot(1:3, sim2_coverage[1:3] * 100, type = "b", pch = 19, col = "blue", lwd = 2,
     xaxt = "n", xlab = "K (number of folds)", ylab = "Coverage (%)",
     main = "DML1: Coverage vs K (Zoomed, K≤10)",
     ylim = c(60, 100))
axis(1, at = 1:3, labels = K_labels_short[1:3])
abline(h = 95, col = "red", lty = 2, lwd = 2)
abline(h = oracle_coverage * 100, col = "darkgreen", lty = 3, lwd = 1.5)
points(1:3, sim2_coverage[1:3] * 100, pch = 19, col = "blue", cex = 1.5)
text(1:3, sim2_coverage[1:3] * 100 + 3, sprintf("%.0f%%", sim2_coverage[1:3] * 100), cex = 0.8, col = "blue")
legend("bottomleft", legend = c("DML1", "95% nominal", "Oracle"),
       col = c("blue", "red", "darkgreen"), lty = c(1, 2, 3), pch = c(19, NA, NA), lwd = 2, bty = "n")
dev.off()
cat("  Saved: reports/figures/simulation_2_coverage_vs_k.png\n")

#' =============================================================================
#' Simulation 3 (DML2): MSE and Coverage vs K - zoomed to show stability
#' =============================================================================

cat("Generating Simulation 3 plots (zoomed)...\n")

# Load simulation 3 results
sim3 <- readRDS("reports/simulation_3_results.rds")

# Get metrics from results
sim3_bias <- abs(as.numeric(sim3$results$Bias[1:4]))
sim3_mse <- as.numeric(sim3$results$MSE[1:4])
sim3_coverage <- as.numeric(sim3$results$Coverage[1:4])

# Oracle values (last row)
oracle_mse_3 <- as.numeric(sim3$results$MSE[5])
oracle_coverage_3 <- as.numeric(sim3$results$Coverage[5])

# Plot MSE vs K - zoomed y-axis to show small differences
png("reports/figures/simulation_3_mse_vs_k.png", width = 700, height = 500, res = 120)
par(mar = c(5, 4, 3, 1))

# Zoomed y-axis around the actual values
y_min <- min(c(sim3_mse, oracle_mse_3)) * 0.8
y_max <- max(c(sim3_mse, oracle_mse_3)) * 1.2

plot(1:4, sim3_mse, type = "b", pch = 17, col = "blue", lwd = 2,
     xaxt = "n", xlab = "K (number of folds)", ylab = "MSE",
     main = "DML2: MSE vs K (Zoomed Y-Axis)",
     ylim = c(y_min, y_max))
axis(1, at = 1:4, labels = K_labels_short)
abline(h = oracle_mse_3, col = "red", lty = 2, lwd = 1.5)
points(1:4, sim3_mse, pch = 17, col = "blue", cex = 1.5)
text(1:4, sim3_mse + (y_max - y_min) * 0.08, sprintf("%.4f", sim3_mse), cex = 0.7, col = "blue")
legend("topright", legend = c("DML2", sprintf("Oracle (%.4f)", oracle_mse_3)),
       col = c("blue", "red"), lty = c(1, 2), pch = c(17, NA), lwd = 2, bty = "n")

# Add annotation about stability
mtext("MSE remains stable across all K values", side = 1, line = 4, cex = 0.8, col = "darkgreen")
dev.off()
cat("  Saved: reports/figures/simulation_3_mse_vs_k.png\n")

# Plot Coverage vs K - zoomed y-axis (80-100%)
png("reports/figures/simulation_3_coverage_vs_k.png", width = 700, height = 500, res = 120)
par(mar = c(5, 4, 3, 1))

plot(1:4, sim3_coverage * 100, type = "b", pch = 17, col = "blue", lwd = 2,
     xaxt = "n", xlab = "K (number of folds)", ylab = "Coverage (%)",
     main = "DML2: Coverage vs K (Zoomed Y-Axis)",
     ylim = c(80, 100))
axis(1, at = 1:4, labels = K_labels_short)
abline(h = 95, col = "red", lty = 2, lwd = 2)
abline(h = oracle_coverage_3 * 100, col = "darkgreen", lty = 3, lwd = 1.5)
points(1:4, sim3_coverage * 100, pch = 17, col = "blue", cex = 1.5)
text(1:4, sim3_coverage * 100 + 1.5, sprintf("%.0f%%", sim3_coverage * 100), cex = 0.8, col = "blue")
legend("bottomright", legend = c("DML2", "95% nominal", sprintf("Oracle (%.0f%%)", oracle_coverage_3 * 100)),
       col = c("blue", "red", "darkgreen"), lty = c(1, 2, 3), pch = c(17, NA, NA), lwd = 2, bty = "n")

# Add annotation about stability
mtext("Coverage remains stable (~90%) across all K values", side = 1, line = 4, cex = 0.8, col = "darkgreen")
dev.off()
cat("  Saved: reports/figures/simulation_3_coverage_vs_k.png\n")

#' =============================================================================
#' DML1 vs DML2 Comparison: MSE and Coverage - with zoomed panels
#' =============================================================================

cat("Generating DML1 vs DML2 comparison plots (zoomed)...\n")

# Combined MSE comparison - two panels
png("reports/figures/dml1_vs_dml2_mse.png", width = 900, height = 500, res = 120)
layout(matrix(c(1, 2), nrow = 1), widths = c(1, 1))

# Left panel: full view (truncated for visualization)
par(mar = c(5, 4, 3, 1))
sim2_mse_plot <- pmin(sim2_mse, 2)  # Cap at 2 for visualization

plot(1:4, sim2_mse_plot, type = "b", pch = 19, col = "blue", lwd = 2,
     xaxt = "n", xlab = "K (number of folds)", ylab = "MSE",
     main = "DML1 vs DML2: MSE (Full View)",
     ylim = c(0, max(c(sim2_mse_plot, sim3_mse)) * 1.3))
lines(1:4, sim3_mse, type = "b", pch = 17, col = "red", lwd = 2)
axis(1, at = 1:4, labels = K_labels_short)
abline(h = oracle_mse, col = "darkgreen", lty = 2, lwd = 1.5)

# Add annotation for truncated value
if (sim2_mse[4] > 2) {
  text(4, sim2_mse_plot[4] + 0.15, sprintf("(%.1f)", sim2_mse[4]), cex = 0.7, col = "blue")
}

legend("topleft", legend = c("DML1", "DML2", "Oracle MSE"),
       col = c("blue", "red", "darkgreen"), lty = c(1, 1, 2),
       pch = c(19, 17, NA), lwd = 2, bty = "n")

# Right panel: zoomed (K=1, 5, 10 only)
par(mar = c(5, 4, 3, 1))
y_max_zoom <- max(c(sim2_mse[1:3], sim3_mse[1:3])) * 1.3

plot(1:3, sim2_mse[1:3], type = "b", pch = 19, col = "blue", lwd = 2,
     xaxt = "n", xlab = "K (number of folds)", ylab = "MSE",
     main = "DML1 vs DML2: MSE (Zoomed, K≤10)",
     ylim = c(0, y_max_zoom))
lines(1:3, sim3_mse[1:3], type = "b", pch = 17, col = "red", lwd = 2)
axis(1, at = 1:3, labels = K_labels_short[1:3])
abline(h = oracle_mse, col = "darkgreen", lty = 2, lwd = 1.5)

# Add value labels
text(1:3, sim2_mse[1:3] + y_max_zoom * 0.08, sprintf("%.3f", sim2_mse[1:3]), cex = 0.7, col = "blue")
text(1:3, sim3_mse[1:3] - y_max_zoom * 0.08, sprintf("%.3f", sim3_mse[1:3]), cex = 0.7, col = "red")

legend("topleft", legend = c("DML1", "DML2", "Oracle MSE"),
       col = c("blue", "red", "darkgreen"), lty = c(1, 1, 2),
       pch = c(19, 17, NA), lwd = 2, bty = "n")
dev.off()
cat("  Saved: reports/figures/dml1_vs_dml2_mse.png\n")

# Combined Coverage comparison - two panels
png("reports/figures/dml1_vs_dml2_coverage.png", width = 900, height = 500, res = 120)
layout(matrix(c(1, 2), nrow = 1), widths = c(1, 1))

# Left panel: full view
par(mar = c(5, 4, 3, 1))
plot(1:4, sim2_coverage * 100, type = "b", pch = 19, col = "blue", lwd = 2,
     xaxt = "n", xlab = "K (number of folds)", ylab = "Coverage (%)",
     main = "DML1 vs DML2: Coverage (Full View)",
     ylim = c(0, 100))
lines(1:4, sim3_coverage * 100, type = "b", pch = 17, col = "red", lwd = 2)
axis(1, at = 1:4, labels = K_labels_short)
abline(h = 95, col = "darkgreen", lty = 2, lwd = 2)

# Add annotation for K=n values
text(4, sim2_coverage[4] * 100 + 8, sprintf("%.0f%%", sim2_coverage[4] * 100), cex = 0.7, col = "blue")
text(4, sim3_coverage[4] * 100 - 8, sprintf("%.0f%%", sim3_coverage[4] * 100), cex = 0.7, col = "red")

legend("bottomleft", legend = c("DML1", "DML2", "95% nominal"),
       col = c("blue", "red", "darkgreen"), lty = c(1, 1, 2),
       pch = c(19, 17, NA), lwd = 2, bty = "n")

# Right panel: zoomed (60-100% y-axis, K=1,5,10 only)
par(mar = c(5, 4, 3, 1))
plot(1:3, sim2_coverage[1:3] * 100, type = "b", pch = 19, col = "blue", lwd = 2,
     xaxt = "n", xlab = "K (number of folds)", ylab = "Coverage (%)",
     main = "DML1 vs DML2: Coverage (Zoomed, K≤10)",
     ylim = c(60, 100))
lines(1:3, sim3_coverage[1:3] * 100, type = "b", pch = 17, col = "red", lwd = 2)
axis(1, at = 1:3, labels = K_labels_short[1:3])
abline(h = 95, col = "darkgreen", lty = 2, lwd = 2)

# Add value labels
text(1:3, sim2_coverage[1:3] * 100 + 3, sprintf("%.0f%%", sim2_coverage[1:3] * 100), cex = 0.7, col = "blue")
text(1:3, sim3_coverage[1:3] * 100 - 3, sprintf("%.0f%%", sim3_coverage[1:3] * 100), cex = 0.7, col = "red")

legend("bottomleft", legend = c("DML1", "DML2", "95% nominal"),
       col = c("blue", "red", "darkgreen"), lty = c(1, 1, 2),
       pch = c(19, 17, NA), lwd = 2, bty = "n")
dev.off()
cat("  Saved: reports/figures/dml1_vs_dml2_coverage.png\n")

cat("\nAll plots generated successfully with zoomed axes!\n")
