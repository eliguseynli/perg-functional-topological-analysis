# ==============================================================================
# FUNCTIONAL & TOPOLOGICAL DATA ANALYSIS OF PERG-IOBA DATASET
# Clean, lightweight script (RStudio on Windows)
# ==============================================================================

# 1. LOAD LIBRARIES ------------------------------------------------------------
library(fda)
library(fda.usc)
library(ddalpha)
library(TDA)
library(data.table)

# Set working directory to script location in RStudio (optional)
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# Create output folder for plots
if (!dir.exists("plots")) {
  dir.create("plots")
}

# 2. LOAD & PREPARE PERG-IOBA DATA ---------------------------------------------
zip_file <- "perg-ioba-dataset-1.0.0.zip"
if (file.exists(zip_file) && !dir.exists("perg_extracted")) {
  unzip(zip_file, exdir = "perg_extracted")
}

csv_dir <- list.dirs("perg_extracted", recursive = TRUE, full.names = TRUE)
csv_dir <- csv_dir[grepl("/csv$", csv_dir)][1]
if (is.na(csv_dir)) stop("Could not find /csv folder. Place perg-ioba-dataset-1.0.0.zip in your working directory.")

# Load participant metadata
meta <- fread(file.path(csv_dir, "participants_info.csv"), data.table = FALSE)
meta$id_str <- sprintf("%04d", as.integer(meta$id_record))

# Keep baseline visits only (so subjects are independent)
meta$rep_clean <- trimws(ifelse(is.na(meta$rep_record), "", as.character(meta$rep_record)))
base_meta <- meta[meta$rep_clean == "", ]

# Classify Normal vs Pathological
d1 <- trimws(ifelse(is.na(base_meta$diagnosis1), "", as.character(base_meta$diagnosis1)))
d2 <- trimws(ifelse(is.na(base_meta$diagnosis2), "", as.character(base_meta$diagnosis2)))
d3 <- trimws(ifelse(is.na(base_meta$diagnosis3), "", as.character(base_meta$diagnosis3)))
base_meta$is_normal <- grepl("normal", tolower(d1)) & d2 == "" & d3 == ""

# Inspect first CSV to get time grid
first_csv <- fread(file.path(csv_dir, paste0(base_meta$id_str[1], ".csv")), data.table = FALSE)
t_raw <- as.POSIXct(first_csv$time, format = "%Y-%m-%d %H:%M:%OS")
time_grid <- as.numeric(difftime(t_raw, t_raw[1], units = "secs")) * 1000
if (all(is.na(time_grid)) || max(time_grid, na.rm = TRUE) == 0) {
  time_grid <- seq(0, 250, length.out = nrow(first_csv))
}
n_pts <- length(time_grid)
t_range <- range(time_grid)

# Extract RE_1 and LE_1 curves into a matrix (rows = time points, cols = eyes)
re_list <- list()
le_list <- list()
keep_rows <- c()

for (i in seq_len(nrow(base_meta))) {
  f_path <- file.path(csv_dir, paste0(base_meta$id_str[i], ".csv"))
  if (file.exists(f_path)) {
    df <- fread(f_path, data.table = FALSE)
    if (nrow(df) == n_pts && "RE_1" %in% colnames(df) && "LE_1" %in% colnames(df)) {
      if (!any(is.na(df$RE_1)) && !any(is.na(df$LE_1))) {
        re_list[[length(re_list) + 1]] <- as.numeric(df$RE_1)
        le_list[[length(le_list) + 1]] <- as.numeric(df$LE_1)
        keep_rows <- c(keep_rows, i)
      }
    }
  }
}

base_meta <- base_meta[keep_rows, ]
re_mat <- do.call(cbind, re_list)
le_mat <- do.call(cbind, le_list)

# Account for unilateral conditions when labeling individual eyes
unilat <- trimws(ifelse(is.na(base_meta$unilateral), "", as.character(base_meta$unilateral)))
re_class <- ifelse(base_meta$is_normal | unilat == "LE", "Normal", "Pathological")
le_class <- ifelse(base_meta$is_normal | unilat == "RE", "Normal", "Pathological")

perg_matrix <- cbind(re_mat, le_mat)
perg_meta <- data.frame(
  id = c(base_meta$id_str, base_meta$id_str),
  eye = c(rep("RE", nrow(base_meta)), rep("LE", nrow(base_meta))),
  class = c(re_class, le_class),
  age = c(base_meta$age, base_meta$age),
  sex = c(base_meta$sex, base_meta$sex),
  va = c(as.numeric(base_meta$va_re), as.numeric(base_meta$va_le)),
  stringsAsFactors = FALSE
)

cat("Loaded eyes:", ncol(perg_matrix), "| Time points:", nrow(perg_matrix), "\n")
print(table(perg_meta$class))


# 3. B-SPLINE BASIS & GCV SMOOTHING --------------------------------------------
# Use a compact 35-basis B-spline (order 4) -> fast, smooth, uses <50MB RAM
nbasis <- 35
basis_obj <- create.bspline.basis(rangeval = t_range, nbasis = nbasis, norder = 4)

# Choose optimal lambda via Generalized Cross-Validation (GCV)
loglam <- seq(-4, 3, by = 0.5)
gcv_scores <- numeric(length(loglam))

for (k in seq_along(loglam)) {
  fd_par_k <- fdPar(basis_obj, Lfdobj = 2, lambda = 10^loglam[k])
  sm_k <- smooth.basis(argvals = time_grid, y = perg_matrix, fdParobj = fd_par_k)
  gcv_scores[k] <- mean(sm_k$gcv)
}

opt_lambda <- 10^loglam[which.min(gcv_scores)]
cat("Optimal GCV lambda:", opt_lambda, "\n")

plot(loglam, gcv_scores, type = "b", pch = 16, col = "darkgreen",
     xlab = "log10(lambda)", ylab = "Mean GCV", main = "GCV Smoothing Parameter Selection")
abline(v = log10(opt_lambda), col = "red", lty = 2)

# Fit final functional data object
fd_par <- fdPar(basis_obj, Lfdobj = 2, lambda = opt_lambda)
smooth_obj <- smooth.basis(argvals = time_grid, y = perg_matrix, fdParobj = fd_par)
perg_fd <- smooth_obj$fd
perg_smooth_values <- eval.fd(time_grid, perg_fd)


# 4. MEAN CURVES: NORMAL VS PATHOLOGICAL ---------------------------------------
normal_idx <- perg_meta$class == "Normal"
path_idx   <- perg_meta$class == "Pathological"

mean_normal <- rowMeans(perg_smooth_values[, normal_idx])
mean_path   <- rowMeans(perg_smooth_values[, path_idx])

plot(time_grid, mean_normal, type = "l", lwd = 2.5, col = "blue",
     ylim = range(c(mean_normal, mean_path)),
     xlab = "Time (ms)", ylab = "Amplitude (uV)",
     main = "Mean PERG Curves: Normal vs Pathological")
lines(time_grid, mean_path, col = "red", lwd = 2.5)
abline(h = 0, lty = 2)
legend("topright", legend = c("Normal", "Pathological"), col = c("blue", "red"), lwd = 2.5)

# 5. LANDMARK REGISTRATION (ALIGNING P50 PEAK & N95 TROUGH) --------------------
p50_win <- which(time_grid >= 35 & time_grid <= 85)
n95_win <- which(time_grid >= 80 & time_grid <= 155)
if (length(p50_win) < 3 || length(n95_win) < 3) {
  p50_win <- round(0.15 * n_pts):round(0.40 * n_pts)
  n95_win <- round(0.41 * n_pts):round(0.75 * n_pts)
}

N_eyes <- ncol(perg_matrix)
t_p50 <- numeric(N_eyes)
t_n95 <- numeric(N_eyes)

span_t <- diff(t_range)
for (i in 1:N_eyes) {
  idx_max <- p50_win[which.max(perg_smooth_values[p50_win, i])]
  p50_val <- time_grid[idx_max]
  
  valid_n95 <- n95_win[time_grid[n95_win] > (p50_val + 0.05 * span_t)]
  if (length(valid_n95) == 0) valid_n95 <- n95_win
  n95_val <- time_grid[valid_n95[which.min(perg_smooth_values[valid_n95, i])]]
  
  # Keep landmarks strictly inside [t_range[1] + 5%, t_range[2] - 5%] and separated
  p50_val <- min(max(p50_val, t_range[1] + 0.05 * span_t), t_range[2] - 0.15 * span_t)
  n95_val <- min(max(n95_val, p50_val + 0.05 * span_t), t_range[2] - 0.05 * span_t)
  
  t_p50[i] <- p50_val
  t_n95[i] <- n95_val
}

ximarks <- cbind(t_p50, t_n95)
x0marks <- c(mean(t_p50), mean(t_n95))
if (x0marks[2] <= x0marks[1] + 0.05 * span_t) {
  x0marks[2] <- min(x0marks[1] + 0.10 * span_t, t_range[2] - 0.05 * span_t)
}

wbasis <- create.bspline.basis(t_range, nbasis = 5, norder = 3,
                               breaks = c(t_range[1], x0marks[1], x0marks[2], t_range[2]))
WfdPar <- fdPar(fd(matrix(0, 5, 1), wbasis), Lfdobj = 2, lambda = 1e-3)

lm_reg <- tryCatch(
  landmarkreg(unregfd = perg_fd, ximarks = ximarks, x0marks = x0marks, WfdPar = WfdPar),
  error = function(e) {
    message("Landmarkreg fallback triggered: ", e$message)
    NULL
  }
)

if (!is.null(lm_reg)) {
  perg_reg_fd <- lm_reg$regfd
} else {
  perg_reg_fd <- perg_fd
}
perg_reg_values <- eval.fd(time_grid, perg_reg_fd)

par(mfrow = c(1, 2))
matplot(time_grid, perg_smooth_values[, 1:40], type = "l", lty = 1, col = rgb(0.2, 0.2, 0.2, 0.35),
        xlab = "Time (ms)", ylab = "Amplitude (uV)", main = "Before Registration (First 40)")
matplot(time_grid, perg_reg_values[, 1:40], type = "l", lty = 1, col = rgb(0, 0.4, 0.8, 0.35),
        xlab = "Time (ms)", ylab = "Amplitude (uV)", main = "After Landmark Registration")
par(mfrow = c(1, 1))

# 6. FUNCTIONAL PCA & VARIMAX ROTATION -----------------------------------------
fpca_res <- pca.fd(perg_reg_fd, nharm = 3)
variance_explained <- fpca_res$varprop * 100
cat("Variance explained by PC1-PC3 (%):", round(variance_explained, 2), "\n")

# VARIMAX rotation for easier temporal interpretation
fpca_rot <- varmx.pca.fd(fpca_res)
cat("Variance explained after VARIMAX (%):", round(fpca_rot$varprop * 100, 2), "\n")

scores <- fpca_res$scores
plot(scores[, 1], scores[, 2],
     col = ifelse(perg_meta$class == "Normal", "blue", "red"),
     pch = 16, xlab = "PC1", ylab = "PC2", main = "FPCA Scores: Normal vs Pathological")
legend("topright", legend = c("Normal", "Pathological"), col = c("blue", "red"), pch = 16)

par(mfrow = c(1, 3))
plot(fpca_rot$harmonics[1], main = "Rotated Harmonic 1")
plot(fpca_rot$harmonics[2], main = "Rotated Harmonic 2")
plot(fpca_rot$harmonics[3], main = "Rotated Harmonic 3")
par(mfrow = c(1, 1))


# 7. FANOVA & SCALAR-ON-FUNCTION REGRESSION ------------------------------------
# 7A. One-way FANOVA: Normal vs Pathological
is_path_num <- as.numeric(perg_meta$class == "Pathological")
Z_list <- list(
  c(rep(1, N_eyes), 0),
  c(1 - is_path_num, 1),
  c(is_path_num, 1)
)
coef_const <- cbind(perg_fd$coefs, matrix(0, nrow(perg_fd$coefs), 1))
perg_const_fd <- fd(coef_const, basis_obj)

beta_par <- fdPar(create.bspline.basis(t_range, nbasis = 15, norder = 4))
fanova_res <- fRegress(perg_const_fd, Z_list, list(beta_par, beta_par, beta_par))

yhat_mat <- eval.fd(time_grid, fanova_res$yhatfdobj)[, 1:N_eyes]
res_mat  <- perg_smooth_values - yhat_mat
SSE_t    <- rowSums(res_mat^2)
SSY_t    <- rowSums((perg_smooth_values - rowMeans(perg_smooth_values))^2)
Fratio_t <- ((SSY_t - SSE_t) / 1) / (SSE_t / (N_eyes - 2))
F_crit   <- qf(0.95, 1, N_eyes - 2)

cat("FANOVA Max F-ratio:", round(max(Fratio_t), 2), "| 95% Critical Value:", round(F_crit, 2), "\n")

plot(time_grid, Fratio_t, type = "l", lwd = 2, col = "purple",
     xlab = "Time (ms)", ylab = "F-ratio(t)", main = "FANOVA Pointwise F-Test")
abline(h = F_crit, col = "red", lty = 2)

# 7. FANOVA & SCALAR-ON-FUNCTION REGRESSION ------------------------------------
# 7A. One-way FANOVA: Normal vs Pathological (numerically stabilized)
is_path_num <- as.numeric(perg_meta$class == "Pathological")
Z_list <- list(
  c(rep(1, N_eyes), 0),
  c(1 - is_path_num, 1),
  c(is_path_num, 1)
)
coef_const <- cbind(perg_fd$coefs, matrix(0, nrow(perg_fd$coefs), 1))
perg_const_fd <- fd(coef_const, basis_obj)

beta_basis_small <- create.bspline.basis(t_range, nbasis = 7, norder = 4)
beta_par_stable  <- fdPar(beta_basis_small, Lfdobj = 2, lambda = 1e-4)

fanova_res <- tryCatch(
  fRegress(perg_const_fd, Z_list, list(beta_par_stable, beta_par_stable, beta_par_stable)),
  error = function(e) {
    message("FANOVA note: ", e$message)
    NULL
  }
)

if (!is.null(fanova_res)) {
  yhat_mat <- eval.fd(time_grid, fanova_res$yhatfdobj)[, 1:N_eyes]
  res_mat  <- perg_smooth_values - yhat_mat
  SSE_t    <- rowSums(res_mat^2)
  SSY_t    <- rowSums((perg_smooth_values - rowMeans(perg_smooth_values))^2)
  Fratio_t <- ((SSY_t - SSE_t) / 1) / pmax(SSE_t / (N_eyes - 2), 1e-12)
  F_crit   <- qf(0.95, 1, N_eyes - 2)
  
  cat("FANOVA Max F-ratio:", round(max(Fratio_t), 2), "| 95% Critical Value:", round(F_crit, 2), "\n")
  
  plot(time_grid, Fratio_t, type = "l", lwd = 2, col = "purple",
       xlab = "Time (ms)", ylab = "F-ratio(t)", main = "FANOVA Pointwise F-Test")
  abline(h = F_crit, col = "red", lty = 2)
} else {
  # Fallback pointwise F-test directly on smoothed curves if fRegress singular
  grp_means <- cbind(
    rowMeans(perg_smooth_values[, !as.logical(is_path_num)]),
    rowMeans(perg_smooth_values[,  as.logical(is_path_num)])
  )
  grp_n <- c(sum(!as.logical(is_path_num)), sum(as.logical(is_path_num)))
  yhat_mat <- cbind(
    matrix(grp_means[, 1], nrow = n_pts, ncol = grp_n[1]),
    matrix(grp_means[, 2], nrow = n_pts, ncol = grp_n[2])
  )
  # Reorder yhat_mat to match perg_meta order
  yhat_ordered <- matrix(0, nrow = n_pts, ncol = N_eyes)
  yhat_ordered[, !as.logical(is_path_num)] <- grp_means[, 1]
  yhat_ordered[,  as.logical(is_path_num)] <- grp_means[, 2]
  SSE_t    <- rowSums((perg_smooth_values - yhat_ordered)^2)
  SSY_t    <- rowSums((perg_smooth_values - rowMeans(perg_smooth_values))^2)
  Fratio_t <- ((SSY_t - SSE_t) / 1) / pmax(SSE_t / (N_eyes - 2), 1e-12)
  F_crit   <- qf(0.95, 1, N_eyes - 2)
  plot(time_grid, Fratio_t, type = "l", lwd = 2, col = "purple",
       xlab = "Time (ms)", ylab = "F-ratio(t)", main = "Pointwise F-Test (Normal vs Pathological)")
  abline(h = F_crit, col = "red", lty = 2)
}

# 7B. Scalar-on-Function Regression: Visual Acuity (logMAR) ~ PERG(t)
valid_va <- which(!is.na(perg_meta$va))
va_y <- perg_meta$va[valid_va]
perg_va_fd <- perg_fd[valid_va]

xfd_va <- list(const = rep(1, length(va_y)), perg = perg_va_fd)
betalist_va <- list(
  const = fdPar(fd(0, create.constant.basis(t_range))),
  perg  = fdPar(create.bspline.basis(t_range, nbasis = 5, norder = 4), Lfdobj = 2, lambda = 1e-2)
)

sof_res <- tryCatch(fRegress(va_y, xfd_va, betalist_va), error = function(e) NULL)
if (!is.null(sof_res)) {
  va_pred <- as.vector(sof_res$yhatfdobj)
  rsq_va  <- 1 - sum((va_y - va_pred)^2) / sum((va_y - mean(va_y))^2)
  cat("Scalar-on-Function Regression (logMAR ~ PERG) R-squared:", round(rsq_va, 4), "\n")
}

# 8. FUNCTIONAL DEPTH & CLUSTERING ---------------------------------------------
# Modified Band Depth (MBD) via fda::boxplot
mbd_box <- boxplot(perg_fd, method = "MBD", main = "Functional Boxplot (MBD)",
                   xlab = "Time (ms)", ylab = "Amplitude (uV)")
mbd_vals <- mbd_box$depth

# Half-Region Depth (Lopez-Pintado & Romo) via ddalpha
perg_fdata <- fdata(t(perg_smooth_values), argvals = time_grid)
perg_dataf <- dataf(perg_fdata, as.list(perg_meta$class))
hr_vals <- sapply(1:N_eyes, function(i) depthf.HR(perg_dataf$dataf[i], perg_dataf$dataf[-i]))

depth_df <- data.frame(class = perg_meta$class, MBD = mbd_vals, HR = hr_vals)
boxplot(MBD ~ class, data = depth_df, col = c("blue", "red"),
        main = "Modified Band Depth: Normal vs Pathological", xlab = "Class", ylab = "MBD")

print(wilcox.test(MBD ~ class, data = depth_df))
print(wilcox.test(HR ~ class, data = depth_df))

# K-means clustering (k = 2) on depth measures
set.seed(123)
km_depth <- kmeans(scale(cbind(mbd_vals, hr_vals)), centers = 2, nstart = 20)$cluster
true_lbl <- as.integer(perg_meta$class == "Pathological") + 1
clust_acc <- max(mean(km_depth == true_lbl), mean((3 - km_depth) == true_lbl))
cat("Depth K-means (k=2) Clustering Accuracy:", round(clust_acc, 4), "\n")


# 9. PERSISTENT HOMOLOGY (TDA) -------------------------------------------------
# 9A. 2D Time-Amplitude Point Clouds + Alpha Complex Persistence (exact ECG script pattern)
normal_cloud <- cbind(scale(time_grid), scale(mean_normal))
path_cloud   <- cbind(scale(time_grid), scale(mean_path))

normal_diag <- alphaComplexDiag(X = normal_cloud, maxdimension = 1, library = "GUDHI", printProgress = FALSE)
path_diag   <- alphaComplexDiag(X = path_cloud,   maxdimension = 1, library = "GUDHI", printProgress = FALSE)

b_dist_2d <- bottleneck(normal_diag[["diagram"]], path_diag[["diagram"]])
cat("2D Alpha-Complex Bottleneck Distance (Mean Normal vs Mean Pathological):", round(b_dist_2d, 4), "\n")

par(mfrow = c(1, 2))
plot(normal_diag[["diagram"]], main = "Alpha Persistence: Normal Mean")
plot(path_diag[["diagram"]],   main = "Alpha Persistence: Pathological Mean")
par(mfrow = c(1, 1))

# 9B. 1D Superlevel-Set Persistence (Professor's birth_death algorithm on curves)
birth_death_1d <- function(y_vec, grid) {
  dy1 <- diff(y_vec)
  max_idx <- which(c(FALSE, dy1[-length(dy1)] > 0 & dy1[-1] <= 0, FALSE))
  min_idx <- which(c(FALSE, dy1[-length(dy1)] < 0 & dy1[-1] >= 0, FALSE))
  if (length(max_idx) == 0) return(data.frame(birth = max(y_vec), death = min(y_vec)))
  
  ord_max <- order(y_vec[max_idx], decreasing = TRUE)
  b_vals <- y_vec[max_idx[ord_max]]
  x_max  <- grid[max_idx[ord_max]]
  d_vals <- rep(min(y_vec), length(b_vals))
  
  if (length(min_idx) > 0) {
    ord_min <- order(y_vec[min_idx], decreasing = TRUE)
    y_min <- y_vec[min_idx[ord_min]]
    x_min <- grid[min_idx[ord_min]]
    xx <- x_max
    for (m in seq_along(y_min)) {
      nbrs <- order(abs(xx - x_min[m]))[1:min(2, length(xx))]
      younger <- max(nbrs)
      older   <- min(nbrs)
      if (b_vals[younger] > y_min[m]) {
        d_vals[younger] <- y_min[m]
        xx[younger] <- -1e6
      } else {
        d_vals[older] <- y_min[m]
        xx[older] <- -1e6
      }
    }
  }
  data.frame(birth = b_vals, death = d_vals)
}

shift_val <- abs(min(perg_smooth_values)) + 1
max_pers_1d <- sapply(1:N_eyes, function(i) {
  pd <- birth_death_1d(perg_smooth_values[, i] + shift_val, time_grid)
  max(pd$birth - pd$death)
})
cat("1D Superlevel Max Persistence Wilcoxon p-value:",
    wilcox.test(max_pers_1d[normal_idx], max_pers_1d[path_idx])$p.value, "\n")


# 10. SAVE ALL FIGURES AS PNGs FOR OVERLEAF ------------------------------------
png("plots/fig1_mean_perg_curves.png", width = 800, height = 600)
plot(time_grid, mean_normal, type = "l", lwd = 2.5, col = "blue",
     ylim = range(c(mean_normal, mean_path)),
     xlab = "Time (ms)", ylab = "Amplitude (uV)", main = "Mean PERG Curves: Normal vs Pathological")
lines(time_grid, mean_path, col = "red", lwd = 2.5)
abline(h = 0, lty = 2)
legend("topright", legend = c("Normal", "Pathological"), col = c("blue", "red"), lwd = 2.5)
dev.off()

png("plots/fig2_landmark_registration.png", width = 1000, height = 450)
par(mfrow = c(1, 2))
matplot(time_grid, perg_smooth_values[, 1:40], type = "l", lty = 1, col = rgb(0.2, 0.2, 0.2, 0.35),
        xlab = "Time (ms)", ylab = "Amplitude (uV)", main = "Before Registration")
matplot(time_grid, perg_reg_values[, 1:40], type = "l", lty = 1, col = rgb(0, 0.4, 0.8, 0.35),
        xlab = "Time (ms)", ylab = "Amplitude (uV)", main = "After Landmark Registration")
par(mfrow = c(1, 1))
dev.off()

png("plots/fig3_fpca_scores.png", width = 800, height = 600)
plot(scores[, 1], scores[, 2],
     col = ifelse(perg_meta$class == "Normal", "blue", "red"),
     pch = 16, xlab = "PC1", ylab = "PC2", main = "FPCA Scores: Normal vs Pathological")
legend("topright", legend = c("Normal", "Pathological"), col = c("blue", "red"), pch = 16)
dev.off()

png("plots/fig4_fpca_varimax_harmonics.png", width = 1000, height = 400)
par(mfrow = c(1, 3))
plot(fpca_rot$harmonics[1], main = "Rotated Harmonic 1")
plot(fpca_rot$harmonics[2], main = "Rotated Harmonic 2")
plot(fpca_rot$harmonics[3], main = "Rotated Harmonic 3")
par(mfrow = c(1, 1))
dev.off()

png("plots/fig5_fanova_ftest.png", width = 800, height = 600)
plot(time_grid, Fratio_t, type = "l", lwd = 2, col = "purple",
     xlab = "Time (ms)", ylab = "F-ratio(t)", main = "FANOVA Pointwise F-Test (Normal vs Pathological)")
abline(h = F_crit, col = "red", lty = 2)
dev.off()

png("plots/fig6_functional_depth.png", width = 1000, height = 450)
par(mfrow = c(1, 2))
boxplot(perg_fd, method = "MBD", main = "Functional Boxplot (MBD)", xlab = "Time (ms)", ylab = "Amplitude (uV)")
boxplot(MBD ~ class, data = depth_df, col = c("blue", "red"), main = "MBD by Clinical Class", xlab = "Class", ylab = "MBD")
par(mfrow = c(1, 1))
dev.off()

png("plots/fig7_persistence_diagrams.png", width = 1000, height = 500)
par(mfrow = c(1, 2))
plot(normal_diag[["diagram"]], main = "Persistence Diagram: Normal PERG")
plot(path_diag[["diagram"]],   main = "Persistence Diagram: Pathological PERG")
par(mfrow = c(1, 1))
dev.off()

cat("\nALL DONE! All 7 PNG plots saved inside /plots.\n")
