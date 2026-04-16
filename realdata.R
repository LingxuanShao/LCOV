# ============================================================
# 实证数据分析：Explained Covariance Heterogeneity
# 数据: Raw_Financial_Data.RDS（全球金融指标收益率）
# Y = GSPC (S&P 500), Z = DJI (Dow Jones), S = VIX
# W: 除 Y/Z/S 外的所有指标
# Y, Z 先标准化为均值 0、方差 1
# ============================================================

# 加载必要的 R 包
suppressWarnings(suppressMessages({
  library(SuperLearner)  # Super Learner 集成学习框架
  library(glmnet)        # Lasso / 弹性网回归
  library(gam)           # 广义可加模型
  library(nnet)          # 神经网络
  library(openxlsx)      # Excel 输出
}))

# ============================================================
# 1. 辅助函数定义
# ============================================================

#' Epanechnikov 核函数
#' K(u) = 3/4 * (1 - u^2) * I(|u| <= 1)
epan_kernel <- function(u) {
  0.75 * (1 - u^2) * (abs(u) <= 1)
}

#' Nadaraya-Watson 核回归预测
#' 参数: S_train, Y_train, S_new, h (带宽)
nw_predict <- function(S_train, Y_train, S_new, h) {
  n_new <- length(S_new)
  preds <- numeric(n_new)
  for (i in seq_len(n_new)) {
    u <- (S_train - S_new[i]) / h
    w <- epan_kernel(u)
    sw <- sum(w)
    if (sw == 0) {
      preds[i] <- NA
    } else {
      preds[i] <- sum(w * Y_train) / sw
    }
  }
  return(preds)
}

#' Silverman 经验法则带宽: h = 1.06 * sd(S) * n^{-1/5}
nw_bandwidth <- function(S_train) {
  1.06 * sd(S_train) * length(S_train)^(-1/5)
}

# ============================================================
# 2. 数据读取与变量定义
# ============================================================

cat("========== 读取数据 ==========\n")
dat_raw <- readRDS("/home/shaolx/Project 13 LCOV with DaiGuorong/Raw_Financial_Data.RDS")
cat(sprintf("数据维度: %d × %d\n", nrow(dat_raw), ncol(dat_raw)))

# 变量映射
Y_raw <- dat_raw[, "GSPC"]   # S&P 500 收益率
Z_raw <- dat_raw[, "DJI"]    # Dow Jones 收益率
S <- dat_raw[, "VIX"]        # VIX 变化率（用作条件变量）
N <- length(Y_raw)

# ---- 标准化 Y, Z: 均值 0, 方差 1 ----
Y <- (Y_raw - mean(Y_raw)) / sd(Y_raw)
Z <- (Z_raw - mean(Z_raw)) / sd(Z_raw)

cat(sprintf("样本量 N = %d\n", N))
cat(sprintf("Y (GSPC) 标准化前: mean=%.4f, sd=%.4f\n", mean(Y_raw), sd(Y_raw)))
cat(sprintf("Z (DJI)  标准化前: mean=%.4f, sd=%.4f\n", mean(Z_raw), sd(Z_raw)))
cat(sprintf("Y 标准化后: mean=%.6f, sd=%.6f\n", mean(Y), sd(Y)))
cat(sprintf("Z 标准化后: mean=%.6f, sd=%.6f\n", mean(Z), sd(Z)))
cat(sprintf("VIX (S) 范围: [%.2f, %.2f]\n", min(S), max(S)))

# 评估点 s: VIX 的 5k% 分位数，k = 1, ..., 19
s_probs <- seq(0.05, 0.95, by = 0.05)
s_vals <- quantile(S, probs = s_probs)
cat(sprintf("评估点: %d 个 (5%%, 10%%, ..., 95%% 分位数)\n", length(s_vals)))

# ---- 定义 W: 除 Y/Z/S 外的所有指标 ----
all_cols <- colnames(dat_raw)
exclude_YZS <- c("GSPC", "DJI", "VIX")
W_cols <- setdiff(all_cols, exclude_YZS)

cat(sprintf("\nW (全指标): %d 个变量\n", length(W_cols)))

# ============================================================
# 3. 主分析函数
# ============================================================

#' 执行 Explained Covariance Heterogeneity 分析
#' 对完全观测数据 (T_i = R_i = 1 for all i) 进行去偏估计和置信区间构建
#' 参数:
#'   Y       - 响应变量 Y (GSPC)
#'   Z       - 响应变量 Z (DJI)
#'   S       - 条件变量 (VIX)
#'   W       - 协变量矩阵
#'   s_vals  - 评估点
#'   seed    - 随机种子
#'   M       - 交叉拟合折数
#' 返回: data.frame，每行对应一个 s 值，含 theta_hat, theta_CI_lower, theta_CI_upper,
#'       zeta_hat, zeta_CI_lower, zeta_CI_upper, NA_reason
run_analysis <- function(Y, Z, S, W, s_vals, seed = 2024, M = 5) {

  set.seed(seed)
  N <- length(Y)

  # 完全观测: T_i = R_i = 1, rho_Y = rho_Z = 1
  rho_Y <- 1
  rho_Z <- 1

  # 构造协变量矩阵 X = (S, W)
  X <- cbind(S, W)
  p <- ncol(X)

  # ---- M 折交叉拟合 ----
  fold_all <- sample(rep(1:M, length.out = N))

  # SuperLearner 算法库
  SL_lib <- c("SL.glmnet", "SL.lm", "SL.gam", "SL.nnet")

  # 初始化交叉拟合预测值
  g_hat  <- numeric(N)
  d_hat  <- numeric(N)
  mu_hat <- numeric(N)
  nu_hat <- numeric(N)

  cat("  交叉拟合 (M=5):")
  for (m in 1:M) {
    cat(sprintf(" fold %d", m))
    I_m    <- which(fold_all == m)
    train  <- which(fold_all != m)

    # ĝ: SuperLearner 拟合 Y ~ X
    sl_g <- SuperLearner(Y = Y[train],
                         X = as.data.frame(X[train, , drop = FALSE]),
                         SL.library = SL_lib, family = gaussian(),
                         cvControl = list(V = 5))
    g_hat[I_m] <- predict(sl_g, newdata = as.data.frame(X[I_m, , drop = FALSE]))$pred

    # d̂: SuperLearner 拟合 Z ~ X
    sl_d <- SuperLearner(Y = Z[train],
                         X = as.data.frame(X[train, , drop = FALSE]),
                         SL.library = SL_lib, family = gaussian(),
                         cvControl = list(V = 5))
    d_hat[I_m] <- predict(sl_d, newdata = as.data.frame(X[I_m, , drop = FALSE]))$pred

    # μ̂: NW 核回归拟合 Y ~ S (g(X) 的条件均值)
    h_mu <- nw_bandwidth(S[train])
    mu_hat[I_m] <- nw_predict(S[train], Y[train], S[I_m], h_mu)

    # ν̂: NW 核回归拟合 Z ~ S (d(X) 的条件均值)
    h_nu <- nw_bandwidth(S[train])
    nu_hat[I_m] <- nw_predict(S[train], Z[train], S[I_m], h_nu)
  }
  cat(" 完成\n")

  # ---- 最终核平滑带宽 ----
  h_final <- 1.06 * sd(S) * N^(-1/5)

  # ---- 计算伪结果 ψ̂(U_i) ----
  # 完全观测情形 (T_i=R_i=1, rho_Y=rho_Z=1):
  # ψ̂(U_i) = {d̂(X_i) - ν̂(S_i)} * {Y_i - ĝ(X_i)}
  #         + {ĝ(X_i) - μ̂(S_i)} * {Z_i - d̂(X_i)}
  #         + {ĝ(X_i) - μ̂(S_i)} * {d̂(X_i) - ν̂(S_i)}
  psi_Y <- (d_hat - nu_hat) * (Y - g_hat)
  psi_Z <- (g_hat - mu_hat) * (Z - d_hat)
  psi_X <- (g_hat - mu_hat) * (d_hat - nu_hat)

  psi <- rho_Y * psi_Y + rho_Z * psi_Z + psi_X

  # psi_YcapZ = rho_Y * psi_Y + rho_Z * psi_Z + psi_X（完全观测时即为 psi）
  psi_YcapZ <- psi

  # ---- 计算 φ̂(U_i) 和 η̂(U_i) 用于协相关系数 ζ̂(s) ----
  # φ̂(U_i) = 2 ρ_Y T_i {ĝ(X_i) - μ̂(S_i)} {Y_i - ĝ(X_i)} + {ĝ(X_i) - μ̂(S_i)}²
  # η̂(U_i) = 2 ρ_Z R_i {d̂(X_i) - ν̂(S_i)} {Z_i - d̂(X_i)} + {d̂(X_i) - ν̂(S_i)}²
  # 完全观测 (T_i=R_i=1, ρ_Y=ρ_Z=1) 下:
  phi_hat <- 2 * (g_hat - mu_hat) * (Y - g_hat) + (g_hat - mu_hat)^2
  eta_hat <- 2 * (d_hat - nu_hat) * (Z - d_hat) + (d_hat - nu_hat)^2

  # 处理 NA：记录
  n_na_psi <- sum(is.na(psi))
  n_na_phi <- sum(is.na(phi_hat))
  n_na_eta <- sum(is.na(eta_hat))
  if (n_na_psi > 0 || n_na_phi > 0 || n_na_eta > 0) {
    cat(sprintf("  注意: psi NA=%d, phi NA=%d, eta NA=%d (核回归边界效应)\n",
                n_na_psi, n_na_phi, n_na_eta))
  }

  # ---- 对每个评估点 s 计算 θ̂, ζ̂ 及其 CI ----
  results <- data.frame(
    s = numeric(0),
    theta_hat = numeric(0),
    theta_CI_lower = numeric(0),
    theta_CI_upper = numeric(0),
    zeta_hat = numeric(0),
    zeta_CI_lower = numeric(0),
    zeta_CI_upper = numeric(0),
    NA_reason = character(0),
    stringsAsFactors = FALSE
  )

  K_norm_sq <- 0.6  # Epanechnikov: ∫K(u)²du = 3/5
  z_alpha <- qnorm(0.975)

  for (s in s_vals) {
    # 核权重（使用所有观测）
    u_final <- (S - s) / h_final
    K_weights <- epan_kernel(u_final) / h_final
    n_in_window <- sum(K_weights > 0)

    # 在核窗口内的有效观测（psi, phi, eta 均非 NA 且核权重 > 0）
    usable <- which(!is.na(psi) & !is.na(phi_hat) & !is.na(eta_hat) & K_weights > 0)
    sum_K_usable <- sum(K_weights[usable])

    na_row <- data.frame(
      s = s, theta_hat = NA, theta_CI_lower = NA, theta_CI_upper = NA,
      zeta_hat = NA, zeta_CI_lower = NA, zeta_CI_upper = NA,
      NA_reason = "")

    if (n_in_window == 0) {
      na_row$NA_reason <- sprintf("核窗口 [%.4f, %.4f] 内无任何观测 (h=%.4f)",
                                  s - h_final, s + h_final, h_final)
      results <- rbind(results, na_row)
      cat(sprintf("  s=%.4f: NA — 核窗口内无观测\n", s))
      next
    }

    if (sum_K_usable == 0) {
      na_row$NA_reason <- sprintf("核窗口内 %d 个观测的伪结果全为 NA (交叉拟合 NW 边界效应)",
                                  n_in_window)
      results <- rbind(results, na_row)
      cat(sprintf("  s=%.4f: NA — 窗口内 %d 观测但伪结果全 NA\n", s, n_in_window))
      next
    }

    # ---- θ̂(s) ----
    N_eff <- N
    f_hat_S <- sum_K_usable / N_eff
    theta_s <- sum(K_weights[usable] * psi[usable]) / sum_K_usable

    # θ̂(s) 的方差和 CI
    mhat_psi <- theta_s
    sigma_sq_psi <- sum(K_weights[usable] * (psi[usable] - mhat_psi)^2) / sum_K_usable
    V_theta <- N_eff * sigma_sq_psi
    Sigma_theta <- V_theta * K_norm_sq / (N_eff^2 * h_final * f_hat_S)
    se_theta <- sqrt(Sigma_theta)
    theta_ci_lower <- theta_s - z_alpha * se_theta
    theta_ci_upper <- theta_s + z_alpha * se_theta

    # ---- θ̂_Y(s) 和 θ̂_Z(s) ----
    theta_Y_s <- sum(K_weights[usable] * phi_hat[usable]) / sum_K_usable
    theta_Z_s <- sum(K_weights[usable] * eta_hat[usable]) / sum_K_usable

    # ---- ζ̂(s) = θ̂(s) / sqrt(θ̂_Y(s) * θ̂_Z(s)) ----
    if (theta_Y_s <= 0 || theta_Z_s <= 0) {
      # θ̂_Y 或 θ̂_Z 非正，ζ̂ 无法计算
      results <- rbind(results, data.frame(
        s = s, theta_hat = theta_s,
        theta_CI_lower = theta_ci_lower, theta_CI_upper = theta_ci_upper,
        zeta_hat = NA, zeta_CI_lower = NA, zeta_CI_upper = NA,
        NA_reason = sprintf("theta_Y_hat=%.4f 或 theta_Z_hat=%.4f 非正，无法计算 zeta",
                            theta_Y_s, theta_Z_s)))
      cat(sprintf("  s=%.4f: zeta NA — theta_Y=%.4f, theta_Z=%.4f\n", s, theta_Y_s, theta_Z_s))
      next
    }

    zeta_s <- theta_s / sqrt(theta_Y_s * theta_Z_s)

    # ---- ζ̂ 的方差估计 (delta method, pooled second moment) ----
    # ω̂_s(U_i) = ψ̂(U_i) / sqrt(θ̂_Y θ̂_Z) - ζ̂(s)/2 * {φ̂(U_i)/θ̂_Y + η̂(U_i)/θ̂_Z}
    denom_YZ <- sqrt(theta_Y_s * theta_Z_s)
    omega_usable <- psi[usable] / denom_YZ -
      (zeta_s / 2) * (phi_hat[usable] / theta_Y_s + eta_hat[usable] / theta_Z_s)

    # σ̂²_ζ(s) = {N f̂_S(s)}^{-2} Σ {K_h(S_i - s) ω̂_s(U_i)}²
    Sigma_zeta <- sum((K_weights[usable] * omega_usable)^2) / (N_eff * f_hat_S)^2
    se_zeta <- sqrt(Sigma_zeta)

    zeta_ci_lower <- max(zeta_s - z_alpha * se_zeta, -1)
    zeta_ci_upper <- min(zeta_s + z_alpha * se_zeta,  1)

    results <- rbind(results, data.frame(
      s = s, theta_hat = theta_s,
      theta_CI_lower = theta_ci_lower, theta_CI_upper = theta_ci_upper,
      zeta_hat = zeta_s,
      zeta_CI_lower = zeta_ci_lower, zeta_CI_upper = zeta_ci_upper,
      NA_reason = "没有NA"
    ))
  }

  return(results)
}

# ============================================================
# 4. 运行分析
# ============================================================

cat("\n========== 开始实证分析 ==========\n")
cat(sprintf("W (全指标): %d 变量\n", length(W_cols)))

W_mat <- dat_raw[, W_cols, drop = FALSE]
start_time <- Sys.time()

res <- run_analysis(Y = Y, Z = Z, S = S, W = W_mat,
                    s_vals = s_vals, seed = 2024, M = 5)

elapsed <- round(difftime(Sys.time(), start_time, units = "mins"), 2)
cat(sprintf("  耗时: %s 分钟\n", elapsed))
cat("  结果:\n")
print(res)

# ============================================================
# 5. 汇总结果并输出 Excel
# ============================================================

cat("\n========== 输出结果 ==========\n")

# 分位数标签（使用小数格式，与文章主体一致）
q_labels <- s_probs

output_df <- data.frame(
  Quantile = q_labels,
  Value = round(as.numeric(s_vals), 4),
  Cov_PE = round(res$theta_hat, 4),
  Cov_LB = round(res$theta_CI_lower, 4),
  Cov_UB = round(res$theta_CI_upper, 4),
  Corr_PE = round(res$zeta_hat, 4),
  Corr_LB = round(res$zeta_CI_lower, 4),
  Corr_UB = round(res$zeta_CI_upper, 4),
  stringsAsFactors = FALSE
)

# ---- 写入 Excel（2 级 MultiIndex 列头，与文章主体 Table 格式一致）----
wb <- createWorkbook()
addWorksheet(wb, "Real_Data_Results")

# ---- 第 1 行: 顶级列头 ----
writeData(wb, "Real_Data_Results", "s", startCol = 1, startRow = 1)
writeData(wb, "Real_Data_Results", "Covariance", startCol = 3, startRow = 1)
writeData(wb, "Real_Data_Results", "Correlation Coefficient", startCol = 6, startRow = 1)

# ---- 第 2 行: 子列头 ----
writeData(wb, "Real_Data_Results", "Quantile", startCol = 1, startRow = 2)
writeData(wb, "Real_Data_Results", "Value", startCol = 2, startRow = 2)
writeData(wb, "Real_Data_Results", "PE", startCol = 3, startRow = 2)
writeData(wb, "Real_Data_Results", "LB", startCol = 4, startRow = 2)
writeData(wb, "Real_Data_Results", "UB", startCol = 5, startRow = 2)
writeData(wb, "Real_Data_Results", "PE", startCol = 6, startRow = 2)
writeData(wb, "Real_Data_Results", "LB", startCol = 7, startRow = 2)
writeData(wb, "Real_Data_Results", "UB", startCol = 8, startRow = 2)

# 合并单元格
mergeCells(wb, "Real_Data_Results", cols = 1:2, rows = 1)   # s
mergeCells(wb, "Real_Data_Results", cols = 3:5, rows = 1)   # Covariance
mergeCells(wb, "Real_Data_Results", cols = 6:8, rows = 1)   # Correlation Coefficient

# ---- 写入数据行（从第 3 行开始）----
for (i in seq_len(nrow(output_df))) {
  for (j in seq_len(ncol(output_df))) {
    writeData(wb, "Real_Data_Results", output_df[i, j], startCol = j, startRow = 2 + i)
  }
}

# ---- 样式设置 ----
header_style <- createStyle(border = "TopBottomLeftRight", borderStyle = "thin",
                            halign = "center", valign = "center", textDecoration = "bold")
data_style <- createStyle(border = "TopBottomLeftRight", borderStyle = "thin",
                          halign = "center", valign = "center", numFmt = "0.0000")

n_cols <- 8
addStyle(wb, "Real_Data_Results", header_style, rows = 1:2, cols = 1:n_cols, gridExpand = TRUE)
for (row in 3:(2 + nrow(output_df))) {
  addStyle(wb, "Real_Data_Results", data_style, rows = row, cols = 1:n_cols, gridExpand = TRUE)
}

setColWidths(wb, "Real_Data_Results", cols = 1:n_cols, widths = "auto")

# 保存
output_path <- "/home/shaolx/Project 13 LCOV with DaiGuorong/realdata_results.xlsx"
saveWorkbook(wb, output_path, overwrite = TRUE)

cat(sprintf("\n结果已保存至: %s\n", output_path))
cat("实证分析完成。\n")
