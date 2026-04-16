# ============================================================
# 模拟场景 3：Explained Covariance Heterogeneity 的半监督推断
# Monte Carlo 模拟，对应 setting.txt 中 \subsection{Semi-supervised inference}
# 评估结合未标记数据后，点估计 (Bias, ESD, RMSE) 和
# 置信区间 (CR, AW) 的效率增益
# ============================================================

# 加载必要的 R 包（抑制加载时的警告和消息）
suppressWarnings(suppressMessages({
  library(SuperLearner)  # Super Learner 集成学习框架
  library(glmnet)        # Lasso / 弹性网回归
  library(MASS)          # 多元正态分布等统计工具
  library(gam)           # 广义可加模型
  library(nnet)          # 神经网络
  library(doParallel)    # 并行计算后端
  library(foreach)       # 并行循环框架
  library(tvReg)         # 时变系数模型（用于场景 (b) 中 d 的误设定）
  library(openxlsx)      # 写入带 MultiIndex 列名的 Excel 文件
}))

# ============================================================
# 1. 辅助函数定义
# ============================================================

#' Epanechnikov 核函数
#' K(u) = 3/4 * (1 - u^2) * I(|u| <= 1)
#' 参数: u - 标量或向量
#' 返回: 核函数值
epan_kernel <- function(u) {
  0.75 * (1 - u^2) * (abs(u) <= 1)
}

#' Nadaraya-Watson 核回归预测
#' 给定训练数据 (S_train, Y_train)，对新的自变量 S_new 进行核回归预测
#' 参数:
#'   S_train - 训练集自变量（一维）
#'   Y_train - 训练集因变量
#'   S_new   - 需要预测的新自变量
#'   h       - 带宽
#' 返回: 预测值向量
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

#' Silverman 经验法则带宽
#' h = 1.06 * sd(S) * n^{-1/5}
#' 用于 Nadaraya-Watson 核回归的带宽选择
#' 参数: S_train - 训练集自变量
#' 返回: 带宽 h
nw_bandwidth <- function(S_train) {
  1.06 * sd(S_train) * length(S_train)^(-1/5)
}

#' Varying Coefficient Model 估计（使用 tvReg 包）
#' 拟合模型: d(X) = gamma(S)^T * W_arrow，其中 W_arrow = (1, W)^T
#' 参数:
#'   S_train - 训练集 S 值
#'   Z_train - 训练集 Z 值（响应变量）
#'   W_train - 训练集 W 矩阵（不包括 S）
#'   S_pred  - 需要预测的 S 值
#'   W_pred  - 需要预测的 W 矩阵
#' 返回: 预测值向量
tvc_predict <- function(S_train, Z_train, W_train, S_pred, W_pred) {
  W_train_aug <- cbind(1, W_train)
  W_pred_aug <- cbind(1, W_pred)
  p_ncol <- ncol(W_train_aug)
  n_train <- length(Z_train)
  n_pred <- length(S_pred)
  preds <- numeric(n_pred)

  tryCatch({
    colnames_W <- paste0("W", seq_len(p_ncol))
    train_df <- as.data.frame(W_train_aug)
    colnames(train_df) <- colnames_W
    train_df$Z <- Z_train

    fml <- as.formula(paste("Z ~", paste(colnames_W, collapse = " + "), "- 1"))
    tvc_fit <- tvReg::tvlm(fml, data = train_df, z = S_train)
    coef_mat <- tvc_fit$coefficients

    h_tvc <- nw_bandwidth(S_train)
    for (i in seq_len(n_pred)) {
      u <- (S_train - S_pred[i]) / h_tvc
      w <- epan_kernel(u)
      sw <- sum(w)
      if (sw == 0) {
        lm_fit <- lm(Z_train ~ W_train_aug - 1)
        preds[i] <- as.numeric(W_pred_aug[i, ] %*% coef(lm_fit))
      } else {
        gamma_hat_s <- colSums(w * coef_mat) / sw
        preds[i] <- as.numeric(W_pred_aug[i, ] %*% gamma_hat_s)
      }
    }
  }, error = function(e) {
    lm_fit <- lm(Z_train ~ W_train_aug - 1)
    preds <<- as.numeric(W_pred_aug %*% coef(lm_fit))
  })

  return(preds)
}

# ============================================================
# 2. 数据生成函数 (DGP) — 半监督版本
# ============================================================
# 注意: 这些函数不含 set.seed()，由调用方负责种子管理。
# 种子策略（在 run_one_rep_semi 中实现）:
#   1) set.seed(r) → 生成 3000 个标记数据 + 分折（与 simu1/simu2 完全一致）
#   2) set.seed(r + 10^6) → 生成 N_X 个未标记数据 + 未标记数据分折

#' 生成标记数据 - 场景 (a): 所有 nuisance 函数正确设定
#' 不含 set.seed，与 simu1.R 的 generate_data / simu2.R 的 generate_data_scenario_a
#' 在相同 RNG 状态下产生完全一致的数据
#' 参数:
#'   N - 样本量
#'   p - 协变量维数
#' 返回: 包含 S, W, X, Y, Z 的列表
generate_labeled_data_a <- function(N, p) {
  S <- runif(N, -sqrt(3), sqrt(3))
  W <- matrix(NA, nrow = N, ncol = p - 1)
  for (i in seq_len(N)) {
    sd_w <- (5 + S[i]) / 3
    W[i, ] <- rnorm(p - 1, mean = 0, sd = abs(sd_w))
  }
  X <- cbind(S, W)
  beta <- c(1, rep(0.5, p - 1))
  gamma <- c(1, rep(0.3, p - 1))
  gX <- as.numeric(X %*% beta)
  dX <- as.numeric(X %*% gamma)
  eps_Y <- rnorm(N, sd = sqrt(1/2))
  eps_Z <- rnorm(N, sd = sqrt(1/2))
  Y <- gX + eps_Y
  Z <- dX + eps_Z
  return(list(S = S, W = W, X = X, Y = Y, Z = Z))
}

#' 生成标记数据 - 场景 (b): d 错误设定（引入非线性）
#' 不含 set.seed
generate_labeled_data_b <- function(N, p, eta = 0.7) {
  S <- runif(N, -sqrt(3), sqrt(3))
  W <- matrix(NA, nrow = N, ncol = p - 1)
  for (i in seq_len(N)) {
    sd_w <- (5 + S[i]) / 3
    W[i, ] <- rnorm(p - 1, mean = 0, sd = abs(sd_w))
  }
  X <- cbind(S, W)
  beta <- c(1, rep(0.5, p - 1))
  gamma <- c(1, rep(0.3, p - 1))
  gX <- as.numeric(X %*% beta)
  dX_linear <- as.numeric(X %*% gamma)
  dX_nonlinear <- eta * (W[, 1]^2 + sin(W[, 2]))
  dX <- dX_linear + dX_nonlinear
  eps_Y <- rnorm(N, sd = sqrt(1/2))
  eps_Z <- rnorm(N, sd = sqrt(1/2))
  Y <- gX + eps_Y
  Z <- dX + eps_Z
  return(list(S = S, W = W, X = X, Y = Y, Z = Z))
}

#' 生成未标记数据（仅协变量 X，无 Y/Z）
#' 不含 set.seed
generate_unlabeled_data <- function(N_X, p) {
  S <- runif(N_X, -sqrt(3), sqrt(3))
  W <- matrix(NA, nrow = N_X, ncol = p - 1)
  for (i in seq_len(N_X)) {
    sd_w <- (5 + S[i]) / 3
    W[i, ] <- rnorm(p - 1, mean = 0, sd = abs(sd_w))
  }
  X <- cbind(S, W)
  return(list(S = S, W = W, X = X))
}

#' 真实参数值 θ(s) - 场景 (a)
true_theta_a <- function(s, p) {
  (5 + s)^2 / 9 * 0.15 * (p - 1)
}

#' 真实参数值 θ(s) - 场景 (b)
true_theta_b <- function(s, p, eta = 0.7) {
  sigma_sq <- (5 + s)^2 / 9
  sum_beta_gamma <- 0.15 * (p - 1)
  beta_3 <- 0.5
  sigma_sq * sum_beta_gamma + eta * beta_3 * sigma_sq * exp(-sigma_sq / 2)
}

# ============================================================
# 3. 单次模拟重复函数（半监督 CI + PE）
# ============================================================

#' 单次模拟重复：半监督推断
#' 对给定的场景（a）或（b），执行完整的半监督估计和 CI 构建流程
#' 参数:
#'   r        - 重复编号（作为标记数据种子）
#'   N_X      - 未标记样本量
#'   p        - 协变量维数
#'   s_vals   - 评估点集合
#'   scenario - 场景 ("a" 或 "b")
#' 返回: 包含 θ̂(s), se, CI 下/上界的列表
run_one_rep_semi <- function(r, N_X, p, s_vals, scenario) {
  N_labeled <- 3000  # 固定标记样本量 = 3 * N_{Y∩Z} = 3 * 1000
  N_YcapZ <- 1000    # 固定值

  # ============================================================
  # 种子同步策略（确保 N_X=0 时结果与 simu1/simu2 完全一致）:
  #
  # 步骤 1: set.seed(r) → 生成标记数据 → 分折标记数据
  #          （这段 RNG 流与 simu1/simu2 中 set.seed(r) 后的操作完全一致）
  #
  # 步骤 2: 若 N_X > 0, set.seed(r + 10^6) → 生成未标记数据 → 分折未标记数据
  #          （独立的 RNG 流，不影响标记数据部分）
  # ============================================================

  # ---- 步骤 1: set.seed(r), 生成标记数据 + 分折（与 simu1/simu2 一致）----
  set.seed(r)

  if (scenario == "a") {
    dat_lab <- generate_labeled_data_a(N_labeled, p)
  } else {
    dat_lab <- generate_labeled_data_b(N_labeled, p)
  }
  # RNG 状态现在与 simu1/simu2 在数据生成后完全一致

  # 设置缺失指标 T_i 和 R_i（无 RNG 调用）
  T_ind_lab <- rep(0L, N_labeled)
  R_ind_lab <- rep(0L, N_labeled)
  idx_YcapZ <- 1:N_YcapZ
  idx_YbackZ <- (N_YcapZ + 1):(2 * N_YcapZ)
  idx_ZbackY <- (2 * N_YcapZ + 1):N_labeled
  T_ind_lab[idx_YcapZ] <- 1L; R_ind_lab[idx_YcapZ] <- 1L
  T_ind_lab[idx_YbackZ] <- 1L
  R_ind_lab[idx_ZbackY] <- 1L

  # 分折标记数据（在 seed=r 的连续 RNG 流中，与 simu1/simu2 一致）
  M <- 5
  fold_lab <- integer(N_labeled)
  fold_lab[idx_YcapZ] <- sample(rep(1:M, length.out = N_YcapZ))
  fold_lab[idx_YbackZ] <- sample(rep(1:M, length.out = N_YcapZ))
  fold_lab[idx_ZbackY] <- sample(rep(1:M, length.out = N_YcapZ))

  # ---- 步骤 2: 若 N_X > 0, 生成并分折未标记数据 ----
  if (N_X > 0) {
    set.seed(r + 1e6)  # 独立 RNG 流，不影响标记数据部分
    dat_unlab <- generate_unlabeled_data(N_X, p)

    # 合并标记和未标记数据
    S <- c(dat_lab$S, dat_unlab$S)
    W <- rbind(dat_lab$W, dat_unlab$W)
    X <- rbind(dat_lab$X, dat_unlab$X)
    Y <- c(dat_lab$Y, rep(NA, N_X))
    Z <- c(dat_lab$Z, rep(NA, N_X))
    T_ind <- c(T_ind_lab, rep(0L, N_X))
    R_ind <- c(R_ind_lab, rep(0L, N_X))

    # 未标记数据分折（继续 r+10^6 的 RNG 流）
    fold_unlab <- sample(rep(1:M, length.out = N_X))
    fold_all <- c(fold_lab, fold_unlab)

    idx_X <- (N_labeled + 1):(N_labeled + N_X)
  } else {
    S <- dat_lab$S
    W <- dat_lab$W
    X <- dat_lab$X
    Y <- dat_lab$Y
    Z <- dat_lab$Z
    T_ind <- T_ind_lab
    R_ind <- R_ind_lab
    fold_all <- fold_lab
    idx_X <- integer(0)
  }

  N <- N_labeled + N_X

  # 样本量和缩放因子
  N_Y <- 2 * N_YcapZ  # |I^Y| = 2000
  N_Z <- 2 * N_YcapZ  # |I^Z| = 2000
  rho_Y <- N / N_Y     # ρ_Y = N / N_Y（注意: N 包含未标记观测）
  rho_Z <- N / N_Z     # ρ_Z = N / N_Z

  # 索引集
  idx_Y <- which(T_ind == 1)   # I^Y = I^{Y∩Z} ∪ I^{Y\Z}
  idx_Z <- which(R_ind == 1)   # I^Z = I^{Y∩Z} ∪ I^{Z\Y}

  # SuperLearner 算法库: Lasso + OLS + GAM + 神经网络
  SL_lib <- c("SL.glmnet", "SL.lm", "SL.gam", "SL.nnet")

  # 初始化交叉拟合预测值（对所有 N 个观测）
  g_hat <- numeric(N)
  d_hat <- numeric(N)
  mu_hat <- numeric(N)
  nu_hat <- numeric(N)

  # ---- 交叉拟合主循环 ----
  for (m in 1:M) {
    # 第 m 折的全部索引（包括 I^X_m）
    I_m <- which(fold_all == m)
    I_Y_m <- intersect(idx_Y, I_m)
    I_Z_m <- intersect(idx_Z, I_m)

    # 训练集: 排除第 m 折
    train_Y <- setdiff(idx_Y, I_Y_m)  # I^Y \ I^Y_m
    train_Z <- setdiff(idx_Z, I_Z_m)  # I^Z \ I^Z_m

    # ---- 训练 ĝ_m: SuperLearner 拟合 Y ~ X ----
    sl_g <- SuperLearner(Y = Y[train_Y],
                         X = as.data.frame(X[train_Y, , drop = FALSE]),
                         SL.library = SL_lib, family = gaussian(),
                         cvControl = list(V = 5))
    # 对第 m 折所有观测预测（包括未标记观测）
    g_hat[I_m] <- predict(sl_g, newdata = as.data.frame(X[I_m, , drop = FALSE]))$pred

    # ---- 训练 d̂_m ----
    if (scenario == "a") {
      # 场景 (a): 正确设定，用 SuperLearner 拟合 Z ~ X
      sl_d <- SuperLearner(Y = Z[train_Z],
                           X = as.data.frame(X[train_Z, , drop = FALSE]),
                           SL.library = SL_lib, family = gaussian(),
                           cvControl = list(V = 5))
      d_hat[I_m] <- predict(sl_d, newdata = as.data.frame(X[I_m, , drop = FALSE]))$pred
    } else {
      # 场景 (b): 错误设定，用 varying coefficient model
      W_train <- X[train_Z, -1, drop = FALSE]
      W_pred <- X[I_m, -1, drop = FALSE]
      d_hat[I_m] <- tvc_predict(S_train = S[train_Z],
                                Z_train = Z[train_Z],
                                W_train = W_train,
                                S_pred = S[I_m],
                                W_pred = W_pred)
    }

    # ---- 训练 μ̂_m: NW 核回归拟合 Y ~ S ----
    h_mu <- nw_bandwidth(S[train_Y])
    mu_hat[I_m] <- nw_predict(S[train_Y], Y[train_Y], S[I_m], h_mu)

    # ---- 训练 ν̂_m: NW 核回归拟合 Z ~ S ----
    h_nu <- nw_bandwidth(S[train_Z])
    nu_hat[I_m] <- nw_predict(S[train_Z], Z[train_Z], S[I_m], h_nu)
  }

  # ---- 最终核平滑的带宽（基于全部 N 个 S）----
  h_final <- 1.06 * sd(S) * N^(-1/5)

  # ---- 计算伪结果 ψ̂(U_i) ----
  # ψ̂(U_i) = ρ_Y * T_i * {d̂(X_i) - ν̂(S_i)} * {Y_i - ĝ(X_i)}
  #         + ρ_Z * R_i * {ĝ(X_i) - μ̂(S_i)} * {Z_i - d̂(X_i)}
  #         + {ĝ(X_i) - μ̂(S_i)} * {d̂(X_i) - ν̂(S_i)}
  # 注意: 对于未标记观测 T_i=R_i=0，前两项为零，仅第三项有贡献

  # 安全处理 NA（未标记观测的 Y, Z 为 NA）
  Y_safe <- ifelse(is.na(Y), 0, Y)
  Z_safe <- ifelse(is.na(Z), 0, Z)

  psi <- rho_Y * T_ind * (d_hat - nu_hat) * (Y_safe - g_hat) +
         rho_Z * R_ind * (g_hat - mu_hat) * (Z_safe - d_hat) +
         (g_hat - mu_hat) * (d_hat - nu_hat)

  # ---- 计算 V̂(s) 的组成部分 ----
  psi_Y <- (d_hat - nu_hat) * (Y_safe - g_hat)
  psi_Z <- (g_hat - mu_hat) * (Z_safe - d_hat)
  psi_X <- (g_hat - mu_hat) * (d_hat - nu_hat)

  psi_YX <- rho_Y * psi_Y + psi_X   # i ∈ I^Y
  psi_ZX <- rho_Z * psi_Z + psi_X   # i ∈ I^Z
  psi_YcapZ_comb <- rho_Y * psi_Y + rho_Z * psi_Z + psi_X  # i ∈ I^{Y∩Z}

  # ---- 对每个评估点 s 计算 θ̂, V̂, CI ----
  results <- list()

  for (s in s_vals) {
    # 核权重（对所有 N 个观测）
    u_final <- (S - s) / h_final
    K_weights <- epan_kernel(u_final) / h_final

    # 密度估计
    f_hat_S <- sum(K_weights) / N

    # ---- 计算 θ̂(s) ----
    sum_K <- sum(K_weights)
    if (sum_K == 0) {
      theta_hat <- NA; se_hat <- NA; ci_lower <- NA; ci_upper <- NA
    } else {
      theta_hat <- sum(K_weights * psi) / sum_K

      # ---- 计算 V̂(s) 的各组成部分 ----

      # σ̂²_{YX}: 在 I^Y 上
      K_Y <- K_weights[idx_Y]
      sum_K_Y <- sum(K_Y)
      if (sum_K_Y > 0) {
        mhat_YX <- sum(K_Y * psi_YX[idx_Y]) / sum_K_Y
        sigma_sq_YX <- sum(K_Y * (psi_YX[idx_Y] - mhat_YX)^2) / sum_K_Y
        term_YX <- length(idx_YbackZ) * sigma_sq_YX  # N_{Y\Z} * σ̂²_{YX}
      } else {
        term_YX <- 0
      }

      # σ̂²_{ZX}: 在 I^Z 上
      K_Z <- K_weights[idx_Z]
      sum_K_Z <- sum(K_Z)
      if (sum_K_Z > 0) {
        mhat_ZX <- sum(K_Z * psi_ZX[idx_Z]) / sum_K_Z
        sigma_sq_ZX <- sum(K_Z * (psi_ZX[idx_Z] - mhat_ZX)^2) / sum_K_Z
        term_ZX <- length(idx_ZbackY) * sigma_sq_ZX  # N_{Z\Y} * σ̂²_{ZX}
      } else {
        term_ZX <- 0
      }

      # σ̂²_{Y∩Z}: 在 I^{Y∩Z} 上
      K_YcapZ <- K_weights[idx_YcapZ]
      sum_K_YcapZ <- sum(K_YcapZ)
      if (sum_K_YcapZ > 0) {
        mhat_YcapZ <- sum(K_YcapZ * psi_YcapZ_comb[idx_YcapZ]) / sum_K_YcapZ
        sigma_sq_YcapZ <- sum(K_YcapZ * (psi_YcapZ_comb[idx_YcapZ] - mhat_YcapZ)^2) / sum_K_YcapZ
        term_YcapZ <- N_YcapZ * sigma_sq_YcapZ  # N_{Y∩Z} * σ̂²_{Y∩Z}
      } else {
        term_YcapZ <- 0
      }

      # σ̂²_X: 在全部 N 个观测上（包括未标记数据 — 这是半监督的关键！）
      sum_K_all <- sum(K_weights)
      if (sum_K_all > 0) {
        mhat_X <- sum(K_weights * psi_X) / sum_K_all
        sigma_sq_X <- sum(K_weights * (psi_X - mhat_X)^2) / sum_K_all
        term_X <- N_X * sigma_sq_X  # N_X * σ̂²_X
      } else {
        term_X <- 0
      }

      # V̂(s)
      V_hat <- term_YX + term_ZX + term_YcapZ + term_X

      # Σ̂(s) = V̂(s) * ||K||_2^2 / (N^2 * h^q * f̂_S(s))
      K_norm_sq <- 0.6  # ||K||_2^2 = 3/5 for Epanechnikov
      q <- 1
      Sigma_hat <- (V_hat * K_norm_sq) / (N^2 * h_final^q * f_hat_S)

      se_hat <- sqrt(Sigma_hat)

      # 95% 置信区间
      z_alpha_2 <- qnorm(0.975)
      ci_lower <- theta_hat - z_alpha_2 * se_hat
      ci_upper <- theta_hat + z_alpha_2 * se_hat
    }

    results[[paste("s", s, sep = "_")]] <- list(
      theta_hat = theta_hat,
      se_hat = se_hat,
      ci_lower = ci_lower,
      ci_upper = ci_upper
    )
  }

  return(results)
}

# ============================================================
# 4. 主模拟循环
# ============================================================

# 模拟参数设定
N_X_vals <- c(0, 1000, 2000, 4000, 8000, 12000)  # 未标记样本量
p_vals <- c(5, 10, 20)                             # 协变量维数 p
s_vals <- c(0, 0.5, 1.0)                           # 评估点 s
B_sim <- 1000                                       # Monte Carlo 重复次数

# 存储结构: results_semi[[N_X]][[p]][[s]] = 列表
results_semi <- list()

# ---- 注册并行集群: 使用 100 个核心 ----
n_cores <- 100
cat(sprintf("注册 %d 核并行集群...\n", n_cores))
cl <- makeCluster(n_cores)
registerDoParallel(cl)

# 主循环: 遍历所有 (N_X, p) 组合 — 仅场景 (a)
cat("\n========== 场景 (a): 所有 nuisance 正确 ==========\n")

for (N_X in N_X_vals) {
  results_semi[[as.character(N_X)]] <- list()

  for (p in p_vals) {
    cat(sprintf("\n  N_X = %d, p = %d\n", N_X, p))
    start_time <- Sys.time()

    # ---- 并行执行 B_sim 次 Monte Carlo 重复 ----
    rep_results <- foreach(
      r = 1:B_sim,
      .packages = c("SuperLearner", "glmnet", "MASS", "tvReg", "gam", "nnet"),
      .export = c("generate_labeled_data_a", "generate_labeled_data_b",
                  "generate_unlabeled_data",
                  "epan_kernel", "nw_predict", "nw_bandwidth", "tvc_predict",
                  "true_theta_a", "true_theta_b",
                  "run_one_rep_semi"),
      .errorhandling = "pass"
    ) %dopar% {
      run_one_rep_semi(r, N_X, p, s_vals, "a")
    }

    # ---- 收集并行结果 ----
    ci_store <- list()
    for (s in s_vals) {
      ci_store[[as.character(s)]] <- list(
        theta_hats = rep(NA_real_, B_sim),
        ses = rep(NA_real_, B_sim),
        ci_lowers = rep(NA_real_, B_sim),
        ci_uppers = rep(NA_real_, B_sim)
      )
    }

    n_errors <- 0
    for (r in 1:B_sim) {
      rep_res <- rep_results[[r]]
      if (inherits(rep_res, "error") || is.null(rep_res)) {
        n_errors <- n_errors + 1
      } else {
        for (s in s_vals) {
          key <- paste("s", s, sep = "_")
          res <- rep_res[[key]]
          ci_store[[as.character(s)]]$theta_hats[r] <- res$theta_hat
          ci_store[[as.character(s)]]$ses[r] <- res$se_hat
          ci_store[[as.character(s)]]$ci_lowers[r] <- res$ci_lower
          ci_store[[as.character(s)]]$ci_uppers[r] <- res$ci_upper
        }
      }
    }

    # 计算 Bias, ESD, RMSE, CR, AW
    for (s in s_vals) {
      key_s <- as.character(s)
      true_val <- true_theta_a(s, p)

      valid_theta <- ci_store[[key_s]]$theta_hats
      valid_idx <- which(!is.na(valid_theta))
      n_valid <- length(valid_idx)

      if (n_valid > 0) {
        est <- valid_theta[valid_idx]

        # 点估计指标
        bias <- mean(est) - true_val
        esd <- sd(est)
        rmse <- sqrt(bias^2 + esd^2)

        # CI 指标
        ci_lower_valid <- ci_store[[key_s]]$ci_lowers[valid_idx]
        ci_upper_valid <- ci_store[[key_s]]$ci_uppers[valid_idx]
        covers <- (ci_lower_valid <= true_val) & (ci_upper_valid >= true_val)
        coverage_rate <- sum(covers) / n_valid
        avg_width <- mean(ci_upper_valid - ci_lower_valid)
      } else {
        bias <- NA; esd <- NA; rmse <- NA
        coverage_rate <- NA; avg_width <- NA
      }

      ci_store[[key_s]]$bias <- bias
      ci_store[[key_s]]$esd <- esd
      ci_store[[key_s]]$rmse <- rmse
      ci_store[[key_s]]$coverage_rate <- coverage_rate
      ci_store[[key_s]]$avg_width <- avg_width
      ci_store[[key_s]]$n_valid <- n_valid
    }

    elapsed <- round(difftime(Sys.time(), start_time, units = "mins"), 2)
    cat(sprintf("    完成: N_X = %d, p = %d | 耗时 %s 分钟 | 错误 %d 次\n",
                N_X, p, elapsed, n_errors))

    results_semi[[as.character(N_X)]][[as.character(p)]] <- ci_store
  }
}

# ---- 关闭并行集群 ----
stopCluster(cl)
registerDoSEQ()
cat("\n并行集群已关闭。\n")

# ============================================================
# 5. 汇总结果并输出 Excel 文件
# ============================================================

# ---- 辅助函数: 创建带格式的 Excel sheet ----
# 列结构 (PE 表):
#   行: p | s | Metric (Bias/ESD/RMSE) -> 3 × 3 × 3 = 27 行
#   列: N_X (0,1000,2000,4000,8000,12000) -> 6 列
#
# 列结构 (CI 表):
#   行: p | s | Metric (CR/AW) -> 3 × 3 × 2 = 18 行
#   列: 同上

#' 写入半监督 Excel sheet
write_semi_sheet <- function(wb, sheet_name, output_df) {
  addWorksheet(wb, sheet_name)

  n_row_headers <- 3   # p, s, Metric
  n_data_cols <- 6      # N_X 值的数量

  # ---- 写入 2 级列头（第 1-2 行）----
  # 第 1 行: p | s | (空) | N_X (6列合并)
  writeData(wb, sheet_name, "p", startCol = 1, startRow = 1)
  writeData(wb, sheet_name, "s", startCol = 2, startRow = 1)
  writeData(wb, sheet_name, "NX", startCol = 4, startRow = 1)

  # 第 2 行: (空) | (空) | (空) | 0 | 1000 | 2000 | 4000 | 8000 | 12000
  NX_labels <- c("0", "1000", "2000", "4000", "8000", "12000")
  for (i in seq_along(NX_labels)) {
    writeData(wb, sheet_name, NX_labels[i], startCol = 3 + i, startRow = 2)
  }

  # 合并单元格
  mergeCells(wb, sheet_name, cols = 4:9, rows = 1)      # NX 标题
  mergeCells(wb, sheet_name, cols = 1, rows = 1:2)       # p
  mergeCells(wb, sheet_name, cols = 2, rows = 1:2)       # s
  mergeCells(wb, sheet_name, cols = 3, rows = 1:2)       # (Metric 列, 留空或作为间距)

  # ---- 写入数据行（从第 3 行开始）----
  for (i in seq_len(nrow(output_df))) {
    writeData(wb, sheet_name, output_df$p[i], startCol = 1, startRow = 2 + i)
    writeData(wb, sheet_name, output_df$s[i], startCol = 2, startRow = 2 + i)
    writeData(wb, sheet_name, output_df$Metric[i], startCol = 3, startRow = 2 + i)
    for (j in seq_len(n_data_cols)) {
      writeData(wb, sheet_name, output_df[i, n_row_headers + j],
                startCol = n_row_headers + j, startRow = 2 + i)
    }
  }

  # ---- 样式 ----
  header_style <- createStyle(border = "TopBottomLeftRight", borderStyle = "thin",
                              halign = "center", valign = "center", textDecoration = "bold")
  data_style <- createStyle(border = "TopBottomLeftRight", borderStyle = "thin",
                            halign = "center", valign = "center")
  for (row in 1:2) {
    addStyle(wb, sheet_name, header_style, rows = row,
             cols = 1:(n_row_headers + n_data_cols), gridExpand = TRUE)
  }
  n_data <- nrow(output_df)
  if (n_data > 0) {
    addStyle(wb, sheet_name, data_style, rows = 3:(2 + n_data),
             cols = 1:(n_row_headers + n_data_cols), gridExpand = TRUE)
  }
}

# ============================================================
# 5a. 点估计表: semi_supervised_point_estimation.xlsx
# ============================================================
# 行: p × s × Metric(Bias, ESD, RMSE) = 3 × 3 × 3 = 27 行
# 列: N_X(0,1000,2000,4000,8000,12000) = 6 列

pe_rows <- list()
pe_idx <- 0

for (p in p_vals) {
  for (s in s_vals) {
    for (metric in c("Bias", "ESD", "RMSE")) {
      pe_idx <- pe_idx + 1
      row_data <- data.frame(p = p, s = s, Metric = metric, stringsAsFactors = FALSE)

      for (N_X in N_X_vals) {
        store <- results_semi[[as.character(N_X)]][[as.character(p)]][[as.character(s)]]
        if (metric == "Bias") val <- round(store$bias, 4)
        else if (metric == "ESD") val <- round(store$esd, 4)
        else val <- round(store$rmse, 4)

        col_name <- paste0("NX_", N_X)
        row_data[[col_name]] <- val
      }
      pe_rows[[pe_idx]] <- row_data
    }
  }
}

pe_df <- do.call(rbind, pe_rows)
rownames(pe_df) <- NULL

wb_pe <- createWorkbook()
write_semi_sheet(wb_pe, "Results", pe_df)
pe_output <- "/home/shaolx/Project 13 LCOV with DaiGuorong/semi_supervised_point_estimation.xlsx"
saveWorkbook(wb_pe, pe_output, overwrite = TRUE)
cat(sprintf("\n点估计结果已保存至: %s\n", pe_output))

# ============================================================
# 5b. 置信区间表: semi_supervised_confidence_intervals.xlsx
# ============================================================
# 行: p × s × Metric(CR, AW) = 3 × 3 × 2 = 18 行
# 列: 同上

ci_rows <- list()
ci_idx <- 0

for (p in p_vals) {
  for (s in s_vals) {
    for (metric in c("CR", "AW")) {
      ci_idx <- ci_idx + 1
      row_data <- data.frame(p = p, s = s, Metric = metric, stringsAsFactors = FALSE)

      for (N_X in N_X_vals) {
        store <- results_semi[[as.character(N_X)]][[as.character(p)]][[as.character(s)]]
        if (metric == "CR") val <- round(store$coverage_rate, 4)
        else val <- round(store$avg_width, 4)

        col_name <- paste0("NX_", N_X)
        row_data[[col_name]] <- val
      }
      ci_rows[[ci_idx]] <- row_data
    }
  }
}

ci_df <- do.call(rbind, ci_rows)
rownames(ci_df) <- NULL

wb_ci <- createWorkbook()
write_semi_sheet(wb_ci, "Results", ci_df)
ci_output <- "/home/shaolx/Project 13 LCOV with DaiGuorong/semi_supervised_confidence_intervals.xlsx"
saveWorkbook(wb_ci, ci_output, overwrite = TRUE)
cat(sprintf("置信区间结果已保存至: %s\n", ci_output))

cat("半监督推断模拟完成。\n")
