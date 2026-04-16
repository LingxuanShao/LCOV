# ============================================================
# 模拟场景 1：Explained Covariance Heterogeneity 的点估计
# Monte Carlo 模拟，对应 setting.txt 中 \subsection{Point estimation}
# 比较去偏估计器 θ̂(s) 与朴素估计器 θ̂_NAI(s) 的表现
# ============================================================

# 加载必要的 R 包（抑制加载时的警告和消息）
suppressWarnings(suppressMessages({
  library(SuperLearner)  # Super Learner 集成学习框架
  library(glmnet)        # Lasso / 弹性网回归
  library(MASS)          # 多元正态分布等统计工具
  library(gam)           # 广义可加模型
  library(nnet)          # 神经网络
  library(openxlsx)      # 写入带 MultiIndex 列名的 Excel 文件
  library(doParallel)    # 并行计算后端
  library(foreach)       # 并行循环框架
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
      # 如果核权重之和为零，说明该点没有邻近观测，返回 NA
      preds[i] <- NA
    } else {
      # NW 估计: ŷ(s) = Σ K_h(S_i - s) * Y_i / Σ K_h(S_i - s)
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

#' 数据生成函数 (DGP)
#' 按照 setting.txt 中 "Data generating process" 段落生成模拟数据
#' 参数:
#'   N - 总样本量
#'   p - 协变量维数 (X = (S, W_2, ..., W_p))
#' 返回: 包含 S, W, X, Y, Z, gX, dX 的列表
generate_data <- function(N, p) {
  # S ~ Uniform(-√3, √3)，使得 E[S]=0, Var(S)=1
  S <- runif(N, -sqrt(3), sqrt(3))

  # W | S=s ~ N(0, (5+s)^2/9 * I_{p-1})
  # W_j 条件独立，方差为 (5+s)^2/9
  W <- matrix(NA, nrow = N, ncol = p - 1)
  for (i in seq_len(N)) {
    sd_w <- (5 + S[i]) / 3  # 条件标准差 = (5+s)/3
    W[i, ] <- rnorm(p - 1, mean = 0, sd = abs(sd_w))
  }

  # 协变量矩阵 X = (S, W_2, ..., W_p)
  X <- cbind(S, W)

  # 回归系数: β_1=1, β_j=0.5 (j>=2); γ_1=1, γ_j=0.3 (j>=2)
  beta <- c(1, rep(0.5, p - 1))
  gamma <- c(1, rep(0.3, p - 1))

  # 真实回归函数:
  # g(X) = β_1*S + Σ_{j=2}^p β_j*W_j
  # d(X) = γ_1*S + Σ_{j=2}^p γ_j*W_j
  gX <- X %*% beta
  dX <- X %*% gamma

  # 响应变量: Y = g(X) + ε_Y, Z = d(X) + ε_Z, 其中 ε_Y, ε_Z ~ N(0, 1/2) 独立
  eps_Y <- rnorm(N, sd = sqrt(1/2))
  eps_Z <- rnorm(N, sd = sqrt(1/2))
  Y <- as.numeric(gX + eps_Y)
  Z <- as.numeric(dX + eps_Z)

  return(list(S = S, W = W, X = X, Y = Y, Z = Z, gX = as.numeric(gX), dX = as.numeric(dX)))
}

#' 真实参数值 θ(s)
#' θ(s) = (5+s)^2/9 * Σ_{j=2}^p β_j*γ_j = (5+s)^2/9 * 0.15*(p-1)
#' 其中 β_j*γ_j = 0.5*0.3 = 0.15 对 j=2,...,p
#' 参数:
#'   s - 评估点
#'   p - 协变量维数
#' 返回: θ(s) 的真实值
true_theta <- function(s, p) {
  (5 + s)^2 / 9 * 0.15 * (p - 1)
}

# ============================================================
# 2. 非优化版本的单次重复函数（未被主模拟调用，仅供参考）
# ============================================================

#' 单次模拟重复（非优化版本）
#' 对每个 NE 设定单独训练 SuperLearner，计算量较大
#' 参数:
#'   r           - 随机种子（重复编号）
#'   N_YcapZ     - I^{Y∩Z} 的大小
#'   p           - 协变量维数
#'   s_vals      - 评估点集合
#'   ne_settings - NE 设定集合 (i)-(iii)
#' 返回: 各 (NE, s) 组合下 θ̂ 和 θ̂_NAI 的估计值列表
run_one_rep <- function(r, N_YcapZ, p, s_vals, ne_settings) {
  set.seed(r)  # 固定随机种子，保证可重复性

  # 样本量关系: N_{Y\Z} = N_{Z\Y} = N_{Y∩Z}
  # N_Y = N_Z = 2*N_{Y∩Z}, N = 3*N_{Y∩Z}
  N <- 3 * N_YcapZ

  # 生成完整数据
  dat <- generate_data(N, p)
  S <- dat$S
  X <- dat$X
  Y <- dat$Y
  Z <- dat$Z

  # 设置缺失指标 T_i 和 R_i
  # T_i=1 表示 Y_i 被观测, R_i=1 表示 Z_i 被观测
  T_ind <- rep(0, N)
  R_ind <- rep(0, N)
  # 前 N_{Y∩Z} 个: T=1, R=1 (Y 和 Z 都被观测)
  idx_YcapZ <- 1:N_YcapZ
  T_ind[idx_YcapZ] <- 1
  R_ind[idx_YcapZ] <- 1
  # 接下来 N_{Y\Z} 个: T=1, R=0 (仅 Y 被观测)
  idx_YbackZ <- (N_YcapZ + 1):(2 * N_YcapZ)
  T_ind[idx_YbackZ] <- 1
  R_ind[idx_YbackZ] <- 0
  # 最后 N_{Z\Y} 个: T=0, R=1 (仅 Z 被观测)
  idx_ZbackY <- (2 * N_YcapZ + 1):N
  T_ind[idx_ZbackY] <- 0
  R_ind[idx_ZbackY] <- 1

  # 缩放因子: ρ_Y = N/N_Y, ρ_Z = N/N_Z
  N_Y <- 2 * N_YcapZ
  N_Z <- 2 * N_YcapZ
  rho_Y <- N / N_Y
  rho_Z <- N / N_Z

  # ---- 交叉拟合: M = 5 折 ----
  M <- 5

  # 分别对 I^{Y∩Z}, I^{Y\Z}, I^{Z\Y} 随机分为 M 份
  fold_YcapZ <- sample(rep(1:M, length.out = N_YcapZ))
  fold_YbackZ <- sample(rep(1:M, length.out = length(idx_YbackZ)))
  fold_ZbackY <- sample(rep(1:M, length.out = length(idx_ZbackY)))

  # 将折标签分配给所有观测
  fold_all <- integer(N)
  fold_all[idx_YcapZ] <- fold_YcapZ
  fold_all[idx_YbackZ] <- fold_YbackZ
  fold_all[idx_ZbackY] <- fold_ZbackY

  # 初始化交叉拟合预测值的存储
  g_hat <- numeric(N)
  d_hat_list <- list()   # 按 NE 设定分别存储 d̂
  mu_hat_list <- list()  # 按 NE 设定分别存储 μ̂
  nu_hat <- numeric(N)   # ν̂ 在所有 NE 设定中相同

  # 为每种 NE 设定初始化存储空间
  for (ne in ne_settings) {
    d_hat_list[[ne]] <- numeric(N)
    mu_hat_list[[ne]] <- numeric(N)
  }

  # 计算 I^Y 和 I^Z 的索引
  idx_Y <- which(T_ind == 1)  # I^Y = I^{Y∩Z} ∪ I^{Y\Z}
  idx_Z <- which(R_ind == 1)  # I^Z = I^{Y∩Z} ∪ I^{Z\Y}

  # SuperLearner 算法库: Lasso + OLS + GAM + 神经网络
  SL_lib <- c("SL.glmnet", "SL.lm", "SL.gam", "SL.nnet")

  # 交叉拟合主循环
  for (m in 1:M) {
    # 第 m 折的所有观测索引
    I_m <- which(fold_all == m)
    # 第 m 折中 Y 被观测的索引: I^Y_m = I^{Y∩Z}_m ∪ I^{Y\Z}_m
    I_Y_m <- intersect(idx_Y, I_m)
    # 第 m 折中 Z 被观测的索引: I^Z_m = I^{Y∩Z}_m ∪ I^{Z\Y}_m
    I_Z_m <- intersect(idx_Z, I_m)

    # 训练集: 排除第 m 折
    train_Y <- setdiff(idx_Y, I_Y_m)  # I^Y \ I^Y_m
    train_Z <- setdiff(idx_Z, I_Z_m)  # I^Z \ I^Z_m

    # ---- 训练 ĝ_m: 用 SuperLearner 拟合 Y ~ X，训练集为 I^Y \ I^Y_m ----
    X_train_Y <- as.data.frame(X[train_Y, , drop = FALSE])
    Y_train_Y <- Y[train_Y]
    sl_g <- SuperLearner(Y = Y_train_Y, X = X_train_Y, SL.library = SL_lib,
                         family = gaussian(), cvControl = list(V = 5))
    # 对第 m 折所有观测进行预测
    g_hat[I_m] <- predict(sl_g, newdata = as.data.frame(X[I_m, , drop = FALSE]))$pred

    # ---- 训练 ν̂_m: 用 NW 核回归拟合 Z ~ S，训练集为 I^Z \ I^Z_m ----
    S_train_Z <- S[train_Z]
    Z_train_Z <- Z[train_Z]
    h_nu <- nw_bandwidth(S_train_Z)
    nu_hat[I_m] <- nw_predict(S_train_Z, Z_train_Z, S[I_m], h_nu)

    # ---- 按 NE 设定训练 d̂_m 和 μ̂_m ----
    # NE 映射（与 LCOV11 Table nuisance_estimation 一致）:
    #   (i):  d̂=SL✓, μ̂=KS✓
    #   (ii): d̂=1✗,  μ̂=KS✓
    #   (iii):d̂=1✗,  μ̂=1✗
    for (ne in ne_settings) {
      # d̂ 的训练
      if (ne %in% c("ii", "iii")) {
        # NE (ii) 和 (iii): d̂ 误设为常数 1
        d_hat_list[[ne]][I_m] <- 1
      } else {
        # NE (i): d̂ 正确，用 SuperLearner 拟合 Z ~ X
        X_train_Z <- as.data.frame(X[train_Z, , drop = FALSE])
        Z_train_Z_sl <- Z[train_Z]
        sl_d <- SuperLearner(Y = Z_train_Z_sl, X = X_train_Z, SL.library = SL_lib,
                             family = gaussian(), cvControl = list(V = 5))
        d_hat_list[[ne]][I_m] <- predict(sl_d, newdata = as.data.frame(X[I_m, , drop = FALSE]))$pred
      }

      # μ̂ 的训练
      if (ne == "iii") {
        # NE (iii): μ̂ 误设为常数 1
        mu_hat_list[[ne]][I_m] <- 1
      } else {
        # NE (i) 和 (ii): μ̂ 正确，用 NW 核回归拟合 Y ~ S
        S_train_Y <- S[train_Y]
        Y_train_Y_nw <- Y[train_Y]
        h_mu <- nw_bandwidth(S_train_Y)
        mu_hat_list[[ne]][I_m] <- nw_predict(S_train_Y, Y_train_Y_nw, S[I_m], h_mu)
      }
    }
  }

  # ---- 计算各 (NE, s) 组合的估计量 ----
  # 最终核平滑的带宽: h = 1.06 * sd(S_all) * N^{-1/5}
  h_final <- 1.06 * sd(S) * N^(-1/5)

  results <- list()
  for (ne in ne_settings) {
    d_hat <- d_hat_list[[ne]]
    mu_hat <- mu_hat_list[[ne]]

    # 计算伪结果 ψ̂(U_i)（论文公式 (13)）:
    # ψ̂(U_i) = ρ_Y * T_i * {d̂(X_i) - ν̂(S_i)} * {Y_i - ĝ(X_i)}
    #         + ρ_Z * R_i * {ĝ(X_i) - μ̂(S_i)} * {Z_i - d̂(X_i)}
    #         + {ĝ(X_i) - μ̂(S_i)} * {d̂(X_i) - ν̂(S_i)}
    psi <- rho_Y * T_ind * (d_hat - nu_hat) * (Y - g_hat) +
           rho_Z * R_ind * (g_hat - mu_hat) * (Z - d_hat) +
           (g_hat - mu_hat) * (d_hat - nu_hat)

    # 朴素估计器的组成部分: {ĝ(X_i) - μ̂(S_i)} * {d̂(X_i) - ν̂(S_i)}
    naive_comp <- (g_hat - mu_hat) * (d_hat - nu_hat)

    for (s in s_vals) {
      # 计算核权重: K_h(S_i - s) = K((S_i-s)/h) / h
      u_final <- (S - s) / h_final
      K_weights <- epan_kernel(u_final) / h_final
      sum_K <- sum(K_weights)

      if (sum_K == 0) {
        theta_hat <- NA
        theta_nai <- NA
      } else {
        # 去偏估计器: θ̂(s) = Σ K_h(S_i-s) * ψ̂(U_i) / Σ K_h(S_i-s)
        theta_hat <- sum(K_weights * psi) / sum_K
        # 朴素估计器: θ̂_NAI(s) = Σ K_h(S_i-s) * naive_comp / Σ K_h(S_i-s)
        theta_nai <- sum(K_weights * naive_comp) / sum_K
      }

      results[[paste(ne, s, sep = "_")]] <- c(theta_hat = theta_hat, theta_nai = theta_nai)
    }
  }

  return(results)
}

# ============================================================
# 3. 优化版本：跨 NE 设定共享 SuperLearner 拟合结果
# ============================================================
# 说明：ĝ 和 ν̂ 在所有 NE 设定中始终相同（均正确估计），
#       d̂_correct 在 NE (i) 中使用（正确估计），在 (ii)、(iii) 中被替换为常数 1。
#       μ̂_correct 在 NE (i)、(ii) 中使用（正确估计），在 (iii) 中被替换为常数 1。
#       因此只需训练一次 SL(g)、SL(d)、NW(μ)、NW(ν)，
#       然后根据 NE 设定选择正确版本或常数版本。

#' 优化版单次模拟重复
#' 共享 SuperLearner 和 NW 核回归的拟合结果，避免重复训练
#' 参数:
#'   r           - 随机种子（重复编号）
#'   N_YcapZ     - I^{Y∩Z} 的大小
#'   p           - 协变量维数
#'   s_vals      - 评估点集合
#'   ne_settings - NE 设定集合 (i)-(iii)
#' 返回: 各 (NE, s) 组合下 θ̂ 和 θ̂_NAI 的估计值列表
run_one_rep_optimized <- function(r, N_YcapZ, p, s_vals, ne_settings) {
  set.seed(r)  # 每次重复固定随机种子 = r

  # 样本量: N = 3 * N_{Y∩Z}
  N <- 3 * N_YcapZ

  # 生成数据
  dat <- generate_data(N, p)
  S <- dat$S
  X <- dat$X
  Y <- dat$Y
  Z <- dat$Z

  # ---- 设置缺失指标 T_i 和 R_i ----
  T_ind <- rep(0, N)
  R_ind <- rep(0, N)
  # I^{Y∩Z}: 前 N_{Y∩Z} 个观测，Y 和 Z 都观测到
  idx_YcapZ <- 1:N_YcapZ
  # I^{Y\Z}: 接下来 N_{Y∩Z} 个观测，仅观测到 Y
  idx_YbackZ <- (N_YcapZ + 1):(2 * N_YcapZ)
  # I^{Z\Y}: 最后 N_{Y∩Z} 个观测，仅观测到 Z
  idx_ZbackY <- (2 * N_YcapZ + 1):N
  T_ind[idx_YcapZ] <- 1; R_ind[idx_YcapZ] <- 1  # Y∩Z: T=1, R=1
  T_ind[idx_YbackZ] <- 1                          # Y\Z: T=1, R=0
  R_ind[idx_ZbackY] <- 1                          # Z\Y: T=0, R=1

  # 计算 N_Y, N_Z 和缩放因子
  N_Y <- 2 * N_YcapZ  # |I^Y| = |I^{Y∩Z}| + |I^{Y\Z}| = 2 * N_{Y∩Z}
  N_Z <- 2 * N_YcapZ  # |I^Z| = |I^{Y∩Z}| + |I^{Z\Y}| = 2 * N_{Y∩Z}
  rho_Y <- N / N_Y     # ρ_Y = N / N_Y
  rho_Z <- N / N_Z     # ρ_Z = N / N_Z

  # ---- 交叉拟合: M = 5 折 ----
  M <- 5
  # 分别对 I^{Y∩Z}, I^{Y\Z}, I^{Z\Y} 随机划分为 M 份
  fold_all <- integer(N)
  fold_all[idx_YcapZ] <- sample(rep(1:M, length.out = N_YcapZ))
  fold_all[idx_YbackZ] <- sample(rep(1:M, length.out = N_YcapZ))
  fold_all[idx_ZbackY] <- sample(rep(1:M, length.out = N_YcapZ))

  # 索引集
  idx_Y <- which(T_ind == 1)  # I^Y = I^{Y∩Z} ∪ I^{Y\Z}
  idx_Z <- which(R_ind == 1)  # I^Z = I^{Y∩Z} ∪ I^{Z\Y}

  # SuperLearner 算法库: Lasso + OLS + GAM + 神经网络
  SL_lib <- c("SL.glmnet", "SL.lm", "SL.gam", "SL.nnet")

  # ---- 初始化共享的交叉拟合预测值 ----
  g_hat <- numeric(N)          # ĝ: 始终用 SL 正确估计
  d_hat_correct <- numeric(N)  # d̂: SL 正确估计版本（NE (i) 使用）
  mu_hat_correct <- numeric(N) # μ̂: NW 核回归正确估计版本（NE (i), (ii) 使用）
  nu_hat <- numeric(N)         # ν̂: 始终用 NW 核回归正确估计

  # ---- 交叉拟合主循环：对每折 m 进行训练和预测 ----
  for (m in 1:M) {
    # 第 m 折的索引集
    I_m <- which(fold_all == m)                    # I_m = I^{Y∩Z}_m ∪ I^{Y\Z}_m ∪ I^{Z\Y}_m
    I_Y_m <- intersect(idx_Y, I_m)                 # I^Y_m = I^{Y∩Z}_m ∪ I^{Y\Z}_m
    I_Z_m <- intersect(idx_Z, I_m)                 # I^Z_m = I^{Y∩Z}_m ∪ I^{Z\Y}_m
    train_Y <- setdiff(idx_Y, I_Y_m)               # 训练集: I^Y \ I^Y_m
    train_Z <- setdiff(idx_Z, I_Z_m)               # 训练集: I^Z \ I^Z_m

    # 训练 ĝ_m: 用 SuperLearner 拟合 Y ~ X，训练集为 I^Y \ I^Y_m
    sl_g <- SuperLearner(Y = Y[train_Y],
                         X = as.data.frame(X[train_Y, , drop = FALSE]),
                         SL.library = SL_lib, family = gaussian(),
                         cvControl = list(V = 5))
    g_hat[I_m] <- predict(sl_g, newdata = as.data.frame(X[I_m, , drop = FALSE]))$pred

    # 训练 d̂_m (正确版本): 用 SuperLearner 拟合 Z ~ X，训练集为 I^Z \ I^Z_m
    sl_d <- SuperLearner(Y = Z[train_Z],
                         X = as.data.frame(X[train_Z, , drop = FALSE]),
                         SL.library = SL_lib, family = gaussian(),
                         cvControl = list(V = 5))
    d_hat_correct[I_m] <- predict(sl_d, newdata = as.data.frame(X[I_m, , drop = FALSE]))$pred

    # 训练 μ̂_m (正确版本): 用 NW 核回归拟合 Y ~ S，训练集为 I^Y \ I^Y_m
    h_mu <- nw_bandwidth(S[train_Y])
    mu_hat_correct[I_m] <- nw_predict(S[train_Y], Y[train_Y], S[I_m], h_mu)

    # 训练 ν̂_m: 用 NW 核回归拟合 Z ~ S，训练集为 I^Z \ I^Z_m
    h_nu <- nw_bandwidth(S[train_Z])
    nu_hat[I_m] <- nw_predict(S[train_Z], Z[train_Z], S[I_m], h_nu)
  }

  # ---- 最终核平滑的带宽 ----
  # h = 1.06 * sd(S_all) * N^{-1/5}（Silverman 经验法则）
  h_final <- 1.06 * sd(S) * N^(-1/5)

  # ---- 对每种 NE 设定和每个评估点 s 计算估计量 ----
  # NE 映射（与 LCOV11 Table nuisance_estimation 一致）:
  #   (i):  ĝ=SL✓, d̂=SL✓, μ̂=KS✓, ν̂=KS✓  → 全部正确
  #   (ii): ĝ=SL✓, d̂=1✗,  μ̂=KS✓, ν̂=KS✓  → d̂ 误设定
  #   (iii):ĝ=SL✓, d̂=1✗,  μ̂=1✗,  ν̂=KS✓  → d̂ 和 μ̂ 都误设定
  results <- list()
  for (ne in ne_settings) {
    # 根据 NE 设定选择 d̂ 和 μ̂
    if (ne %in% c("ii", "iii")) {
      # NE (ii) 和 (iii): d̂ 误设为常数 1
      d_hat <- rep(1, N)
    } else {
      # NE (i): d̂ 用 SuperLearner 正确估计
      d_hat <- d_hat_correct
    }
    if (ne == "iii") {
      # NE (iii): μ̂ 误设为常数 1
      mu_hat <- rep(1, N)
    } else {
      # NE (i) 和 (ii): μ̂ 用 NW 核回归正确估计
      mu_hat <- mu_hat_correct
    }

    # 计算去偏伪结果 ψ̂(U_i)（论文公式 (13)）
    psi <- rho_Y * T_ind * (d_hat - nu_hat) * (Y - g_hat) +
           rho_Z * R_ind * (g_hat - mu_hat) * (Z - d_hat) +
           (g_hat - mu_hat) * (d_hat - nu_hat)

    # 朴素估计器组成部分
    naive_comp <- (g_hat - mu_hat) * (d_hat - nu_hat)

    # 对每个评估点 s 计算 θ̂(s) 和 θ̂_NAI(s)
    for (s in s_vals) {
      # 核权重: K_h(S_i - s) = K((S_i - s)/h) / h
      u_final <- (S - s) / h_final
      K_weights <- epan_kernel(u_final) / h_final
      sum_K <- sum(K_weights)

      if (sum_K == 0) {
        theta_hat <- NA
        theta_nai <- NA
      } else {
        # 去偏估计器（论文公式 (12)）:
        # θ̂(s) = Σ_i K_h(S_i - s) * ψ̂(U_i) / Σ_i K_h(S_i - s)
        theta_hat <- sum(K_weights * psi) / sum_K
        # 朴素估计器:
        # θ̂_NAI(s) = Σ_i K_h(S_i-s) * {ĝ(X_i)-μ̂(S_i)}{d̂(X_i)-ν̂(S_i)} / Σ_i K_h(S_i-s)
        theta_nai <- sum(K_weights * naive_comp) / sum_K
      }

      results[[paste(ne, s, sep = "_")]] <- c(theta_hat = theta_hat, theta_nai = theta_nai)
    }
  }

  return(results)
}

# ============================================================
# 4. 主模拟循环
# ============================================================

# 模拟参数设定
N_YcapZ_vals <- c(500, 1000, 2000)  # N_{Y∩Z} 取值，对应 N_Y=N_Z ∈ {1000,2000,4000}, N ∈ {1500,3000,6000}
p_vals <- c(5, 10, 20)              # 协变量维数 p
s_vals <- c(0, 0.5, 1.0)            # 评估点 s ∈ {0, 0.5, 1.0}
ne_settings <- c("i", "ii", "iii")  # 3 种 NE 设定（与论文 Table nuisance_estimation 一致）
R_sim <- 1000                        # Monte Carlo 重复次数

# 存储结构: results_all[[N_YcapZ]][[p]][[ne_s]] = R_sim × 2 矩阵
results_all <- list()

# ---- 注册并行集群: 使用 100 个核心 ----
n_cores <- 100
cat(sprintf("注册 %d 核并行集群...\n", n_cores))
cl <- makeCluster(n_cores)
registerDoParallel(cl)

# 主循环: 遍历所有 (N_{Y∩Z}, p) 组合
for (N_YcapZ in N_YcapZ_vals) {
  results_all[[as.character(N_YcapZ)]] <- list()
  for (p in p_vals) {
    cat(sprintf("\n========== N_YcapZ = %d, p = %d ==========\n", N_YcapZ, p))
    start_time <- Sys.time()

    # ---- 并行执行 R_sim 次 Monte Carlo 重复 ----
    # 使用 foreach + doParallel，将 1000 次重复分配到 100 个核心
    # .packages: 每个 worker 需要加载的包
    # .export: 每个 worker 需要使用的函数
    # .errorhandling = "pass": 出错时返回 error 对象而非中断
    rep_results <- foreach(
      r = 1:R_sim,
      .packages = c("SuperLearner", "glmnet", "MASS", "gam", "nnet"),
      .export = c("generate_data", "epan_kernel", "nw_predict",
                  "nw_bandwidth", "run_one_rep_optimized"),
      .errorhandling = "pass"
    ) %dopar% {
      run_one_rep_optimized(r, N_YcapZ, p, s_vals, ne_settings)
    }

    # ---- 收集并行结果 ----
    # 初始化当前 (N_{Y∩Z}, p) 的结果存储矩阵
    res_store <- list()
    for (ne in ne_settings) {
      for (s in s_vals) {
        key <- paste(ne, s, sep = "_")
        # 每个 (NE, s) 组合存储 R_sim 行 × 2 列矩阵 (θ̂, θ̂_NAI)
        res_store[[key]] <- matrix(NA, nrow = R_sim, ncol = 2,
                                   dimnames = list(NULL, c("theta_hat", "theta_nai")))
      }
    }

    # 将并行结果逐一写入存储矩阵
    n_errors <- 0
    for (r in 1:R_sim) {
      rep_res <- rep_results[[r]]
      if (inherits(rep_res, "error") || is.null(rep_res)) {
        # 记录出错的重复次数
        n_errors <- n_errors + 1
      } else {
        for (key in names(rep_res)) {
          res_store[[key]][r, ] <- rep_res[[key]]
        }
      }
    }

    elapsed <- round(difftime(Sys.time(), start_time, units = "mins"), 2)
    cat(sprintf("  完成: N_YcapZ = %d, p = %d | 耗时 %s 分钟 | 错误 %d 次\n",
                N_YcapZ, p, elapsed, n_errors))
    results_all[[as.character(N_YcapZ)]][[as.character(p)]] <- res_store
  }
}

# ---- 关闭并行集群 ----
stopCluster(cl)
registerDoSEQ()  # 恢复为顺序执行模式
cat("并行集群已关闭。\n")

# ============================================================
# 5. 汇总结果并输出 Excel 文件
# ============================================================

#' 计算评估指标: Bias, ESD, RMSE
#' 参数:
#'   estimates - R 次重复的估计值向量
#'   true_val  - 真实参数值 θ(s)
#' 返回: 包含 Bias, ESD, RMSE 的命名向量（4位小数）
compute_metrics <- function(estimates, true_val) {
  valid <- !is.na(estimates)
  est <- estimates[valid]
  R_valid <- length(est)
  if (R_valid == 0) return(c(Bias = NA, ESD = NA, RMSE = NA))

  # Bias = (1/R) * Σ (θ̂^(r) - θ)
  bias <- mean(est) - true_val
  # ESD = sqrt{ 1/(R-1) * Σ (θ̂^(r) - θ̄)^2 }，R 的 sd() 默认使用 R-1 分母
  esd <- sd(est)
  # RMSE = sqrt(Bias^2 + ESD^2)
  rmse <- sqrt(bias^2 + esd^2)
  return(c(Bias = round(bias, 4), ESD = round(esd, 4), RMSE = round(rmse, 4)))
}

# ---- 构建 Excel 输出表（带 MultiIndex 列头）----
# 3 个 sheet，分别对应 N_{Y∩Z} = 500, 1000, 2000
# 行结构: 先 θ̂(s) (theta_hat(s)) 9 行，再 θ̂_NAI(s) (theta_NAI(s)) 9 行
#   每个估计器内: 按 s=0, 0.5, 1.0 分组，每组 3 行对应 NE (i)-(iii)
# 列结构: 两级列头
#   Level 0: Estimator | s | NE | p=5 (3列) | p=10 (3列) | p=20 (3列)
#   Level 1:           |   |    | Bias ESD RMSE | Bias ESD RMSE | Bias ESD RMSE

#' 将单个 sheet 的数据写入 openxlsx 工作簿（含 MultiIndex 列头）
#' 参数:
#'   wb         - openxlsx 工作簿对象
#'   sheet_name - 工作表名称
#'   output_df  - 数据框（含 Estimator, s, NE 和 9 个数据列）
write_pe_sheet <- function(wb, sheet_name, output_df) {
  addWorksheet(wb, sheet_name)

  # ---- 多级列头（第 1-2 行）----
  # 第 1 行: 合并 "Estimator"(1列) | "s"(1列) | "NE"(1列) | "p=5"(3列) | "p=10"(3列) | "p=20"(3列)
  # 第 2 行: Estimator | s | NE | Bias | ESD | RMSE | Bias | ESD | RMSE | Bias | ESD | RMSE

  # 写入第 1 行标题（合并列由 mergeCells 完成）
  writeData(wb, sheet_name, "Estimator", startCol = 1, startRow = 1)
  writeData(wb, sheet_name, "s", startCol = 2, startRow = 1)
  writeData(wb, sheet_name, "NE", startCol = 3, startRow = 1)
  writeData(wb, sheet_name, "p=5", startCol = 4, startRow = 1)
  writeData(wb, sheet_name, "p=10", startCol = 7, startRow = 1)
  writeData(wb, sheet_name, "p=20", startCol = 10, startRow = 1)

  # 写入第 2 行（各指标名）
  writeData(wb, sheet_name, "Estimator", startCol = 1, startRow = 2)
  writeData(wb, sheet_name, "s", startCol = 2, startRow = 2)
  writeData(wb, sheet_name, "NE", startCol = 3, startRow = 2)
  metrics_names <- c("Bias", "ESD", "RMSE")
  for (k in 0:2) {
    for (j in seq_along(metrics_names)) {
      writeData(wb, sheet_name, metrics_names[j], startCol = 3 + k * 3 + j, startRow = 2)
    }
  }

  # 合并单元格: p=5 跨 3 列, p=10 跨 3 列, p=20 跨 3 列
  mergeCells(wb, sheet_name, cols = 4:6, rows = 1)   # p=5
  mergeCells(wb, sheet_name, cols = 7:9, rows = 1)   # p=10
  mergeCells(wb, sheet_name, cols = 10:12, rows = 1) # p=20
  # 合并 Estimator / s / NE 列的第 1-2 行
  mergeCells(wb, sheet_name, cols = 1, rows = 1:2)
  mergeCells(wb, sheet_name, cols = 2, rows = 1:2)
  mergeCells(wb, sheet_name, cols = 3, rows = 1:2)

  # ---- 写入数据行（从第 3 行开始）----
  for (i in seq_len(nrow(output_df))) {
    writeData(wb, sheet_name, output_df$Estimator[i], startCol = 1, startRow = 2 + i)
    writeData(wb, sheet_name, output_df$s[i], startCol = 2, startRow = 2 + i)
    writeData(wb, sheet_name, output_df$NE[i], startCol = 3, startRow = 2 + i)
    for (j in seq_len(9)) {
      writeData(wb, sheet_name, output_df[i, j + 3], startCol = j + 3, startRow = 2 + i)
    }
  }

  # ---- 样式设置 ----
  header_style <- createStyle(border = "TopBottomLeftRight", borderStyle = "thin",
                              halign = "center", valign = "center", textDecoration = "bold")
  data_style <- createStyle(border = "TopBottomLeftRight", borderStyle = "thin",
                            halign = "center", valign = "center")
  # 应用到表头行
  for (row in 1:2) {
    addStyle(wb, sheet_name, header_style, rows = row, cols = 1:12, gridExpand = TRUE)
  }
  # 应用到数据行
  n_data <- nrow(output_df)
  if (n_data > 0) {
    addStyle(wb, sheet_name, data_style, rows = 3:(2 + n_data), cols = 1:12, gridExpand = TRUE)
  }
}

# ---- 创建工作簿并填充各 sheet ----
wb_pe <- createWorkbook()

for (N_YcapZ in N_YcapZ_vals) {
  sheet_name <- paste0("NYcapZ_", N_YcapZ)

  rows_list <- list()
  row_idx <- 0

  # 外层循环: 估计器类型（去偏估计器 θ̂ 和朴素估计器 θ̂_NAI）
  for (est_type in c("theta_hat", "theta_nai")) {
    est_label <- ifelse(est_type == "theta_hat", "theta_hat(s)", "theta_NAI(s)")

    # 中层循环: 评估点 s
    for (s in s_vals) {
      # 内层循环: NE 设定 (i)-(iii)，与文章主体 Table nuisance_estimation 一致
      ne_keys <- c("i", "ii", "iii")
      ne_labels <- c("(i)", "(ii)", "(iii)")
      for (ne_idx in seq_along(ne_keys)) {
        ne_key <- ne_keys[ne_idx]
        ne_label <- ne_labels[ne_idx]
        row_idx <- row_idx + 1
        row_data <- data.frame(
          Estimator = est_label,
          s = s,
          NE = ne_label,
          stringsAsFactors = FALSE
        )

        # 对每个维度 p 计算 Bias, ESD, RMSE
        for (p in p_vals) {
          key <- paste(ne_key, s, sep = "_")
          res_mat <- results_all[[as.character(N_YcapZ)]][[as.character(p)]][[key]]
          col_idx <- ifelse(est_type == "theta_hat", 1, 2)
          estimates <- res_mat[, col_idx]
          tv <- true_theta(s, p)
          metrics <- compute_metrics(estimates, tv)

          # 列名格式: p5_Bias, p5_ESD, p5_RMSE, p10_Bias, ...
          p_prefix <- paste0("p", p, "_")
          row_data[[paste0(p_prefix, "Bias")]] <- metrics["Bias"]
          row_data[[paste0(p_prefix, "ESD")]] <- metrics["ESD"]
          row_data[[paste0(p_prefix, "RMSE")]] <- metrics["RMSE"]
        }

        rows_list[[row_idx]] <- row_data
      }
    }
  }

  # 合并所有行为一个 data.frame
  sheet_df <- do.call(rbind, rows_list)
  rownames(sheet_df) <- NULL

  # 写入带 MultiIndex 列头的 sheet
  write_pe_sheet(wb_pe, sheet_name, sheet_df)
}

# 保存 Excel 文件
output_path <- "/home/shaolx/Project 13 LCOV with DaiGuorong/PE_results.xlsx"
saveWorkbook(wb_pe, output_path, overwrite = TRUE)
cat(sprintf("\n结果已保存至: %s\n", output_path))
cat("模拟完成。\n")
