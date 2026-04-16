# ============================================================
# 模拟场景 2：Explained Covariance Heterogeneity 的置信区间构建
# Monte Carlo 模拟，对应 setting.txt 中 \subsection{Confidence interval construction}
# 计算置信区间的覆盖率和平均宽度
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
  # 构造设计矩阵: W_arrow = (1, W_2, ..., W_p)^T
  W_train_aug <- cbind(1, W_train)
  W_pred_aug <- cbind(1, W_pred)
  p_ncol <- ncol(W_train_aug)
  n_train <- length(Z_train)
  n_pred <- length(S_pred)
  preds <- numeric(n_pred)

  tryCatch({
    # 构造 tvReg 需要的 data.frame，包含所有变量
    colnames_W <- paste0("W", seq_len(p_ncol))
    train_df <- as.data.frame(W_train_aug)
    colnames(train_df) <- colnames_W
    train_df$Z <- Z_train

    # 使用 tvlm 拟合 varying coefficient model
    # Z = gamma(S)^T * W_arrow，系数随 S 变化
    fml <- as.formula(paste("Z ~", paste(colnames_W, collapse = " + "), "- 1"))
    tvc_fit <- tvReg::tvlm(fml, data = train_df, z = S_train)

    # 获取训练集上每个观测对应的系数矩阵 (n_train × p_ncol)
    coef_mat <- tvc_fit$coefficients

    # 对每个预测点，用 NW 核回归插值得到 gamma(S_pred)
    h_tvc <- nw_bandwidth(S_train)
    for (i in seq_len(n_pred)) {
      u <- (S_train - S_pred[i]) / h_tvc
      w <- epan_kernel(u)
      sw <- sum(w)
      if (sw == 0) {
        # 无近邻，退回全局 OLS
        lm_fit <- lm(Z_train ~ W_train_aug - 1)
        preds[i] <- as.numeric(W_pred_aug[i, ] %*% coef(lm_fit))
      } else {
        # 加权平均系数: gamma_hat(s) = Σ K_h(S_j - s) * gamma_hat_j / Σ K_h(S_j - s)
        gamma_hat_s <- colSums(w * coef_mat) / sw
        preds[i] <- as.numeric(W_pred_aug[i, ] %*% gamma_hat_s)
      }
    }
  }, error = function(e) {
    # 如果 tvReg 失败，退回使用全局线性模型
    lm_fit <- lm(Z_train ~ W_train_aug - 1)
    preds <<- as.numeric(W_pred_aug %*% coef(lm_fit))
  })

  return(preds)
}

#' 数据生成函数 (DGP) - 场景 (a): 所有 nuisance 函数正确设定
#' 按照 setting.txt 中 "Data generating process" 段落生成模拟数据
#' 参数:
#'   N - 总样本量
#'   p - 协变量维数 (X = (S, W_2, ..., W_p))
#' 返回: 包含 S, W, X, Y, Z, gX, dX 的列表
generate_data_scenario_a <- function(N, p) {
  # S ~ Uniform(-√3, √3)，使得 E[S]=0, Var(S)=1
  S <- runif(N, -sqrt(3), sqrt(3))

  # W | S=s ~ N(0, (5+s)^2/9 * I_{p-1})
  W <- matrix(NA, nrow = N, ncol = p - 1)
  for (i in seq_len(N)) {
    sd_w <- (5 + S[i]) / 3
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

  # 响应变量: Y = g(X) + ε_Y, Z = d(X) + ε_Z
  eps_Y <- rnorm(N, sd = sqrt(1/2))
  eps_Z <- rnorm(N, sd = sqrt(1/2))
  Y <- as.numeric(gX + eps_Y)
  Z <- as.numeric(dX + eps_Z)

  return(list(S = S, W = W, X = X, Y = Y, Z = Z, gX = as.numeric(gX), dX = as.numeric(dX)))
}

#' 数据生成函数 (DGP) - 场景 (b): d 错误设定（引入非线性）
#' 真实 d(X) 包含非线性项，但估计时仅使用线性模型
#' 参数:
#'   N - 总样本量
#'   p - 协变量维数
#'   eta - 非线性项的系数，默认 0.7
#' 返回: 包含 S, W, X, Y, Z, gX, dX 的列表
generate_data_scenario_b <- function(N, p, eta = 0.7) {
  # S ~ Uniform(-√3, √3)
  S <- runif(N, -sqrt(3), sqrt(3))

  # W | S=s ~ N(0, (5+s)^2/9 * I_{p-1})
  W <- matrix(NA, nrow = N, ncol = p - 1)
  for (i in seq_len(N)) {
    sd_w <- (5 + S[i]) / 3
    W[i, ] <- rnorm(p - 1, mean = 0, sd = abs(sd_w))
  }

  # 协变量矩阵 X = (S, W_2, ..., W_p)
  X <- cbind(S, W)

  # 回归系数
  beta <- c(1, rep(0.5, p - 1))
  gamma <- c(1, rep(0.3, p - 1))

  # g(X) 保持线性
  gX <- X %*% beta

  # d(X) 包含非线性项: d(X) = γ_1*S + Σ γ_j*W_j + η*(W_2^2 + sin(W_3))
  dX_linear <- X %*% gamma
  dX_nonlinear <- eta * (W[, 1]^2 + sin(W[, 2]))
  dX <- dX_linear + dX_nonlinear

  # 响应变量
  eps_Y <- rnorm(N, sd = sqrt(1/2))
  eps_Z <- rnorm(N, sd = sqrt(1/2))
  Y <- as.numeric(gX + eps_Y)
  Z <- as.numeric(dX + eps_Z)

  return(list(S = S, W = W, X = X, Y = Y, Z = Z, gX = as.numeric(gX), dX = as.numeric(dX)))
}

#' 真实参数值 θ(s) - 场景 (a)
#' θ(s) = (5+s)^2/9 * Σ_{j=2}^p β_j*γ_j = (5+s)^2/9 * 0.15*(p-1)
#' 参数:
#'   s - 评估点
#'   p - 协变量维数
#' 返回: θ(s) 的真实值
true_theta_scenario_a <- function(s, p) {
  (5 + s)^2 / 9 * 0.15 * (p - 1)
}

#' 真实参数值 θ(s) - 场景 (b)
#' θ(s) = σ^2(s) * Σ β_j*γ_j + η * β_3 * σ^2(s) * exp(-σ^2(s)/2)
#' 其中 σ^2(s) = (5+s)^2/9, β_3 = 0.5, η = 0.7
#' 参数:
#'   s - 评估点
#'   p - 协变量维数
#'   eta - 非线性系数，默认 0.7
#' 返回: θ(s) 的真实值
true_theta_scenario_b <- function(s, p, eta = 0.7) {
  sigma_sq <- (5 + s)^2 / 9
  sum_beta_gamma <- 0.15 * (p - 1)  # Σ β_j*γ_j, j>=2
  beta_3 <- 0.5
  theta <- sigma_sq * sum_beta_gamma + eta * beta_3 * sigma_sq * exp(-sigma_sq / 2)
  return(theta)
}

# ============================================================
# 2. 单次模拟重复函数（置信区间构建）
# ============================================================

#' 单次模拟重复：置信区间构建
#' 对给定的场景（a）或（b），执行完整的 CI 构建流程
#' 参数:
#'   r           - 随机种子（重复编号）
#'   N_YcapZ     - I^{Y∩Z} 的大小
#'   p           - 协变量维数
#'   s_vals      - 评估点集合
#'   scenario    - 场景 ("a" 或 "b")
#' 返回: 包含 θ̂(s), 标准误估计, CI 下界, CI 上界的列表
run_one_rep_CI <- function(r, N_YcapZ, p, s_vals, scenario) {
  set.seed(r)  # 固定随机种子，保证可重复性

  # 样本量关系: N_{Y\Z} = N_{Z\Y} = N_{Y∩Z}
  N <- 3 * N_YcapZ

  # 根据场景选择数据生成函数
  if (scenario == "a") {
    dat <- generate_data_scenario_a(N, p)
  } else {
    dat <- generate_data_scenario_b(N, p)
  }

  S <- dat$S
  X <- dat$X
  Y <- dat$Y
  Z <- dat$Z

  # 设置缺失指标 T_i 和 R_i
  T_ind <- rep(0, N)
  R_ind <- rep(0, N)

  # 前 N_{Y∩Z} 个: T=1, R=1 (Y 和 Z 都被观测)
  idx_YcapZ <- 1:N_YcapZ
  T_ind[idx_YcapZ] <- 1
  R_ind[idx_YcapZ] <- 1

  # 接下来 N_{Y\Z} 个: T=1, R=0 (仅 Y 被观测)
  idx_YbackZ <- (N_YcapZ + 1):(2 * N_YcapZ)
  T_ind[idx_YbackZ] <- 1

  # 最后 N_{Z\Y} 个: T=0, R=1 (仅 Z 被观测)
  idx_ZbackY <- (2 * N_YcapZ + 1):N
  R_ind[idx_ZbackY] <- 1

  # 计算索引集基数
  N_Y <- 2 * N_YcapZ
  N_Z <- 2 * N_YcapZ
  N_X <- 0  # 监督学习场景，NX = 0

  # 缩放因子
  rho_Y <- N / N_Y
  rho_Z <- N / N_Z

  # ---- 交叉拟合: M = 5 折 ----
  M <- 5

  # 分别对 I^{Y∩Z}, I^{Y\Z}, I^{Z\Y} 随机分为 M 份
  fold_all <- integer(N)
  fold_all[idx_YcapZ] <- sample(rep(1:M, length.out = N_YcapZ))
  fold_all[idx_YbackZ] <- sample(rep(1:M, length.out = N_YcapZ))
  fold_all[idx_ZbackY] <- sample(rep(1:M, length.out = N_YcapZ))

  # 索引集
  idx_Y <- which(T_ind == 1)
  idx_Z <- which(R_ind == 1)

  # SuperLearner 算法库: Lasso + OLS + GAM + 神经网络
  SL_lib <- c("SL.glmnet", "SL.lm", "SL.gam", "SL.nnet")

  # 初始化交叉拟合预测值
  g_hat <- numeric(N)
  d_hat <- numeric(N)
  mu_hat <- numeric(N)
  nu_hat <- numeric(N)

  # ---- 交叉拟合主循环 ----
  for (m in 1:M) {
    # 第 m 折的索引集
    I_m <- which(fold_all == m)
    I_Y_m <- intersect(idx_Y, I_m)
    I_Z_m <- intersect(idx_Z, I_m)

    # 训练集: 排除第 m 折
    train_Y <- setdiff(idx_Y, I_Y_m)
    train_Z <- setdiff(idx_Z, I_Z_m)

    # ---- 训练 ĝ_m: SuperLearner 拟合 Y ~ X ----
    sl_g <- SuperLearner(Y = Y[train_Y],
                         X = as.data.frame(X[train_Y, , drop = FALSE]),
                         SL.library = SL_lib, family = gaussian(),
                         cvControl = list(V = 5))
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
      # 场景 (b): 错误设定，用 varying coefficient model 拟合 Z ~ (S, W)
      # d̂(X) = γ̂(S)^T * W_arrow，其中 W_arrow = (1, W_2, ..., W_p)^T
      W_train <- X[train_Z, -1, drop = FALSE]  # 排除 S（第一列）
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

  # ---- 最终核平滑的带宽 ----
  h_final <- 1.06 * sd(S) * N^(-1/5)

  # ---- 计算伪结果 ψ̂ ----
  # ψ̂(U_i) = ρ_Y * T_i * {d̂(X_i) - ν̂(S_i)} * {Y_i - ĝ(X_i)}
  #         + ρ_Z * R_i * {ĝ(X_i) - μ̂(S_i)} * {Z_i - d̂(X_i)}
  #         + {ĝ(X_i) - μ̂(S_i)} * {d̂(X_i) - ν̂(S_i)}
  psi <- rho_Y * T_ind * (d_hat - nu_hat) * (Y - g_hat) +
         rho_Z * R_ind * (g_hat - mu_hat) * (Z - d_hat) +
         (g_hat - mu_hat) * (d_hat - nu_hat)

  # ---- 计算 V̂(s) 的组成部分 ----
  # ψ̂_Y: i ∈ I^Y
  psi_Y <- (d_hat - nu_hat) * (Y - g_hat)

  # ψ̂_Z: i ∈ I^Z
  psi_Z <- (g_hat - mu_hat) * (Z - d_hat)

  # ψ̂_X: 所有观测
  psi_X <- (g_hat - mu_hat) * (d_hat - nu_hat)

  # 组合伪结果
  psi_YX <- rho_Y * psi_Y + psi_X  # i ∈ I^Y
  psi_ZX <- rho_Z * psi_Z + psi_X  # i ∈ I^Z
  psi_YcapZ <- rho_Y * psi_Y + rho_Z * psi_Z + psi_X  # i ∈ I^{Y∩Z}

  # ---- 对每个评估点 s 计算 θ̂, V̂, CI ----
  results <- list()

  for (s in s_vals) {
    # 核权重
    u_final <- (S - s) / h_final
    K_weights <- epan_kernel(u_final) / h_final

    # 密度估计
    f_hat_S <- sum(K_weights) / N

    # ---- 计算 θ̂(s) ----
    sum_K <- sum(K_weights)
    if (sum_K == 0) {
      theta_hat <- NA
      se_hat <- NA
      ci_lower <- NA
      ci_upper <- NA
    } else {
      theta_hat <- sum(K_weights * psi) / sum_K

      # ---- 计算 V̂(s) 的各组成部分 ----
      # 提取各组的观测索引
      idx_Y_vec <- idx_Y
      idx_Z_vec <- idx_Z
      idx_YcapZ_vec <- idx_YcapZ

      # 各组的核权重
      K_Y <- K_weights[idx_Y_vec]
      K_Z <- K_weights[idx_Z_vec]
      K_YcapZ <- K_weights[idx_YcapZ_vec]
      K_all <- K_weights

      # ---- ψ̂_{YX} 的条件均值和方差 ----
      sum_K_Y <- sum(K_Y)
      if (sum_K_Y > 0) {
        mhat_YX <- sum(K_Y * psi_YX[idx_Y_vec]) / sum_K_Y
        sigma_sq_YX <- sum(K_Y * (psi_YX[idx_Y_vec] - mhat_YX)^2) / sum_K_Y
        N_YbackZ <- length(idx_YbackZ)
        term_YX <- N_YbackZ * sigma_sq_YX
      } else {
        term_YX <- 0
      }

      # ---- ψ̂_{ZX} 的条件均值和方差 ----
      sum_K_Z <- sum(K_Z)
      if (sum_K_Z > 0) {
        mhat_ZX <- sum(K_Z * psi_ZX[idx_Z_vec]) / sum_K_Z
        sigma_sq_ZX <- sum(K_Z * (psi_ZX[idx_Z_vec] - mhat_ZX)^2) / sum_K_Z
        N_ZbackY <- length(idx_ZbackY)
        term_ZX <- N_ZbackY * sigma_sq_ZX
      } else {
        term_ZX <- 0
      }

      # ---- ψ̂_{Y∩Z} 的条件均值和方差 ----
      sum_K_YcapZ <- sum(K_YcapZ)
      if (sum_K_YcapZ > 0) {
        mhat_YcapZ <- sum(K_YcapZ * psi_YcapZ[idx_YcapZ_vec]) / sum_K_YcapZ
        sigma_sq_YcapZ <- sum(K_YcapZ * (psi_YcapZ[idx_YcapZ_vec] - mhat_YcapZ)^2) / sum_K_YcapZ
        N_YcapZ_val <- length(idx_YcapZ)
        term_YcapZ <- N_YcapZ_val * sigma_sq_YcapZ
      } else {
        term_YcapZ <- 0
      }

      # ---- ψ̂_X 的条件均值和方差 ----
      sum_K_all <- sum(K_all)
      if (sum_K_all > 0) {
        mhat_X <- sum(K_all * psi_X) / sum_K_all
        sigma_sq_X <- sum(K_all * (psi_X - mhat_X)^2) / sum_K_all
        term_X <- N_X * sigma_sq_X
      } else {
        term_X <- 0
      }

      # ---- V̂(s) ----
      V_hat <- term_YX + term_ZX + term_YcapZ + term_X

      # ---- 方差估计 Σ̂(s) ----
      # Σ(s) = (||K||_2^2 / (N^2 * h^q * f_S(s))) * V(s)
      # Epanechnikov 核: ||K||_2^2 = 3/5 = 0.6
      K_norm_sq <- 0.6  # ∫ K(u)^2 du = 3/5 for Epanechnikov
      q <- 1  # S 是一维的

      Sigma_hat <- (V_hat * K_norm_sq) / (N^2 * h_final^q * f_hat_S)

      # ---- 标准误 ----
      se_hat <- sqrt(Sigma_hat)

      # ---- 置信区间 (95%) ----
      # z_{0.975} = 1.96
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
# 3. 主模拟循环
# ============================================================

# 模拟参数设定
N_YcapZ_vals <- c(500, 1000, 2000)  # N_{Y∩Z} 取值
p_vals <- c(5, 10, 20)              # 协变量维数 p
s_vals <- c(0, 0.5, 1.0)            # 评估点 s ∈ {0, 0.5, 1.0}
scenarios <- c("a", "b")            # 两种场景
B_sim <- 1000                        # Monte Carlo 重复次数

# 存储结构: results_CI[[scenario]][[N_YcapZ]][[p]][[s]] = 包含 B_sim 个 CI 信息的列表
results_CI <- list()

# ---- 注册并行集群: 使用 100 个核心 ----
n_cores <- 100
cat(sprintf("注册 %d 核并行集群...\n", n_cores))
cl <- makeCluster(n_cores)
registerDoParallel(cl)

# 主循环: 遍历所有 (scenario, N_{Y∩Z}, p) 组合
for (scenario in scenarios) {
  scenario_label <- ifelse(scenario == "a", "场景 (a): 所有 nuisance 正确",
                           "场景 (b): d 错误设定")
  cat(sprintf("\n========== %s ==========\n", scenario_label))

  results_CI[[scenario]] <- list()

  for (N_YcapZ in N_YcapZ_vals) {
    results_CI[[scenario]][[as.character(N_YcapZ)]] <- list()

    for (p in p_vals) {
      cat(sprintf("\n  N_YcapZ = %d, p = %d\n", N_YcapZ, p))
      start_time <- Sys.time()

      # ---- 并行执行 B_sim 次 Monte Carlo 重复 ----
      rep_results <- foreach(
        r = 1:B_sim,
        .packages = c("SuperLearner", "glmnet", "MASS", "tvReg", "gam", "nnet"),
        .export = c("generate_data_scenario_a", "generate_data_scenario_b",
                    "epan_kernel", "nw_predict", "nw_bandwidth", "tvc_predict",
                    "true_theta_scenario_a", "true_theta_scenario_b",
                    "run_one_rep_CI"),
        .errorhandling = "pass"
      ) %dopar% {
        run_one_rep_CI(r, N_YcapZ, p, s_vals, scenario)
      }

      # ---- 收集并行结果 ----
      # 存储每个 s 值的 CI 信息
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
            # 直接按重复编号 r 存储，保证与 simu1 中相同 seed=r 的结果一一对应
            ci_store[[as.character(s)]]$theta_hats[r] <- res$theta_hat
            ci_store[[as.character(s)]]$ses[r] <- res$se_hat
            ci_store[[as.character(s)]]$ci_lowers[r] <- res$ci_lower
            ci_store[[as.character(s)]]$ci_uppers[r] <- res$ci_upper
          }
        }
      }

      # 计算覆盖率和平均宽度
      for (s in s_vals) {
        key_s <- as.character(s)
        # 获取真实参数值
        if (scenario == "a") {
          true_val <- true_theta_scenario_a(s, p)
        } else {
          true_val <- true_theta_scenario_b(s, p)
        }

        # 有效估计的数量
        valid_theta <- ci_store[[key_s]]$theta_hats
        valid_idx <- which(!is.na(valid_theta))
        n_valid <- length(valid_idx)

        # 计算覆盖率: 真实值落在 CI 内的比例
        if (n_valid > 0) {
          ci_lower_valid <- ci_store[[key_s]]$ci_lowers[valid_idx]
          ci_upper_valid <- ci_store[[key_s]]$ci_uppers[valid_idx]
          covers <- (ci_lower_valid <= true_val) & (ci_upper_valid >= true_val)
          coverage_rate <- sum(covers) / n_valid

          # 平均宽度
          widths <- ci_upper_valid - ci_lower_valid
          avg_width <- mean(widths)
        } else {
          coverage_rate <- NA
          avg_width <- NA
        }

        ci_store[[key_s]]$coverage_rate <- coverage_rate
        ci_store[[key_s]]$avg_width <- avg_width
        ci_store[[key_s]]$n_valid <- n_valid
      }

      elapsed <- round(difftime(Sys.time(), start_time, units = "mins"), 2)
      cat(sprintf("    完成: N_YcapZ = %d, p = %d | 耗时 %s 分钟 | 错误 %d 次\n",
                  N_YcapZ, p, elapsed, n_errors))

      results_CI[[scenario]][[as.character(N_YcapZ)]][[as.character(p)]] <- ci_store
    }
  }
}

# ---- 关闭并行集群 ----
stopCluster(cl)
registerDoSEQ()
cat("\n并行集群已关闭。\n")

# ============================================================
# 4. 汇总结果并输出 Excel 文件（带 MultiIndex 列名）
# ============================================================

#' 创建带有多级列名的 Excel 文件
#' 使用 openxlsx 包实现 MultiIndex 效果
create_excel_with_multiindex <- function(output_df, output_path) {
  # 创建工作簿
  wb <- createWorkbook()
  addWorksheet(wb, "CI_results")
  
  # ---- 定义列结构 ----
  # Level 0: 场景 (a), 场景 (b)
  # Level 1: N_capZ=500, N_capZ=1000, N_capZ=2000
  # Level 2: CR, AW
  
  scenarios_labels <- c("Scenario (a)", "Scenario (b)")
  ncapz_labels <- c("N_capZ=500", "N_capZ=1000", "N_capZ=2000")
  metric_labels <- c("CR", "AW")
  
  # ---- 写入数据 ----
  # 第 1-3 行: 多级列头
  # 第 4 行: 实际数据
  
  # 写入行标签列 (p 和 s)
  writeData(wb, "CI_results", "p", startCol = 1, startRow = 3)
  writeData(wb, "CI_results", "s", startCol = 2, startRow = 3)
  
  # 写入数据行
  for (i in seq_len(nrow(output_df))) {
    writeData(wb, "CI_results", output_df$p[i], startCol = 1, startRow = 3 + i)
    writeData(wb, "CI_results", output_df$s[i], startCol = 2, startRow = 3 + i)
    
    # 写入 12 个数据列
    for (j in seq_len(12)) {
      col_idx <- j + 2  # 跳过前两列 (p, s)
      writeData(wb, "CI_results", output_df[i, j + 2], 
                startCol = col_idx, startRow = 3 + i)
    }
  }
  
  # ---- 设置格式 ----
  # 合并单元格用于多级列头
  # Scenario (a): 列 3-8
  mergeCells(wb, "CI_results", cols = 3:8, rows = 1)
  # Scenario (b): 列 9-14
  mergeCells(wb, "CI_results", cols = 9:14, rows = 1)
  
  # 每个 N_capZ 覆盖 2 列
  for (start_col in c(3, 5, 7, 9, 11, 13)) {
    mergeCells(wb, "CI_results", cols = start_col:(start_col + 1), rows = 2)
  }
  
  # 合并 p 和 s 列的标题行
  mergeCells(wb, "CI_results", cols = 1, rows = 1:3)
  mergeCells(wb, "CI_results", cols = 2, rows = 1:3)
  
  # 重新写入合并后的标题
  writeData(wb, "CI_results", "p", startCol = 1, startRow = 1)
  writeData(wb, "CI_results", "s", startCol = 2, startRow = 1)
  writeData(wb, "CI_results", "Scenario (a)", startCol = 3, startRow = 1)
  writeData(wb, "CI_results", "Scenario (b)", startCol = 9, startRow = 1)
  
  # N_capZ 标题
  writeData(wb, "CI_results", "N_capZ=500", startCol = 3, startRow = 2)
  writeData(wb, "CI_results", "N_capZ=1000", startCol = 5, startRow = 2)
  writeData(wb, "CI_results", "N_capZ=2000", startCol = 7, startRow = 2)
  writeData(wb, "CI_results", "N_capZ=500", startCol = 9, startRow = 2)
  writeData(wb, "CI_results", "N_capZ=1000", startCol = 11, startRow = 2)
  writeData(wb, "CI_results", "N_capZ=2000", startCol = 13, startRow = 2)
  
  # CR, AW 标题
  metrics <- c("CR", "AW")
  for (i in 0:5) {
    start_col <- 3 + i * 2
    writeData(wb, "CI_results", metrics[1], startCol = start_col, startRow = 3)
    writeData(wb, "CI_results", metrics[2], startCol = start_col + 1, startRow = 3)
  }
  
  # ---- 设置边框和样式 ----
  header_style <- createStyle(border = "TopBottomLeftRight", borderStyle = "thin",
                              halign = "center", valign = "center", textDecoration = "bold")
  data_style <- createStyle(border = "TopBottomLeftRight", borderStyle = "thin",
                           halign = "center", valign = "center")
  
  # 应用样式到标题行
  for (row in 1:3) {
    for (col in 1:14) {
      addStyle(wb, "CI_results", header_style, rows = row, cols = col, gridExpand = TRUE)
    }
  }
  
  # 应用样式到数据行
  for (row in 4:(3 + nrow(output_df))) {
    for (col in 1:14) {
      addStyle(wb, "CI_results", data_style, rows = row, cols = col, gridExpand = TRUE)
    }
  }
  
  # 保存文件
  saveWorkbook(wb, output_path, overwrite = TRUE)
}

# ---- 构建 Excel 输出表 ----
# 单一 sheet: "CI_results"
# 行: 按 p 分组，每组 3 行 (s=0, 0.5, 1.0)，共 9 行
# 列: 场景 (a)/(b) × N_YcapZ (500, 1000, 2000) × (CR, AW)，共 12 列

rows_list <- list()
row_idx <- 0

# 外层循环: p 值
for (p in p_vals) {
  # 内层循环: 评估点 s
  for (s in s_vals) {
    row_idx <- row_idx + 1
    row_data <- data.frame(
      p = p,
      s = s,
      stringsAsFactors = FALSE
    )

    # 对每个场景和样本量计算 CR 和 AW
    for (scenario in scenarios) {
      for (N_YcapZ in N_YcapZ_vals) {
        key_s <- as.character(s)
        store <- results_CI[[scenario]][[as.character(N_YcapZ)]][[as.character(p)]][[key_s]]

        # 按照 Excel 模板顺序添加列
        row_data[[paste0(scenario, "_", N_YcapZ, "_CR")]] <- round(store$coverage_rate, 3)
        row_data[[paste0(scenario, "_", N_YcapZ, "_AW")]] <- round(store$avg_width, 4)
      }
    }

    rows_list[[row_idx]] <- row_data
  }
}

# 合并所有行为一个 data.frame
output_df <- do.call(rbind, rows_list)
rownames(output_df) <- NULL

# 写入带 MultiIndex 列名的 Excel 文件
output_path <- "/home/shaolx/Project 13 LCOV with DaiGuorong/CI_results.xlsx"
create_excel_with_multiindex(output_df, output_path)

cat(sprintf("\n结果已保存至: %s\n", output_path))
cat("模拟完成。\n")
