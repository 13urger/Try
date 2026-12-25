# 最小化 ||y - b0 - X beta||^2 / (2n) + lambda * sum(abs(beta))
#' @export
lasso <- function(X, y, lambda, intercept = TRUE, tol = 1e-7, maxit = 10000L) {
  if (is.data.frame(X)) X <- as.matrix(X)
  if (!is.matrix(X) || !is.numeric(X) || any(dim(X) == 0L) || any(!is.finite(X))) {
    stop("X must be a nonempty numeric matrix or data frame with finite values.")
  }
  if (is.matrix(y) && ncol(y) == 1L) y <- as.vector(y)
  if (!is.numeric(y) || !is.null(dim(y)) || length(y) != nrow(X) || any(!is.finite(y))) {
    stop("y must contain one finite number per row of X.")
  }
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!scalar(lambda) || lambda < 0) stop("lambda must be nonnegative.")
  if (!scalar(tol) || tol <= 0) stop("tol must be positive.")
  if (!scalar(maxit) || maxit < 1 || maxit != floor(maxit)) {
    stop("maxit must be a positive integer.")
  }
  if (!is.logical(intercept) || length(intercept) != 1L || is.na(intercept)) {
    stop("intercept must be TRUE or FALSE.")
  }

  # 同时中心化 X 和 y，最后单独恢复不受惩罚的截距。
  n <- nrow(X)
  p <- ncol(X)
  x_mean <- if (intercept) colMeans(X) else numeric(p)
  y_mean <- if (intercept) mean(y) else 0
  if (intercept) X <- sweep(X, 2L, x_mean, "-")
  yc <- y - y_mean
  beta <- numeric(p)
  names(beta) <- colnames(X)
  residual <- yc
  scale2 <- colSums(X^2) / n
  active <- which(scale2 > 0)  # 全零列的系数保持为零

  for (iter in seq_len(maxit)) {
    for (j in active) {
      # 加回第 j 列旧的贡献，对偏残差做软阈值更新。
      xj <- X[, j]
      partial <- residual + xj * beta[j]
      z <- sum(xj * partial) / n
      beta[j] <- sign(z) * max(abs(z) - lambda, 0) / scale2[j]
      residual <- partial - xj * beta[j]
    }

    # 每轮用原始中心化数据重算残差，按 KKT 条件检查最优性。
    residual <- yc - as.vector(X %*% beta)
    g <- as.vector(crossprod(X, residual)) / n
    error <- ifelse(beta == 0, pmax(abs(g) - lambda, 0),
                    abs(g - lambda * sign(beta)))
    kkt <- max(error)
    if (kkt <= tol) break
  }

  if (kkt > tol) warning("LASSO did not converge. Try increasing maxit.")
  list(intercept = y_mean - sum(x_mean * beta), beta = beta,
       lambda = lambda, iter = iter, converged = kkt <= tol, kkt = kkt)
}
