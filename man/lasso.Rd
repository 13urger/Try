\name{lasso}
\alias{lasso}
\encoding{UTF-8}
\title{用坐标下降法拟合 LASSO 线性回归}
\description{固定其他系数，依次对每个系数做软阈值更新，直到满足最优性条件或达到迭代上限。}
\usage{
lasso(X, y, lambda, intercept = TRUE, tol = 1e-7, maxit = 10000L)
}
\arguments{
  \item{X}{数值矩阵或全数值数据框，每行一个样本，每列一个特征。}
  \item{y}{响应向量或单列数值矩阵，长度等于样本量。}
  \item{lambda}{非负惩罚系数，越大通常得到越多零系数。}
  \item{intercept}{是否估计不受惩罚的截距，默认估计。}
  \item{tol}{KKT 条件允许的最大绝对误差。}
  \item{maxit}{坐标下降最多执行的完整轮数。}
}
\details{
目标函数为
\deqn{\frac{1}{2n}\sum_{i=1}^n (y_i-b_0-x_i^T\beta)^2+
\lambda\sum_{j=1}^p |\beta_j|.}
若 \code{intercept = FALSE}，则固定截距为零。函数不自动缩放特征。
各列量纲相差较大时，可先用 \code{scale(X)} 标准化，预测时沿用训练集的中心和尺度。
达到迭代上限仍未收敛时返回最后一轮结果并给出警告。
}
\value{
返回一个列表，包含截距 \code{intercept}、系数向量 \code{beta}、
惩罚系数 \code{lambda}、迭代轮数 \code{iter}、
收敛标志 \code{converged} 和最大最优性误差 \code{kkt}。
}
\examples{
X <- cbind(x1 = c(-1, -1, 1, 1), x2 = c(-1, 1, -1, 1))
y <- 3 + 2 * X[, 1] + 0.1 * X[, 2]
fit <- lasso(X, y, lambda = 0.5)
fit$beta
fit$intercept + drop(X \%*\% fit$beta)
}
