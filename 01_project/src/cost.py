import numpy as np
from scipy.special import gammaln
from scipy.optimize import minimize_scalar

# ---------------------------------------------------------
# 辅助函数：计算 log(Beta(x, y))，即 lgamma(x) + lgamma(y) - lgamma(x+y)
# ---------------------------------------------------------
def log_beta(x, y):
    return gammaln(x) + gammaln(y) - gammaln(x + y)


# ---------------------------------------------------------
# 1. 普通二项分布的 Cost 函数
# 接口：传入 K (总克隆 reads), N (总 reads)
# ---------------------------------------------------------
def get_seg_binomial(K, N):
    """
    计算普通二项分布的最优段 Cost。
    K: 段内克隆 reads 总数 (sum of k_i)
    N: 段内总 reads 总数 (sum of n_i)
    """
    if K == 0 or K == N:
        # 避免 log(0)
        return 0.0, K / N if N > 0 else 0.0
    
    # 最大似然估计
    mu_hat = K / N
    
    # 负对数似然 (忽略了组合数常数项)
    cost = -(K * np.log(mu_hat) + (N - K) * np.log(1 - mu_hat))
    
    return cost, mu_hat


# ---------------------------------------------------------
# 2. Beta-二项分布的 Cost 函数
# 接口：传入 k 数组, n 数组, 以及离散度 v
# ---------------------------------------------------------
def get_seg_betabinomial(k, n, v):
    """
    计算 Beta-二项分布的最优段 Cost。
    k: 段内各个时间点的克隆 reads 数 (numpy array)
    n: 段内各个时间点的总 reads 数 (numpy array)
    v: 离散度参数 (dispersion)，假定已知
    """
    # 检查边界情况（全是0或全是满的）
    if np.sum(k) == 0 or np.sum(k) == np.sum(n):
        return 0.0, 0.0 if np.sum(k) == 0 else 1.0

    # 定义负对数似然函数（目标是最小化它）
    def neg_log_lik(mu):
        # 防止 mu 跑到 (0, 1) 外面导致数学错误
        mu = np.clip(mu, 1e-9, 1 - 1e-9)
        
        # 根据 mu 和 v 算 Beta 分布的两个形状参数
        beta1 = mu * v
        beta2 = (1 - mu) * v
        
        # 计算对数 Beta 函数
        # 公式: log B(k_i + beta1, n_i - k_i + beta2) - log B(beta1, beta2)
        log_lik_terms = log_beta(k + beta1, n - k + beta2) - log_beta(beta1, beta2)
        
        # 负对数似然 = -求和
        return -np.sum(log_lik_terms)

    # 使用数值优化找最优的 mu (在 0 到 1 之间找)
    # bounds=(0,1) 限制范围，method='bounded' 适合单变量有界优化
    res = minimize_scalar(neg_log_lik, bounds=(0, 1), method='bounded', options={'xatol': 1e-6})
    
    return res.fun, res.x


# ---------------------------------------------------------
# 测试 / 演示代码
# ---------------------------------------------------------
if __name__ == "__main__":
    # 假设我们在测试一个段，里面有 5 个时间点
    # 每个时间点的克隆 reads 数 k，总 reads 数 n
    k_data = np.array([10, 12, 15, 11, 13])
    n_data = np.array([1000, 1000, 1000, 1000, 1000])
    
    # --- 测试普通二项 ---
    K = np.sum(k_data)
    N = np.sum(n_data)
    cost_binom, mu_binom = get_seg_binomial(K, N)
    print(f"--- 普通二项分布 ---")
    print(f"Cost: {cost_binom:.4f}")
    print(f"最优 mu: {mu_binom:.4f}  (也就是 K/N = {K/N:.4f})")
    
    # --- 测试 Beta-二项 ---
    # 假设通过健康人数据，我们拟合出离散度 v = 50 (v越大，波动越大)
    v_dispersion = 50.0 
    cost_beta, mu_beta = get_seg_betabinomial(k_data, n_data, v_dispersion)
    print(f"\n--- Beta-二项分布 (v={v_dispersion}) ---")
    print(f"Cost: {cost_beta:.4f}")
    print(f"最优 mu: {mu_beta:.4f}  (注意：它可能不等于 K/N，因为受 v 影响)")
