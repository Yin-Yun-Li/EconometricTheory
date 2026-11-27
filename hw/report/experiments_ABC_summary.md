# Experiments A, B, C：核心概念

**一條主線：** CLT（純量）→ CLT（動差向量）→ GMM 估計量的漸近常態與檢定。
每一步都在問同一件事：**有限 $n$ 下，漸近分配近似得好不好？前提壞掉會怎樣？**

| | 研究對象 | 漸近結果 | 成立的關鍵 | 反例 / 失敗情況 |
|---|---|---|---|---|
| **A** | 樣本平均 $\bar Z_n$ | $\sqrt n(\bar Z_n-\mu)/\sigma \xrightarrow{d}\mathcal N(0,1)$ | 變異數有限 | Cauchy：$\bar Z_n\sim$ Cauchy，對所有 $n$ 都不收斂 |
| **B** | 動差 $\bar g_n=\frac1n\sum Z_ie_i$ | $\sqrt n\,\bar g_n\xrightarrow{d}\mathcal N(0,\Omega)$，$n\bar g_n'\Omega^{-1}\bar g_n\xrightarrow{d}\chi^2_\ell$ | 用**正確的** $\Omega=\mathbb E[e_i^2Z_iZ_i']$ | 誤用同質變異 $\Omega$：rejection rate 不降反升（$n=500$ 時 12.4%） |
| **C** | GMM 估計量 $\hat\beta$ | $\sqrt n(\hat\beta-\beta_0)\xrightarrow{d}\mathcal N(0,V_\beta)$，$J_n\xrightarrow{d}\chi^2_{\ell-k}$ | 工具變數有效：$\mathbb E[Z_ie_i]=0$ | 加入無效的 $Z_3$：$\hat\beta\to\beta^*\neq\beta_0$，CI 覆蓋率崩潰；$J$-test 檢出它 |

## 各實驗要點

**A — 純量 CLT。** 收斂速度取決於分配形狀：對稱的 $t_5$ 很快，偏態的 Exp(1)、Bernoulli(0.1) 較慢（偏態 $\to0$，峰度 $\to3$）。Cauchy 不滿足 CLT 的前提，所以永遠不會趨近常態。

**B — 向量 CLT。** $\Omega$ 在這裡扮演 A 中 $\sigma^2$ 的角色。只要 $\Omega$ 正確，二次式就收斂到 $\chi^2$，size 會趨近 5%。**光有 CLT 不夠，標準化用的變異數也必須正確**：異質變異下，同質變異公式的偏誤不會隨 $n$ 消失。

**C — GMM。** 因為 $\sqrt n(\hat\beta-\beta_0)$ 是 $\sqrt n\,\bar g_n(\beta_0)$ 的線性函數，B 的結果就直接傳遞到 $\hat\beta$。
- **漸近常態：** 隨 $n$ 增加，平均 $\to2$，變異數 $\to[V]_{22}/n$，95% 覆蓋率 $\to$ 95%（$n=10$ 時偏離很大）。
- **效率：** 在異質變異下，efficient weight $\Omega^{-1}$ 優於 2SLS（$2.506$ vs $2.723$，約 −8%）。但 $n$ 很小時，估計權重矩陣的成本可能把這個優勢抵銷。
- **$J$-test：** 工具變數有效時，size $\to$ 5%（11.3% $\to$ 5.1%）；$Z_3$ 無效時，power $\to1$。
- **效率權重救不了無效的動差條件。** 偏誤 $\approx0.14$ 不會隨 $n$ 消失，而標準誤會縮小，所以覆蓋率反而下降（$n=500$ 時約 40%）。

**一句話：** 漸近理論要成立，需要 (1) 有限動差、(2) 正確的變異數、(3) 有效的動差條件。A、B、C 各拿掉其中一項，展示結果如何失效。
