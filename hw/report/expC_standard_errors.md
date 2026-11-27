# Experiment C：Asymptotic standard error 是什麼

## 三個層次

**1. 真正的 sampling sd**（固定 $n$，無限次重抽下 $\hat\beta_2$ 的標準差；現實拿不到，用 Monte Carlo 近似）

$$
\operatorname{sd}(\hat\beta_2) \approx \sqrt{\frac{1}{R-1}\sum_{r=1}^{R}\left(\hat\beta_{2,r}-\bar{\hat\beta}_2\right)^2}, \qquad R = 2000
$$

**2. 漸近近似**（CLT 推出的極限公式，代入母體的 $Q,\Omega$；不隨機）

$$
\sqrt{\frac{[V_\beta]_{22}}{n}}, \qquad
V_\beta = (Q^\top W Q)^{-1} Q^\top W \Omega W Q (Q^\top W Q)^{-1}
$$

**3. Asymptotic standard error**（每次 replication 用該份樣本算；是 1 的估計值，隨機）

$$
\operatorname{se}_r(\hat\beta_2) = \sqrt{\frac{[\hat V_\beta]_{22}}{n}}, \qquad
\hat Q = \frac{1}{n}Z^\top X, \qquad
\hat\Omega = \frac{1}{n}\sum_{i=1}^n \hat e_i^2 Z_i Z_i^\top
$$

「asymptotic」指的是公式來自極限分配，不是指重抽很多次。

## 兩個估計式的 $\hat V_\beta$

**2SLS**：$\hat W = \left(\tfrac{1}{n}Z^\top Z\right)^{-1}$（DGP 異質變異，必須用 sandwich）

$$
\hat V_\beta = (\hat Q^\top \hat W \hat Q)^{-1}\hat Q^\top \hat W \hat\Omega \hat W \hat Q\,(\hat Q^\top \hat W \hat Q)^{-1}
$$

**Two-step GMM**：$\hat W = \hat\Omega^{-1}$（$\hat\Omega$ 用 2SLS 殘差）

$$
\hat V_\beta = (\hat Q^\top \hat\Omega^{-1}\hat Q)^{-1}
$$

## Coverage

$$
\widehat{\text{coverage}} = \frac{1}{R}\sum_{r=1}^R \mathbf{1}\left\{\left|\hat\beta_{2,r}-\beta_{2,0}\right| \le 1.96\,\operatorname{se}_r\right\}
$$

## 對照 hw2 Part V

| hw2 Part V | Experiment C |
|---|---|
| Step 2：一份樣本的 $s^2(X^\top X)^{-1}$ | 層次 3：$\operatorname{se}_r$（但要每次 replication 都算） |
| Step 4：1000 次 $\hat\theta$ 的 empirical variance | 層次 1：Monte Carlo variance |
| Limiting variance $Q^{-1}\sigma^2/n$ | 層次 2：$[V_\beta]_{22}/n$（用 $n=10^6$ 數值近似） |

## 每個 $n$ 的表

| $n$ | 估計式 | $\widehat{\operatorname{Var}}_{MC}\big[\sqrt n(\hat\beta_2-\beta_2)\big]$ | $[V_\beta]_{22}$ | $\overline{\sqrt n\,\operatorname{se}_r}$ | 95% coverage |
|---|---|---|---|---|---|

---

## 為什麼 Monte Carlo 要算 2000 個 $\hat\beta$ 的變異數

### 1. $\hat\beta$ 是一個隨機變數

$\hat\beta_2$ 是樣本的函數：

$$
\hat\beta_2 = g(Y_1,X_1,Z_1,\dots,Y_n,X_n,Z_n)
$$

樣本是隨機抽出來的，所以 $\hat\beta_2$ 也是隨機的。換一份樣本就會得到不同的 $\hat\beta_2$。
它的機率分配就是 **sampling distribution**，記作 $F_n$。

我們真正關心的是：

$$
\operatorname{Var}(\hat\beta_2) = \operatorname{Var}_{F_n}(\hat\beta_2) \quad\text{（固定 } n \text{）}
$$

### 2. 這個變異數算不出來

$\hat\beta_{2}$ 是 $(X^\top Z W Z^\top X)^{-1}X^\top Z W Z^\top Y$ 這種非線性的東西，$n=30$ 時它的精確分配沒有公式。
理論只給得出 $n\to\infty$ 時的近似：

$$
\sqrt n(\hat\beta_2-\beta_2)\xrightarrow{d}\mathcal N\big(0,[V_\beta]_{22}\big)
\quad\Longrightarrow\quad
\operatorname{Var}(\hat\beta_2)\approx \frac{[V_\beta]_{22}}{n}
$$

但這只是「近似」。$n=30$ 時到底準不準，理論本身回答不了。

### 3. Monte Carlo：直接從 $F_n$ 抽樣

因為 DGP 是我們自己設定的，可以重複做「抽一份大小為 $n$ 的樣本 → 算 $\hat\beta_2$」：

$$
\text{第 } r \text{ 次：}\ \text{新樣本}^{(r)} \ \longrightarrow\ \hat\beta_{2,r}, \qquad r=1,\dots,R
$$

每次樣本彼此獨立，所以

$$
\hat\beta_{2,1},\dots,\hat\beta_{2,R} \ \overset{iid}{\sim}\ F_n
$$

**這 2000 個 $\hat\beta$ 就是從 sampling distribution 抽出來的 2000 個觀察值。**

### 4. 用 LLN 估計 $\operatorname{Var}(\hat\beta_2)$

既然有 $F_n$ 的 iid 樣本，就用樣本變異數去估母體變異數（大數法則，$R\to\infty$）：

$$
\frac{1}{R-1}\sum_{r=1}^{R}\big(\hat\beta_{2,r}-\bar{\hat\beta}_2\big)^2
\ \xrightarrow{p}\ \operatorname{Var}_{F_n}(\hat\beta_2)
$$

直方圖、Q–Q plot、偏態、峰度也是同樣的道理：它們都在描述 $F_n$ 的形狀。

### 5. 兩層「樣本」不要混在一起

| | 樣本大小 | 每個觀察值 | 用來估計 |
|---|---|---|---|
| 資料層 | $n$（10, 30, 100, 500） | $(Y_i,X_i,Z_i)$ | $\beta$ |
| Monte Carlo 層 | $R=2000$ | $\hat\beta_{2,r}$ | $\hat\beta_2$ 的分配 $F_n$ |

$R$ 越大，只會讓我們對 $F_n$ 看得越清楚，但 $F_n$ 本身不會改變。
$n$ 越大，$F_n$ 本身才會改變，越來越接近常態。

### 6. 所以它在實驗裡的角色是「標準答案」

$$
\underbrace{\widehat{\operatorname{Var}}_{MC}(\hat\beta_2)}_{\text{標準答案（只有模擬拿得到）}}
\quad\text{vs.}\quad
\underbrace{[V_\beta]_{22}/n}_{\text{漸近理論}}
\quad\text{vs.}\quad
\underbrace{\operatorname{se}_r^2}_{\text{實證上用一份樣本估的}}
$$

實驗要檢查的是：後兩個用 CLT 推出來的東西，在有限的 $n$ 下能不能逼近第一個。

---

## Experiment A、B、C 其實做的是同一件事

### Experiment A：用母體的 $\sigma$ 標準化

$$
T_n = \frac{\sqrt n(\bar Z_n-\mu)}{\sigma}
$$

$\mu,\sigma$ 是母體參數，因為分配是你指定的，所以直接知道（例如 $\operatorname{Exp}(1)$ 的 $\sigma=1$）。
重抽 $R=2000$ 次得到 $T_{n,1},\dots,T_{n,R}$，你的 Table「Variance」那一欄（$1.028, 0.979,\dots$）**就是這 2000 個 $T_n$ 的樣本變異數**，拿來跟 $1$ 比。

### Experiment C：完全照抄，把 $\sigma$ 換成 $\sqrt{[V_\beta]_{22}}$

$$
T_n = \frac{\sqrt n(\hat\beta_2-\beta_2)}{\sqrt{[V_\beta]_{22}}}
$$

$[V_\beta]_{22}$ 也是母體參數，地位跟 A 的 $\sigma^2$ 一模一樣。
唯一差別：$\sigma^2$ 有公式直接算；$V_\beta$ 裡的

$$
Q=\mathbb E[Z_iX_i^\top],\qquad \Omega=\mathbb E[e_i^2Z_iZ_i^\top]
$$

牽涉 $\exp(0.5X_{1i})$ 異質變異和內生性，手算很麻煩，所以用一份 $n=10^6$ 的大樣本數值近似。
這跟你在 Experiment B 用 $10^6$ 次抽樣近似 $\Omega$ 是同一招。

然後一樣算 2000 個 $T_n$ 的 mean、variance、skewness、kurtosis，畫直方圖和 Q–Q plot，拿來跟 $\mathcal N(0,1)$ 比。

注意：

$$
\widehat{\operatorname{Var}}_{MC}(T_n)\approx 1
\quad\Longleftrightarrow\quad
\widehat{\operatorname{Var}}_{MC}\big[\sqrt n(\hat\beta_2-\beta_2)\big]\approx [V_\beta]_{22}
$$

所以「算 2000 個 $\hat\beta$ 的變異數跟 $[V_\beta]_{22}$ 比」**就是** Experiment A 表格裡的「Variance 跟 1 比」，只是沒先除掉而已。
你在 Experiment B 也做過一次：$S_n$ 各分量的 Variance（$5.483\to6.039$）跟 $\hat\Omega$ 對角線（$6.016$）比。

| | 統計量 | 用來標準化的「母體」量 | 母體量怎麼得到 |
|---|---|---|---|
| A | $\sqrt n(\bar Z_n-\mu)$ | $\sigma^2$ | 公式 |
| B | $S_n=n^{-1/2}\sum Z_ie_i$ | $\Omega$ | $10^6$ 次數值近似 |
| C | $\sqrt n(\hat\beta_2-\beta_2)$ | $[V_\beta]_{22}$ | $n=10^6$ 數值近似 |

### C 多出來的一步：feasible 版本（A 沒有做）

A 是 infeasible 的：實證上不知道 $\sigma$，要用樣本標準差 $s_n$ 取代，才得到真正可以用的 $t$ 統計量

$$
t_n=\frac{\sqrt n(\bar Z_n-\mu)}{s_n}.
$$

Experiment C 要求報 standard error 和 coverage，就是要把這一步做出來：

$$
t_r=\frac{\hat\beta_{2,r}-\beta_2}{\operatorname{se}_r},\qquad
\operatorname{se}_r=\sqrt{[\hat V_\beta]_{22}/n}\ \ \text{（每份樣本自己算）}
$$

$$
\text{coverage}=\frac1R\sum_{r=1}^R\mathbf 1\{|t_r|\le1.96\}
$$

### 總結：C 裡有兩個標準化

| | 分母 | 對應 A 的 | 回答的問題 |
|---|---|---|---|
| infeasible | $\sqrt{[V_\beta]_{22}}$（母體） | $\sigma$ | $\hat\beta$ 的分配有沒有趨近常態？（CLT 本身） |
| feasible | $\sqrt n\,\operatorname{se}_r$（樣本） | $s_n$ | 實證上用的 $t$ 檢定、CI 準不準？ |
