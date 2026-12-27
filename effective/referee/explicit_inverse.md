# 平方根附近的显式倒数和与矩形计数

取自然对数 $`L=\log X,\ \ell=\log L`$。以下全篇假设

```math
                   L\ge10^{12},\qquad X/10000\le M\le2X .          \tag{1}
```

证明只用整数容斥、二维格点、有限傅里叶分析及下文写出的初等素数界。比 [triangle_inverse.md](../../referee/triangle_inverse.md) 多保留了未标记部分与模数的互素密度。允许 $`M`$ 是任意合数，无须预设其分解形式。

## 1. 可以直接代入的结论

记 $`\Phi(M)=\varphi(M)/M`$，取

```math
 Y=\exp(10\sqrt{L\ell}),\quad Z=X^{.12},\qquad
 \mathcal P=\{p\text{ 素数}:Y<p\le Z\}.
```

对 $`1\le N\le20\sqrt X,\ (a,M)\le L^4`$ 有

```math
 \left|\sum_{\substack{1\le n\le N,\ (n,M)=1\\
                       n\text{ 含 }\mathcal P\text{ 中的素因子}}}
                         e_M(a\bar n)\right|
               \le \sqrt X L^{-17} .                            \tag{2}
```

在任意区间 $`I\subseteq[1,20\sqrt X]`$ 中，未标记且与 $`M`$ 互素的整数个数不超过

```math
             180\,|I|\Phi(M)\sqrt{\ell/L}+2X^{.48}.             \tag{3}
```

这里以及下文 $`|I|`$ 是实长度，允许开闭端点。若需要原始前缀和，可将 (2)、(3) 直接相加。

**矩形引理。** 对 $`(A,M)\le2`$ 和任意长度至多 $`2X`$ 的实区间 $`J`$，令

```math
 C(I,J)=\#\{u\in I,\ v\in J:\ (u,M)=1,\ v\equiv A\bar u\bmod M\}.
```

则

```math
 \boxed{\quad
 \left|C(I,J)-|I|\Phi(M)\frac{|J|}{M}\right|
 \le 180|I|\Phi(M)\sqrt{\ell/L}+1000\sqrt X/L^2 .
 \quad}                                                         \tag{4}
```

(3) 只作一次总数估计，不逐频放大，这比对完整逆元和逐项求绝对值节省一项 $`\log L`$。

## 2. 显式初等素数界

令 $`\vartheta(y)=\sum_{p\le y}\log p`$。对整数 $`n\ge1`$，有
$`\vartheta(2n)-\vartheta(n)\le 2n\log2`$，因为相应素数积整除 $`\binom{2n}n`$。在二的幂上求和并向上取最近二次幂，得 $`\vartheta(y)\le 4y\log2<3y`$。再用

```math
 \sum_{p\le n}\lfloor n/p\rfloor\log p\ \le\ \log(n!)\
 \le n\sum_{p\le n}\frac{\log p}{p-1},\qquad
 \log(n!)\ge n\log n-n+1,
```

以及 $`\sum_{m\ge2}\log m/(m(m-1))<3`$（用 $`\log m/(m(m-1))\le 2\log m/m^2`$，从 2 起作积分上界），得对实 $`y\ge2`$

```math
 -5\le A(y)-\log y\le3,\quad A(y)=\sum_{p\le y}\frac{\log p}p,
 \qquad \sum_{p\le y}\frac{\log p}{p-1}\le\log y+6.             \tag{5}
```

对 $`1/\log y`$ 分部求和，因此

```math
 \left|\sum_{Y<p\le Z}\frac1p-\log\frac{\log Z}{\log Y}\right|
                    \le15/\log Y .
```

于是 $`\prod_{Y<p\le Z}(1-1/p)\le1.001\,\log Y/\log Z`$。还需下列简单乘积上界。取 $`s=1+1/\log y`$，比较欧拉乘积时

```math
 \log\!\prod_{p\le y}\frac{1-p^{-s}}{1-1/p}
       \le\frac1{\log y}\sum_{p\le y}\frac{\log p}{p-1}
       \le1+\frac6{\log y}.
```

故

```math
             \prod_{p\le y}(1-1/p)^{-1}
                 \le (1+\log y)\exp(1+6/\log y).                \tag{6}
```

其中用到 $`\zeta(s)\le1+1/(s-1)`$，由积分比较得出。

## 3. 未标记部分的上界

筛掉所有 $`\mathcal P`$ 中的素数以及 $`p\le Y`$ 中整除 $`M`$ 的素数，记这些素数的乘积为 $`P_*`$。取 $`R=X^{.24}`$，

```math
 G=\sum_{\substack{d\le R\\d\mid P_*}}\frac1{\varphi(d)}.
```

给出筛上界的短证。对 $`d\le R,\ d\mid P_*`$，令

```math
 \lambda_d=\frac{\mu(d)d}{\varphi(d)G}
        \sum_{\substack{v\le R/d,\ v\mid P_*\\(v,d)=1}}
                   \frac1{\varphi(v)},
```

其余取零。则 $`\lambda_1=1,\ |\lambda_d|\le1`$，因为每个内和中的 $`v`$ 可再乘任一 $`d`$ 的约数，合计系数 $`d/\varphi(d)`$，仍包含在 $`G`$ 中。莫比乌斯反演给

```math
 \sum_{d:\ r\mid d}\lambda_d/d=\mu(r)/(\varphi(r)G)
           \quad(r\le R,\ r\mid P_*).
```

所以在 $`I`$ 中用 $`(\sum_{d\mid n}\lambda_d)^2`$ 作上界，主项因
$`(d,e)=\sum_{r\mid d,\ r\mid e}\varphi(r)`$ 恰为 $`|I|/G`$，取整误差至多 $`R^2`$。这也适用于单点区间。

在所有 $`d\mid P_*`$ 上以 $`1/\varphi(d)`$ 归一化，素数各自以 $`1/p`$ 的概率选入。故 $`\mathbb E\log d\le.12L+3`$。Markov 给

```math
             G\ge .499\prod_{p\mid P_*}(1-1/p)^{-1}.
```

$`p\mid M,\ p>Y`$ 的倒数和至多 $`\log(2X)/(Y\log2)`$，补回这些因子最多付 $`1.001`$。从而

```math
  G^{-1}\le\frac{1.001^2}{.499}\frac{10}{.12}\Phi(M)\sqrt{\ell/L}
            \le180\,\Phi(M)\sqrt{\ell/L}.
```

这证明 (3)，尚有一倍 $`R^2`$ 取整余量。这里没有引用筛引理中未定的常数。

## 4. 标记部分

### 4.1 格点与双线性

对 [triangle_inverse 第 2 节](../../referee/triangle_inverse.md) 的矩形格 $`|v|\le V,\ |w|\le W,\ w\equiv\lambda v\bmod M`$，若有两个独立向量，则格点数至多 $`18 VW/M`$。确实取归一化最大模最小的非零向量，归一化长度为 $`\delta\le1`$。行列式是 $`M`$ 的倍数且绝对值至多 $`2\delta VW`$。至少一个非零，故至多 $`6\delta VW/M`$ 个可能值，每个值至多 $`3/\delta`$ 个点。

给 $`k<p\le P`$ 的素数及 $`q\le Q`$ 的整数，均要求与 $`M`$ 互素。记 $`J^\mathbb P_{2k}(P),J_4(Q)`$ 为两组 $`k`$ 个素数倒数和相等、两对普通整数倒数和相等的模 $`M`$ 有序解数。由前述独立格点界及该稿的有理数碰撞证明，

```math
 J^\mathbb P_{2k}(P)\le 25k!(1+kP^{2k-1}/M)P^k,\quad
 J_4(Q)\le100 Q^2 L^6(1+Q^3/M) .                              \tag{7}
```

第二式在下文的 $`Q`$ 范围使用：独立格的点数至多 $`36Q^3/M`$，每点至多两个排列；共线部分由 $`(\sum_{n\le Q}\tau(n)^2)^2\le Q^2(1+\log Q)^6\le Q^2 L^6`$。第一式的共线部分只付 $`k!`$，因每个素数大于 $`k`$。写 $`S=(PQ)^{-1}\sum_{p,q}\alpha_p\beta_q e_M(a\bar p\bar q)`$，系数模至多 1。由该稿式 (4) 的两次凸性和正交性，恰有

```math
        |S|^{4k}
         \le M(a,M)J^\mathbb P_{2k}(P)J_4(Q)/(P^{2k}Q^4).
```

这个不等式没有省略常数；其证明可独立于本节的参数使用。

### 4.2 常数代入

将 $`Y<p\le Z`$ 切成二分段 $`P/2<p\le P`$，允许截去端段，$`Y\le P\le2Z`$，$`P`$ 为二的幂。置

```math
 Q=\lceil40\sqrt X/P\rceil,\qquad
 k=\left\lfloor\frac{\log M}{2\log P}+\frac12\right\rfloor.
```

(1) 给

```math
 4\le k\le .57L/\log P,\quad P^{2k-1}\le M,\quad
 P^k\ge\sqrt{M/P},\quad Q^3\ge M,\quad PQ\le41\sqrt X.
```

例如 $`k\le(\log M+\log P)/(2\log P)`$，$`\log P\le .12L+\log 2`$。所有段中的 $`p`$ 都大于 $`k`$。代入 (7)，由 $`Q/P^k\le4100/\sqrt P`$ 得

```math
              |S|^{4k}\le 10^8 (k+1)!\,L^{10} P^{-1/2}.
```

因 $`\log(10^8)\le\ell,\ k+1\le\sqrt L`$，

```math
 \log|S|\le\left(\frac{11}{4k}+\frac{k+1}{8k}\right)\ell
                -\frac{\log P}{8k}
      \le\left(\frac{11}{16}+\frac5{32}-\frac{100}{8\cdot.57}\right)\ell
      <-20\ell .                                                \tag{8}
```

令 $`\omega(q)`$ 为 $`\mathcal P`$ 中整除 $`q`$ 的不同素数个数，取 $`\beta_q=1/(1+\omega(q))`$，并排除非单位。对 $`n=pq`$ 以 $`1/\omega(n)`$ 分摊原和，$`p\nmid q`$ 时正好得到这个 $`\beta_q`$。其余的总替换误差至多 $`\sum_{p>Y}N/p^2\le40\sqrt X/Y`$。条件 $`pq\le N`$ 在模 $`P`$ 的循环群上按 $`p`$ 展开，区间指示的第 $`j`$ 个系数模至多 $`\min(1,1/(2\min(j,P-j)))`$，零频取 1 作上界。所有系数的统一上界之和至多 $`2+\log P\le L`$。每个频率的归一化系数可并入 $`q`$ 权，$`p`$ 端只多一个相位。二分段数至多 $`L`$。故由 (8) 总损失至多

```math
                 41\sqrt X L^{-18}+40\sqrt X/Y\le\sqrt X L^{-17}.
```

即得 (2)。

## 5. 从前缀到矩形

取 $`H_1=\lfloor L^4/2\rfloor,\ \delta=L^{-2}`$。在模 $`M`$ 的圆上把 $`J/M`$ 分成完整周期与一段弧，先按半开区间计数。用积分为 1 的 Fejér 核 $`H_1^{-1}|\sum_{j=0}^{H_1-1}e^{2\pi ijt}|^2`$，其在 $`\|t\|\ge\delta`$ 的积分至多 $`1/(2H_1\delta)\le 2/L^2`$。弧两端各扩大或缩小 $`\delta`$，卷积再加减这个常数，得到逐点上下界。零频偏差至多 $`4/L^2`$，其余频率系数模至多 $`1/|j|`$。频率加权总误差用 $`2\sum_{j<H_1}1/j\le10\ell`$ 和 (2) 的两个前缀，因 $`(jA,M)\le2H_1\le L^4`$。对标记部分，弧计数与标记数乘弧长的差至多

```math
        (20\sqrt X+1)\,4/L^2 + 20\ell\sqrt X L^{-17}.
```

对未标记部分单个单位落入弧与弧长之差至多 1，所以只付一次 (3)。

全部单位个数和 $`|I|\Phi(M)`$ 的差至多 $`2^{\omega_{\rm all}(M)}`$，这里 $`\omega_{\rm all}`$ 计全部不同素数。将 $`p\ge1024`$ 的每个 2 直接放入 $`p^{1/10}`$，得到

```math
         2^{\omega_{\rm all}(M)}\le 2^{1024}M^{1/10}\le X^{.11}.
```

该误差只乘 $`|J|/M\le20000`$。改变 $`J`$ 的端点开闭至多多计两个给定整数，每个至多两个逆元类，而 $`|I|<M`$。$`I`$ 的端点通过前缀取整即可。以上与 $`2X^{.48}`$ 合计小于 $`1000\sqrt X/L^2`$，证毕。
