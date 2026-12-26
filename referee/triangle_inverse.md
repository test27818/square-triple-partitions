# 平方根长度的初等倒数和估计

本稿可直接替换 [triangle_rows.md 第 2 节](triangle_rows.md) 中 (6) 的引用与非单位频率降模步骤。只证本题用到的平方根附近前缀。方法与 [Bourgain–Garaev，*Kloosterman sums in residue rings*，定理 1–3、5](https://www.impan.pl/shop/publication/transaction/download/product/83636#page=2) 的格点计数、双线性放大相关。以下证明自包含，不用一般模数的多线性估计、短区间素数定理或高维筛定理。

## 1. 结论

记 $`L=\log X,\ L_2=\log L`$。固定 $`C>0,\ A_0>0`$。对任意整数 $`M\asymp X,\ 1\le N\le C\sqrt X`$ 及 $`(a,M)\le L^{A_0}`$，有

```math
 \boxed{\quad
 \left|\sum_{\substack{1\le n\le N\\(n,M)=1}}
            e_M(a\bar n)\right|
       \ll_{C,A_0}\sqrt X\,L^{-1/2} L_2^3 .
       \quad}                                                   \tag{1}
```

隐含常数也依赖 $`M\asymp X`$ 的固定比较常数，$`\bar n`$ 表示模 $`M`$ 的逆，$`e_M(v)=\exp(2\pi i v/M)`$。这里求和前缀允许任意短，误差按 $`\sqrt X`$ 计。特别地，对行计数中 $`h\le 2(\log X)^2,\ (A,M)\le2`$，直接取 $`a=hA`$。两个前缀相减并用 Fejér 核即可得到行稿 (7)。

## 2. 两种碰撞只需二维格点

固定模 $`M`$ 的剩余类 $`\lambda`$，令

```math
 \Lambda_\lambda=\{(v,w)\in\mathbb Z^2:w\equiv\lambda v\bmod M\}.
```

考察 $`|v|\le V,\ |w|\le W`$ 的格点。如果其中有两个线性无关的点，格点总数 $`\ll VW/M`$。证明如下。取非零格点 $`u`$，使 $`\rho=\max(|u_1|/V,|u_2|/W)`$ 最小。有 $`0<\rho\le1`$。盒内格点 $`v`$ 的 $`\det(u,v)`$ 是 $`M`$ 的倍数，绝对值至多 $`2\rho VW`$。至少有一个不为零，故可能值数目为 $`O(\rho VW/M)`$。对同一个值，所有点在一条平行于 $`u`$ 的线上，归一化坐标中间距至少 $`\rho`$，故至多 $`O(1/\rho)`$ 个。相乘即证。否则所有格点都在过原点的同一条直线上，且非零第一坐标的比值 $`w/v`$ 相同。

记 $`J_{2k}^\mathbb P(P)`$ 为两组各 $`k`$ 个取自 $`k<p\le P`$ 的素数倒数和模 $`M`$ 相等的有序解数。各数须与 $`M`$ 互素，允许相同。对任意整数 $`k\ge1`$，

```math
 J_{2k}^\mathbb P(P)
    \ll k!\left(1+\frac{kP^{2k-1}}M\right)P^k .                \tag{2}
```

确实，给定倒数和模 $`M`$ 的值 $`\lambda`$，每个有序组给一个点

```math
 v=p_1\cdots p_k,\quad w=\sum_i v/p_i,\qquad
 v\le P^k,\quad w\le kP^{k-1}.
```

独立情形用格点数界，每个点由第一坐标的唯一分解知至多 $`k!`$ 个排列。共线情形给同一个有理倒数和。由于所有素数都大于 $`k`$，多重集由有理数唯一决定。事实上把两组差乘以互异素数的积再逐个素数取模，两个重数之差模该素数为零，故相同。固定 $`\lambda`$ 的纤维数至多为上式右侧去掉 $`P^k`$ 的量级，再乘总元组数得 (2)。

对普通整数，记 $`J_4(Q)`$ 为两对不超过 $`Q`$ 的整数倒数和模 $`M`$ 相等的解数，仍只取与 $`M`$ 互素者。则

```math
 J_4(Q)\ll Q^2(\log(2Q))^6(1+Q^3/M).                          \tag{3}
```

此时取 $`v=bc,\ w=b+c`$，每点至多两个有序对。若相应盒内有独立点，用上述格点估计。其余 $`\lambda`$ 的碰撞全由有理数等式给出。固定一对 $`b,c`$，令 $`1/b+1/c=r/s`$ 既约。另一对 $`u,v`$ 满足

```math
 (ru-s)(rv-s)=s^2,\qquad ru-s>0,\quad rv-s>0 .
```

可能数目至多 $`\tau(s^2)\le\tau(b)^2\tau(c)^2`$，因为 $`s\mid bc`$。又 $`\sum_{b\le Q}\tau(b)^2\ll Q(\log(2Q))^3`$，逐素数幂用 $`(j+1)^2\le\binom{j+3}{3}`$，再按四个因子的前三个作调和求和即可。于是得到 (3)。

## 3. 一小一大的双线性和

记 $`g=(a,M)`$。对支撑在 $`k<p\le P`$ 的素数权 $`\alpha_p`$、$`1\le q\le Q`$ 的整数权 $`\beta_q`$，模不超过 1，非单位处置零。令

```math
 S=\frac1{P Q}\sum_{p,q}\alpha_p\beta_q e_M(a\bar p\bar q).
```

则

```math
 |S|^{4k}
 \le M g\ \frac{J_{2k}^\mathbb P(P)}{P^{2k}}\,
                 \frac{J_4(Q)}{Q^4}.                           \tag{4}
```

可令 $`P,Q`$ 为正整数。先对以 $`q`$ 为外层的平均用 $`k`$ 次凸性，内和 $`k`$ 次幂乘一个随 $`q`$ 的单位相位，使之成为模的 $`k`$ 次方。展开后对 $`k`$ 个 $`p`$ 的平均用柯西，吸收这些素数的权，展开模平方，得到

```math
 |S|^{2k}\le\left|\sum_{r,s\bmod M}\mu(r)\nu(s)e_M(ars)\right|.
```

$`\mu`$ 是 $`k`$ 个素数倒数的和的计数除以 $`P^k`$，$`\nu`$ 是两个 $`q`$ 的倒数差的带权计数除以 $`Q^2`$。用柯西和正交性，乘 $`a`$ 的纤维大小为 $`g`$，故右侧至多 $`\sqrt{Mg}\|\mu\|_2\|\nu\|_2`$。两差相等移项成两和相等，故得 (4)。

取

```math
 Y=\exp(\sqrt L\,L_2^2),\qquad Z=\exp(L/(200L_2)).
```

对 $`Y\le P\le2Z`$，取 $`Q=\lceil 2C\sqrt X/P\rceil`$，并取

```math
 k=\left\lfloor\frac{\log M}{2\log P}+\frac12\right\rfloor .
```

此时 $`P^{2k-1}\le M,\ P^k\ge\sqrt{M/P},\ k\ll\sqrt L/L_2^2,\ Q^3\gg M`$。由 (2)–(4)，当 $`g\le L^{A_0}`$ 时

```math
 |S|^{4k}\ll L^{A_0+6}(1+k)k!\,\frac Q{P^k}
             \ll_C L^{A_0+6}(1+k)k!\,P^{-1/2}.
```

所以 $`\log|S|\le-(\log P)/(8k)+O_{A_0,C}(L_2)\ll -L_2^4`$，即 $`|S|\le\exp(-c_1 L_2^4)`$ 对某绝对 $`c_1>0`$ 及充分大 $`X`$ 成立。这里用到 $`(\log P)/k\gg(\log P)^2/L\ge L_2^4`$。增加 $`k`$ 时不能直接把固定阶矩的隐含常数当绝对常数；(2)–(4) 已显式保留阶乘。

再加上 $`pq\le N`$ 也只损失 $`O(\log(2P))`$。对每个 $`q`$，把 $`[1,\min(P,\lfloor N/q\rfloor)]`$ 的指示函数在长度 $`P`$ 的循环群上作傅里叶展开。第 $`h`$ 个系数模至多 $`C'/(1+\min(h,P-h))`$，与 $`q`$ 无关的上界可提到和外，余下系数归入 $`\beta_q`$，相位归入 $`\alpha_p`$。逐频使用上式再求和即可。

## 4. 绝大多数整数有合适的小素因子

取 $`\mathcal P=\{p\text{ 素数}:Y<p\le Z\}`$，令 $`\omega(n)=\#\{p\in\mathcal P:p\mid n\}`$。一致于 $`N\le C\sqrt X`$，

```math
 \#\{n\le N:\omega(n)=0\}
 \ll_C \sqrt X\,L^{-1/2}L_2^3 .                               \tag{5}
```

给出初等细节。对 $`u\ge3`$ 有

```math
 \prod_{p\le u}(1-1/p)^{-1}\asymp\log u .
```

下界只取展开中 $`n\le u`$ 的各项。上界令 $`s=1+1/\log u`$，则 $`\prod_{p\le u}(1-p^{-s})^{-1}\le\zeta(s)\le1+\log u`$。原乘积与它的对数比至多 $`O(1)+\sum_{p\le u}(\log p)/(p\log u)=O(1)`$。最后一个和按二分区间，用 $`\sum_{p\le u}\log p\ll u`$，它由 $`\prod_{n<p\le2n}p\mid\binom{2n}n\le4^n`$ 及二分求和得到。因此 $`\prod_{p\in\mathcal P}(1-1/p)\ll\log Y/\log Z\ll L^{-1/2}L_2^3`$，且 $`A=\sum_{p\in\mathcal P}1/p\le 2L_2`$ 对充分大 $`X`$ 成立。

令 $`R=2\lceil10L_2\rceil`$，容斥取至偶数 $`R`$ 项给未筛数上界。取整误差至多 $`O((R+1)Z^R)\ll X^{1/8}`$。主项与 $`N\prod_{p\in\mathcal P}(1-1/p)`$ 的差至多

```math
 N\sum_{j>R} A^j/j!\ll N L^{-3}.
```

因为相邻项比至多 $`1/10`$，首项至多 $`(eA/(R+1))^{R+1}`$。这证明 (5)。

## 5. 恢复原来的整数权

对 $`\omega(n)>0`$ 按每个 $`p\in\mathcal P,\ p\mid n`$ 分摊 $`1/\omega(n)`$。若 $`n=pq`$ 且 $`p\nmid q`$，此权等于 $`1/(1+\omega(q))`$，只依赖 $`q`$。将所有情形都改用后一个权，总代价至多

```math
 \sum_{p\in\mathcal P}\lfloor N/p^2\rfloor\ll N/Y .
```

对 $`p`$ 用二分区间 $`(P/2,P]`$，首末块只需截断素数权，可取整数 $`P`$ 满足 $`Y\le P\le2Z`$。$`q\le Q`$，全部 $`p>k`$，并有 $`PQ=O_C(\sqrt X)`$。把 $`(q,M)=1,\ (p,M)=1`$ 分别放入两种权，$`1/(1+\omega(q))`$ 也只放入 $`\beta_q`$。因 $`\overline{pq}=\bar p\bar q\bmod M`$，第 3 节的带 $`pq\le N`$ 估计适用。至多 $`O(L)`$ 个区间，合计

```math
 \ll_C \sqrt X\, L^2\exp(-c_1 L_2^4).
```

加上 (5) 与平方因子误差即得 (1)。全证没有对 $`M`$ 的素因子个数或各自大小加限制。
