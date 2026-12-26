# 大素数的替换与整端的任意有界测试

这是 [主证明](near-perfect.md) 中唯一用到近期行列式估计的步骤。所有变量取正整数。写

```math
 K=N^{1/2},\qquad x=NK,\qquad L=\log x,\qquad
 Z=\exp(L^{0.24}),\quad V(Z)=\prod_{\ell\le Z,\ \ell\ {\rm prime}}(1-1/\ell).
```

令

```math
 \pi_*(m)=(\log m)\mathbf1_{m\ {\rm prime}},\qquad
 \nu(m)=\mathbf1_{P^-(m)>Z}/V(Z).
```

以下 $`\asymp`$ 允许固定的上下常数。给定 $`\delta>0`$，令

```math
 N^\delta\le U\le N^{1/2-\delta},\quad
 Q=U,\quad S=K/U,\quad M=KU,\quad Y=N/U.
```

**替换引理。** 在 $`m\asymp M,\ y\asymp Y,\ q\asymp Q,\ c\asymp N`$ 的任意四个子区间内，取 $`q`$ 为素数。给定 $`|b_c|\le1`$，固定模数 $`D`$，以及只依赖于 $`\gcd(p,D),\gcd(y,D),\gcd(c,D)`$ 的有界函数 $`W`$，有

```math
 \sup_{|b_c|\le1}\left|
 \sum_{my-2=pqc}(\pi_*(m)-\nu(m))(\log q)b_c W
 \right|=o(x).                                                     \tag{1}
```

这里 $`p`$ 无单独区间约束，方程自动给出 $`p\asymp S`$。可另乘这些四个尺度归一化变量的固定连续函数。各尺度在上述范围内的误差一致。任意有限种固定局部权的常数可取共同上界。

## 一　引用的精确位置

采用下列两份预印本的解析估计。

* O 为 OpenAI, [The Poisson–Dirichlet law for prime predecessors](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/paper.pdf)，2026-09-24 版本，第 3 至 5 节，特别是 (3.8)、(3.15)–(3.20)、命题 4.1、(4.58)、引理 5.2–5.3 及命题 5.1 的证明。[原文转排，便于检索公式](https://wcook04.github.io/plectis-atlas/papers/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026.html)。
* H 为 Hu、Lü、Wang、Wu，[On the higher-order Titchmarsh divisor problem](https://arxiv.org/pdf/2611.12756v1#page=11)，第 4.1 节引理 4.1 的证明，特别是第 12–15 页固定移位的行列式配对估计。使用其中的 $`a=2`$，即该文的 $`h=-2`$。

下文会引用证明内部的估计，并明确验证放宽系数支撑的地方。若只接受 O 定理 3.1 或 H 引理 4.1 的最后陈述，那两条陈述都不足以直接推出 (1)。原因有二，测试 $`b_c`$ 无乘法不变性，$`y`$ 也可有很小的素因子。本文未独立重证两文的长矩估计。

### 1.1　抽走一组标记之后的二次矩

取不交的素数带

```math
 \mathcal P_i=\{\ell\ {\rm prime}:\ \exp(L^{a_i})\le\ell\le
 \exp(2L^{a_i})\},\quad 0.1<a_1<\cdots<a_k<0.2,\quad
 V_i=\sum_{\ell\in\mathcal P_i}1/\ell\sim\log 2 .
```

令 $`\mathcal B=\bigcup_i\mathcal P_i`$，$`A`$ 每带各取一个素数相乘，$`v=\prod_i V_i^{-1}`$。固定光滑倍长分割函数 $`\eta`$，支撑于 $`[1,4]`$。取 $`A\asymp T`$ 的分块，$`T=\exp(O_k(L^{0.2}))`$。定义

```math
 \alpha_m=\mathbf1_I(m)\left(\mathbf1_{m\ {\rm prime}}
       -\frac{\mathbf1_{P^-(m)>Z}}{V(Z)\log m}\right),
```

其中 $`I`$ 为倍长块的子区间。记 $`\beta_y`$ 为另一倍长块内的系数，满足 $`|\beta_y|\le1`$，只要某个 $`\ell\in\mathcal B`$ 整除 $`y`$ 就取零。两个倍长块长度尺度的乘积 $`\asymp x`$，各自 $`\ge x^{\delta'}`$，此处取充分小的固定 $`\delta'>0`$。所用的二次矩界为

```math
 \mathcal Q_T=\sum_h\left|
       v\sum_{my-2=Ah}\eta(A/T)\alpha_m\beta_y
                   \right|^2 \ll x T L^{-E}.                      \tag{2}
```

对任给 $`E>0`$ 可先取 $`k`$ 足够大，再选带指数。阈值和常数可依赖已固定的各指数，而 $`k`$ 的下限与这些指数无关。

**从 O 与 H 到 (2) 的支撑核查。** 展开平方，两端分别为 $`my-2=Ah,\ rs-2=Bh`$。H 第 12 页的 $`\mathcal Q_Y`$ 即此平方和，那里用 $`Y`$ 表示本文的 $`T`$。在原文中 $`y,s`$ 也要求无 $`\le Z`$ 的素因子。以下逐处给出变化。

1. 略去 $`\gcd(A,B)>1`$ 的项只用 H (4.2) 的绝对约数矩上界。其证明将 $`\tau^2`$ 放大成四重约数函数，删去最大因子后按余下模数数等差数列，与 $`\beta`$ 的支撑无关。共用素数的 $`A,B`$ 对只有 $`O_k(T^2\exp(-L^{0.1}))`$ 个，故损失对任意 $`E`$ 可忽略。其余条件等价于

```math
 t=Bmy-Ars=2(B-A).
```

2. 小弧部分引用 H (4.3)–(4.5) 及第 14 页末的带辅助表配对界。为说明适用范围，记 $`D'`$ 为辅助表共有素数之积，按 $`D'\asymp d_0`$ 分块。H 使用 O 命题 4.1 的固定移位版本，经 O (3.19)–(3.21)，对满足 O (3.18) 范数界的表上常值端点向量，每块配对为 $`O(d_0 T x L^{-E_1+C_*})`$。这个算子矩不含 $`\alpha,\beta`$。恢复系数所用的两个位置是

```math
          (D'B m,s),\qquad (D'A r,y).
```

   在截断 $`|t|\ll T<Z`$ 内它们均本原。例如 $`s`$ 与 $`D'B`$ 互素，若有素数再共整除 $`m,s`$，它大于 $`Z`$ 且整除 $`t`$，迫使 $`t=0`$。而 $`B`$ 中的素数不整除 $`A,r,s`$，矛盾。另一个位置同理。O (3.16) 要求第一坐标中属于 $`\mathcal B`$ 的部分恰为完整表的积，这由 $`m,r`$ 的支撑保证。第二坐标只作为 $`\beta`$ 的自变量。端点的阻尼仍为一，表上常值性及 O (3.18) 的上界均未改变。于是 H 第 14 页的去辅助表计算完全相同，除以 $`d_0`$ 再加 $`O_k(L)`$ 块，得到 $`O(xT L^{-E_1+C_*+1})`$。重复表项的恢复仅用绝对约数矩。先使 $`E_1>E+C_*+2`$，再依 H 第 15 页选主弧参数与 $`k`$。
3. 主弧部分在分母 $`d\le L^{A_0}`$ 处，$`A,B,m,r`$ 仍全是单位。先固定 $`y,s\bmod d`$ 两个普通剩余类，再对前四个变量作单位群特征展开。总系数的绝对和至多 $`d^2\varphi(d)^4\le d^6`$。原来的两个 $`\beta`$ 多项式改用 $`\beta_y\mathbf1_{y\equiv b\bmod d}`$ 及其另一端的版本，连平凡特征也不必乘。O §5 的 (5.10) 是对系数向量的 Gram 矩阵界，使用的只是长度及平方范数，(5.19) 使用的只是卷积系数的约数上界。O (5.21) 的小值部分用 (5.19)，大值部分用引理 5.2 的 $`\alpha`$ 消去、引理 5.3 的稀疏点均方界。两端不必使用相同剩余类，因为分离后在 $`t`$ 积分用柯西不等式。这些界的对数损失未变，移位 $`2`$ 的光滑因子依 H 第 15 页处理。

这给出 (2)。原论文对 $`F(\ell n)=F(n)`$ 的要求出现在写成柯西平方之前，(2) 中已无 $`F`$。这里仍然需要 $`\beta`$ 避开整批标记素数，不能无条件删掉这一要求。

## 二　任意整端系数和分块

先把 $`W`$ 写成三种最大公因数类指示函数的线性组合，故可取 $`W=w_1(p)w_2(y)w_3(c)`$，各项模不超过一。设

```math
 \omega_i(p)=\sum_{\ell\in\mathcal P_i}\mathbf1_{\ell\mid p},\qquad
 H_{\mathcal B}(p,y)=
 \left(\prod_i\frac{\omega_i(p)}{V_i}\right)
 \frac{\mathbf1_{\ell\nmid y\ \forall\ell\in\mathcal B}}{v_{\mathcal B}},
 \qquad
 v_{\mathcal B}=\prod_{\ell\in\mathcal B}(1-1/\ell)\longrightarrow 2^{-k}.
```

在 (1) 的和内插入 $`H_{\mathcal B}`$。展开标记即令 $`p=A d'`$。因为标记素数最终都大于 $`D`$，所以 $`w_1(A d')=w_1(d')`$。把 $`A`$ 作上述光滑分块。取

```math
 F(h)=\sum_{d' q c=h} w_1(d')(\log q) w_3(c)b_c ,
```

其中 $`q,c`$ 保留原区间和素性要求。在 $`my-2=Ah`$ 下，此式给出全部所需条件。尤其不再对 $`A d'`$ 加一个独立区间指示函数。令 $`\beta_y=w_2(y)\mathbf1_{\ell\nmid y\ \forall\ell\in\mathcal B}`$ 并保留 $`y`$ 的区间。暂去 $`\log m`$，则该块之和为

```math
  v_{\mathcal B}^{-1}\sum_{h\ll x/T}F(h)
      \left(v\sum_{my-2=Ah}\eta(A/T)\alpha_m\beta_y\right).
```

由 $`|F(h)|\le L\tau_3(h)`$ 及 $`\tau_3(h)^2\le\tau_9(h)`$，平方和至多 $`O((x/T)L^{10})`$。这里 $`\tau_j`$ 数有序的 $`j`$ 重分解，平方界可由给定行列乘积的 $`3\times3`$ 素数指数阵得到。柯西与 (2) 给出 $`O_k(xL^{5-E/2})`$。分部求和恢复 $`\log m`$ 损失 $`O(L)`$，分块至多 $`O_k(L)`$ 个，取 $`E=30`$ 已够。四个变量的任意固定比例区间只要再切有界个倍长块。故带上述标记的 (1) 成立。

## 三　去标记

选 $`b`$ 组带，每组 $`k`$ 个指数，所有 $`bk`$ 个指数互异，先固定再令 $`N\to\infty`$。记 $`H_j`$ 为各组标记，$`\bar H=b^{-1}\sum_j H_j`$。将绝对值误差分别用 $`\pi_*(m)`$ 和 $`\nu(m)`$ 的非负和控制。对这两种测度都证明

```math
 \sum_{my-2=pqc}\rho(m)(\log q)(1-\bar H(p,y))^2
        \ll_\delta x\big(O_k(1/b)+o_{b,k}(1)\big),
 \qquad \rho=\pi_*\ \text{或}\ \nu .                             \tag{3}
```

可将 $`p,y`$ 放大到完整固定比例块，去掉 $`c`$ 的区间限制。固定 $`m,q,p`$。有解必有 $`(m,pq)=1`$，因为 $`m`$ 奇且公因子整除 2。于是 $`y`$ 在模 $`pq`$ 下为一条等差数列，其长度量级为 $`Y/K=S\gg N^\delta`$。无解的 $`p`$ 可在后文取上界时补上。

对该数列平均，任一组或两组带中的避除指示，其均值为相应的 $`v_{\mathcal B}`$ 或两组乘积加 $`o_{b,k}(1)`$，一致于 $`p,m,q`$。事实上整除 $`p`$ 的带内素数自动不整除 $`y`$，它们的倒数和至多 $`O(L\exp(-L^{0.1}))`$。其余素数均与步长互素。任意固定阶容斥的余项由相邻阶夹住，各阶取整总误差为 $`N^{o(1)}/S`$，阶数趋大时主项尾由 $`(O_{b,k}(1))^j/j!`$ 控制。

因此条件于 $`p`$，令 $`A_j(p)=\prod_i\omega_{j,i}(p)/V_{j,i}`$，平方的均值为

```math
 \left(1-\frac1b\sum_j A_j(p)\right)^2+
 \frac1{b^2}\sum_j A_j(p)^2(v_j^{-1}-1)
 +o_{b,k}(1)\left(1+\frac1b\sum_j A_j(p)^2\right).
```

前两项非负，可以对所有 $`p`$ 取上界。对完整的 $`p\asymp S`$ 区间，逐项展开整除条件，至多 $`2k`$ 个带内素数乘积仍为 $`N^{o(1)}`$，故

```math
 \mathbb E_p A_j=1+o(1),\quad
 \mathbb E_p A_i A_j=1+o(1)\ (i\ne j),\quad
 \mathbb E_p A_j^2\ll_k1 .
```

最后一式由每带二阶矩至多 $`V_{j,i}^2+V_{j,i}+o(1)`$ 得到。这些主项界独立于所选指数。用数列长度 $`O(S)`$ 乘回，再用 $`\sum_{q\asymp Q}\log q\ll Q,\ \sum_{m\asymp M}\rho(m)\ll M`$，即得 (3)，因为 $`S^2 Q M=x`$。粗糙数均值也可用下一段的截断容斥。

同一计数不带标记时总质量为 $`O(x)`$。柯西得去标记误差 $`O_k(x/\sqrt b)+o_{b,k}(x)`$。先令 $`N\to\infty`$，再令 $`b\to\infty`$，得到 (1)。固定连续乘子由矩形阶梯函数一致逼近，误差用总质量界处理。

## 四　粗糙数的截断，供主证明使用

取 $`j=2\lceil(\log L)^2\rceil`$，用

```math
 \widetilde\nu(m)=\frac{1}{V(Z)}
 \sum_{\substack{d\mid m,\ d\mid\prod_{\ell\le Z}\ell\\ \omega(d)\le j}}\mu(d),
 \qquad d\le Z^j=N^{o(1)}
```

代替 $`\nu`$，此处乘积仅取素数。由相邻两阶容斥，对任意固定 $`A>0`$

```math
 \sum_{m\asymp M}|\widetilde\nu(m)-\nu(m)|\ll_A M L^{-A},
 \qquad
 \sum_{m\in I}\nu(m)=|I|+O_A(ML^{-A}).                            \tag{4}
```

$`I`$ 为该块任意子区间。事实上归一化前第 $`j`$ 阶主量至多 $`M(\sum_{\ell\le Z}1/\ell)^j/j!`$，取整总损失 $`N^{o(1)}`$，且 $`V(Z)^{-1}=O(L^{0.24})`$。若 $`m`$ 在截断余项中为偶数，方程仍只允许 $`(m,pq)\le2`$，有解的 $`y`$ 总数至多 $`O(Y/K+1)=O(S)`$。故即使带上 (1) 的全部条件，截断的绝对损失仍是 $`O_A(x L^{-A})`$。
