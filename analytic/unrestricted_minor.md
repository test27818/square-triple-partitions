# 第二个因子无支撑限制时的行列式小弧替换

## 1　可直接接主弧估计的形式

令 $`X`$ 为顶点尺度，$`x=X^{3/2},\ L=\log x,\ Z=\exp(L^{0.24})`$。取 $`M\asymp X^{1/2},\ H\asymp X`$，允许更一般的 $`MH\asymp x,\ M,H\ge x^\delta`$，其中 $`\delta>0`$ 固定。给定

```math
 \begin{gathered}
 k\in[M,2M],\qquad n\in[H,2H],\qquad \alpha_k=0\ \text{若 } P^-(k)\le Z,\\
 \frac{\|\alpha\|_2}{\sqrt M}\frac{\|\beta\|_2}{\sqrt H}\le L^{C_2},
 \qquad \|\alpha\|_\infty\|\beta\|_\infty\le L^{C_\infty}.
 \end{gathered}
```

二范数是计数测度下的范数。区间以外系数为零。允许复系数和任意子集支撑，特别地不对 $`n`$ 施加任何互素条件。若 $`\alpha`$ 有界且 $`\|\beta\|_2\ll\sqrt H`$，可固定 $`C_2=1`$。

取固定 $`b`$ 个标记带 $`\mathcal P_i`$，每带为 $`[\exp(L^{a_i}),\exp(2L^{a_i})]`$ 中的全体素数，$`0.1<a_1<\cdots<a_b<0.2`$。记

```math
 V_i=\sum_{\ell\in\mathcal P_i}\frac1\ell,\qquad
 v_0=\prod_{i=1}^b V_i^{-1},\qquad
 \mathcal A=\{\ell_1\cdots\ell_b:\ \ell_i\in\mathcal P_i\}.
```

用 $`\eta_A=\eta(A/T)`$ 表示支撑在 $`T\le A\le4T`$ 的固定光滑倍长截断，亦可用此范围的硬截断，见第 3 节。若块非空，则
$`\log T\gg L^{0.1},\ \log T\ll_b L^{0.2}`$。写

```math
 Q_T=\sum_{h\ge1}\left|v_0
     \sum_{\substack{A\in\mathcal A,\ k,n\\kn+2=Ah}}
       \eta_A\alpha_k\beta_n\right|^2 .                            \tag{1}
```

令 $`\psi`$ 为固定实偶光滑紧支撑函数，在 $`[-8,8]`$ 恒等于一。取

```math
 \mathfrak M=
 \bigcup_{\substack{1\le d\le L^{A_0}\\0\le j<d,\ (j,d)=1}}
 \left\{\theta\in\mathbb R/\mathbb Z:
     \|\theta-j/d\|\le 2L^{A_0}/T\right\},\qquad e(t)=\exp(2\pi i t).
```

圆周上的弧最终互不相交。对
$`t=Bkn-Ars`$，置

```math
 \boxed{\displaystyle
 Q_T^{\rm maj}=v_0^2\!\!
    \sum_{\substack{A,B\in\mathcal A\\ k,n,r,s}}
      \eta_A\overline{\eta_B}\alpha_k\overline{\alpha_r}
       \beta_n\overline{\beta_s}\,
       \psi(t/T)\int_{\mathfrak M}
                    e\big(\theta(t+2B-2A)\big)\,d\theta .}          \tag{2}
```

**此处 $`A,B`$ 独立求和，主弧上没有任何额外互素、粗糙或不等于零的条件。** 特别地保留 $`(A,B)>1`$ 的项和 $`t=0`$ 的项。$`kn+2=Ah,\ rs+2=Bh`$ 给 $`t=2(A-B)`$。移位在 [Hu 等人第 4.1 节](https://arxiv.org/pdf/2611.12756v1#page=12) 的 $`mn-a`$ 记号下为 $`a=-2`$，与 [双大素数整端](large_center.md) 相反。

**结论。** 给定任意固定 $`E>0,C_2\ge0,\delta>0`$，先取主弧指数 $`A_0`$ 足够大，再取 $`b`$ 足够大，最后固定各个 $`a_i`$。则一致地

```math
                  \boxed{\ Q_T-Q_T^{\rm maj}
                                  \ll xT L^{-E}.\ }                 \tag{3}
```

此处 $`\ll`$ 约束绝对值。**$`A_0,b`$ 的选取都不依赖 $`C_\infty`$，允许选好 $`A_0,b`$ 后才固定任意有限 $`C_\infty`$，包括 $`C_\infty=O(A_0)`$。** $`b`$ 的下限也不依赖已排序的具体 $`a_i`$。隐常数及充分大阈值允许依赖带指数和 $`C_\infty`$。不要求 $`\alpha_k`$ 有扭曲消去，故 (3) 不主张主弧本身小。

**主弧的另一精确表达。** 令 $`\widehat\psi(u)=\int_{\mathbb R}\psi(v)e(-uv)\,dv`$。对相位中仅 $`t`$ 的截断作傅里叶反演，可得

```math
 \begin{aligned}
 Q_T^{\rm maj}
   &=v_0^2\int_{\mathfrak M}\int_{\mathbb R}
     \widehat\psi(u)
     \left|\sum_{B,k,n}\overline{\eta_B}\alpha_k\beta_n
            e\big((\theta+u/T)Bkn+2\theta B\big)\right|^2du\,d\theta\\
   &=\frac{v_0^2}{T}\sum_{d\le L^{A_0}}\ \sum_{j\bmod d}^*
       \int_{|\lambda|\le2L^{A_0}}\int_{\mathbb R}
         \widehat\psi(u)
      \left|\sum_{B,k,n}\overline{\eta_B}\alpha_k\beta_n
       e\!\left(\frac{j B(kn+2)}d+
            \frac{(\lambda+u)Bkn+2\lambda B}{T}\right)\right|^2
                                                  du\,d\lambda .     \tag{4}
 \end{aligned}
```

星号取既约分子。$`B`$ 遍历 $`\mathcal A`$。注意 $`2\lambda B`$ 中没有 $`u`$。$`\widehat\psi`$ 不必非负。使用此式时不能单凭光滑性和点态平凡界把 $`u`$ 截断在对数范围，因为平方可比目标多一个 $`x`$ 因子。第 4 节给出一个可以截断的均方理由。

## 2　去掉不适合本原坐标的项

使用三份文献中的以下部分。

* O 为 [OpenAI, The Poisson–Dirichlet law for prime predecessors](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/paper.pdf)，第 3 至 4 节，尤其是其对端点向量无关的命题 4.1 第一式、(3.19)–(3.21) 后的谱 Hölder 界、(4.57)–(4.58)。[原文公式转排](https://wcook04.github.io/plectis-atlas/papers/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026.html)。
* H 为 [Hu、Lü、Wang、Wu，第 4.1 节](https://arxiv.org/pdf/2611.12756v1#page=12)，固定移位 $`a=-2`$ 的核 (4.3)、(4.4)、(4.5) 与第 14 页的辅助表归一化。该文的 $`a`$ 允许任意固定非零整数。
* L 为 [Lichtman, Improved bounds for the binary Chowla conjecture，第 9 节](https://arxiv.org/pdf/2611.28392#page=23)，引理 9.2 与 (9.4)–(9.13)。那里用另一移位且不要求第二因子粗糙。这里把本原性和辅助素数的排除单独写出。

本稿引用 O 的算子矩及 H 给出该矩在固定移位下的参数核查。两文最后的素数替换定理没有直接给出 (3)。下面不需要其主弧消去结论。

### 2.1　共用标记的 $`A,B`$

固定 $`A\asymp T`$ 且为奇数，任意固定常数 $`C_0`$ 下

```math
           \sum_{1\le h\le C_0x/T}\tau(Ah-2)^2\ll (x/T)L^3.         \tag{5}
```

用 $`\tau^2\le\tau_4`$，从四重分解中删去一个最大因子，其余三因子的积 $`d\ll x^{3/4}`$。若 $`d\mid Ah-2`$，则 $`(A,d)=1`$，故 $`h`$ 在模 $`d`$ 的一类。由 $`\sum_{d\le z}\tau_3(d)\ll z\log^2(2z)`$ 及倒数和估计得 (5)，用到了 $`T=x^{o(1)}`$。于是 (1) 展开后，每对 $`A,B`$ 的绝对项和至多 $`O((x/T)L^{3+2C_\infty})`$，这里及下文允许固定 $`v_0^2`$ 的常数。

对 (2)，核的绝对值至多 $`O(L^{3A_0}/T)`$。固定 $`A,B`$，写 $`v=kn,\ w=rs`$。关系 $`|Bv-Aw|\ll T`$ 固定任一坐标后另一个均只有 $`O(1)`$ 种可能。由普通约数二次矩和柯西

```math
          \sum_{v,w\ll x,\ |Bv-Aw|\ll T}\tau(v)\tau(w)\ll xL^3.    \tag{6}
```

故每对的绝对项和至多 $`O((x/T)L^{3+2C_\infty+3A_0})`$。这两式加总给出 (1) 展开和 (2) 各自的绝对项和至多 $`O_b(xT L^{3+2C_\infty+3A_0})`$。

记 $`p_*=\min\bigcup_i\mathcal P_i\ge\exp(L^{0.1})`$。$`(A,B)>1`$ 的对数为

```math
              O\left(T^2\sum_{\ell\ge p_*}\ell^{-2}\right)
                           \ll T^2/p_* .
```

每个数值只有一张选素表，且 $`\ell\mid A`$ 时 $`\ell\le4T`$。故两边删去这些项的损失均为任意对数阶的小量。从此可以要求 $`(A,B)=1`$。此时 $`t=2(A-B)`$ 和原来共同正商的条件等价，反向只需模 $`A,B`$ 分别约分。

### 2.2　交叉位置上的共因子和零行列式

指标项 $`t=2(A-B)`$ 自动给出

```math
                        (A,n)=(B,s)=1,                             \tag{7}
```

因为 $`A,B`$ 奇，且 $`A\mid kn+2,\ B\mid rs+2`$。积分项无需假定 (7)，可以用绝对值估计删去其反例。固定素数 $`\ell\mid B`$，若 $`\ell\mid s`$ 则 $`\ell\mid w`$。在 (6) 的范围再加这个条件，用两个方向的有界重数，得到

```math
 \begin{aligned}
 \sum_{\substack{|Bv-Aw|\ll T,\ v,w\ll x\\ \ell\mid w}}\tau(v)\tau(w)
 &\ll\left(\sum_{v\ll x}\tau(v)^2\right)^{1/2}
       \left(\sum_{u\ll x/\ell}\tau(\ell u)^2\right)^{1/2}\\
 &\ll x L^3/\sqrt{\ell}.
 \end{aligned}
```

最后用 $`\tau(\ell u)\le2\tau(u)`$。对 $`\ell\mid A,\ \ell\mid n`$ 对称处理。乘核界，遍历 $`A,B`$，损失至多 $`O_b(xT L^{3+2C_\infty+3A_0}/\sqrt{p_*})`$。若 $`t=0`$，则 $`B\mid rs`$，且 $`r`$ 的全部素因子大于 $`Z`$，所以 $`B\mid s`$，已包含在上面的例外项中。

由此只需估计

```math
 v_0^2\sum_{\substack{A,B,k,n,r,s\\(A,B)=(A,n)=(B,s)=1}}
    \eta_A\overline{\eta_B}\alpha_k\overline{\alpha_r}
       \beta_n\overline{\beta_s}\ \mathcal K(t;A,B),                 \tag{8}
```

其中

```math
 \mathcal K(t;A,B)=\psi(t/T)
       \left(\mathbf1_{t=2(A-B)}-
                     \int_{\mathfrak M} e(\theta(t+2B-2A))d\theta\right).
```

在 (8) 的有效支撑上 $`0<|t|\ll T<Z`$。不要把 (1) 中 $`(A,B)>1`$ 的项直接改写为单一行列式等式。这样的等式未必强制原来的两个整除条件，故上面先在共同正商的表示中删去。

## 3　行列式矩与参数次序

### 3.1　辅助表和本原性

沿 O §3.2 每带设 $`J_*=\lfloor L^{0.01}\rfloor`$ 个有序的共享素数，积记 $`D'`$，按 $`d_0\le D'<2d_0`$ 分块。全表每带还有一个未共享的位置，源端合积 $`B`$，目标端合积 $`A`$。取

```math
 H_0=d_0 T,\qquad U=H_0 M,\quad V=H,\qquad
       P=(D' B k,s),\quad Q=(D' A r,n).
```

于是 $`P,Q\in[U,16U]\times[V,2V]`$，$`\det(P,Q)/D'=t`$。要求

```math
              \mu^2(D')=1,\qquad (D',ABns)=1.                     \tag{9}
```

在 (7)、(9) 与 $`0<|t|\ll T`$ 下，若 $`\ell\mid(D'Bk,s)`$ 则 $`\ell\mid k`$，所以 $`\ell>Z`$ 又 $`\ell\mid t`$，不可能。$`Q`$ 同理。这证明了两个位置本原。反向，在 O 的本原位置上，条件 (7) 和 $`(D',ns)=1`$ 已由本原性自动保证，因而无需向算子核中添加依赖 $`n,s`$ 的额外因子。其余互素性正是全表内部及两张表未共享位置间的相异要求。

### 3.2　所用算子矩的精确范围

取 O (3.15) 的共用素数位置规则，阻尼参数固定为 $`1/2`$，中心核换成

```math
           \frac{d_0}{D'}\eta_A\overline{\eta_B}\,
                     \mathcal K(\det(P,Q)/D';A,B).
```

仍保留 O 的物理阻尼、两端表对称化和好位置投影，记所得算子为 $`\mathcal A_0`$。令 $`R_*=\lceil L^{1/2}/2\rceil`$，$`\mathbf u_P`$ 在同一位置 $`P`$ 的全部有序表上为一，在其他位置为零。此处引用的矩估计是

```math
 \frac1{UV}\sum_{P\ \mathrm{本原}}
    \langle\mathbf u_P,(\mathcal A_0\mathcal A_0^*)^{R_*}\mathbf u_P\rangle
                     \le L^{-2R_* E_0}.                             \tag{10}
```

按 O 命题 4.1 的第一部分 (4.1)，给定 $`E_0>0`$ 和长度范围后先选 $`A_0`$ 再选 $`b`$。移位的修改见 H (4.3)–(4.5)，其中第一好位置条件不变，第二好位置检验的相位乘 $`-2`$，因其为固定非零整数，圆上均匀测度和原证明的误差级别均保持。无转移素数的格点核用 H (4.4) 的等距嵌入 $`u\mapsto -2u`$。涉及转移素数的行列式条件在 H (4.5) 中对新素数取模得到 $`-2 P_{\rm full}\not\equiv0`$，因为各带素数大于二。积分核的绝对值上界仍为 $`O(L^{3A_0}/T)`$。所以适用的正是 H 在第 12 至 14 页给出的固定非零移位版本。

(10) 不含 $`\alpha,\beta`$。对于固定光滑实 $`\eta`$ 这即是标准截断。若取 $`|\eta_A|\le1`$ 的硬截断，O (4.23)–(4.25) 的绝对界不变，O (4.28)–(4.29) 只将它作为两个未共享端点的对角乘子，O §3.5 的根平均时表标签固定，也不对它求导。其余涉及标签的估计是取绝对值或对已经取得的算子界作配对。因此同一小弧界允许此截断。若主弧估计要对截断做梅林分离，仍可直接选用原光滑形式。

### 3.3　端点二范数只付均方幂次

记 $`G(P_1)`$ 为第一坐标中全体带内素数构成的部分，要求它无平方因子且每带恰有 $`J_*+1`$ 个素数。对满足要求的位置设

```math
 \overline{f(P)}=\alpha_{P_1/G(P_1)}\overline{\beta_{P_2}},
 \qquad
 g(P)=\overline{\alpha_{P_1/G(P_1)}}\beta_{P_2},
```

其余为零。端点函数在该位置上与有序表的排列无关。由于 $`k,r`$ 粗糙，非零系数下第一坐标的带内部分恰为全表的积，O (3.15) 的物理阻尼在所需端点为一。这对 $`n,s`$ 无要求。

固定某一张有序全表，积为 $`G`$。O (3.14) 的表测度为 $`\prod_i V_i^{-(J_*+1)}`$，位置取计数测度。非零项须有 $`G\le16H_0`$，且固定表后的平方和至多 $`\|\alpha\|_2^2\|\beta\|_2^2`$，因为位置具有 $`(Gk,s)`$ 的形式。由

```math
 \sum_{\text{有序全表},\,G\le16H_0}\prod_i V_i^{-(J_*+1)}
 \le 16H_0\sum_{\text{有序全表}}
     \frac1G\prod_iV_i^{-(J_*+1)}
 \le16H_0
```

可知

```math
       \|f\|,\|g\|\le4\sqrt{UV}L^{C_2},\qquad
       \sup |f|,\sup |g|\le L^{C_\infty}.                           \tag{11}
```

后一不等式只用于开高次根的因子和超对数小的例外。

为明确起见，按 O (3.21) 后的计算，按斜率把位置划入宽 $`H_0/U^2`$ 的区间。同一小区间任取本原基点，该区间内其他位置对它的行列式是 $`O(H_0)`$ 范围的整数。每个值至多 $`O(1)`$ 个位置，因为其解沿本原基点平移。每个小区间只与有界多个相邻区间发生作用。令 $`f_j`$ 为限制在一小区间的 $`f`$，$`g_j`$ 为 $`g`$ 限制在相互作用的诸区间，令 $`d_j`$ 为 (10) 左侧未除以 $`UV`$ 时该小区间的迹和。正半定矩阵的最大特征值至多为其迹，故

```math
 \langle f_j,(\mathcal A_0\mathcal A_0^*)^{R_*}f_j\rangle
             \ll H_0\sup|f|^2 d_j .
```

谱 Hölder、柯西以及对区间使用指数 $`2,2R_*/(R_*-1),2R_*`$ 的 Hölder，得到

```math
 \begin{aligned}
 |\langle f,\mathcal A_0 g\rangle|
 &\ll\|g\|\|f\|^{1-1/R_*}
          (H_0\sup|f|^2)^{1/(2R_*)}
          \left(\sum_jd_j\right)^{1/(2R_*)}\\
 &\ll UV\, L^{-E_0+2C_2}
          H_0^{1/(2R_*)}L^{C_\infty/R_*}
 \ll UV\,L^{-E_0+2C_2}.                                             \tag{12}
 \end{aligned}
```

因为 $`\log H_0\ll_b L^{0.21}`$ 而 $`R_*\asymp L^{1/2}`$，最后两个额外因子对任意后定的固定 $`C_\infty`$ 都趋于一。若在 (11) 第一式直接以上确界代替二范数，就会在此处产生不必要的参数循环。

### 3.4　去投影和去辅助表

O §4.9 的 (4.56)–(4.57) 使用单条边的根平均去掉两端好位置投影。端点函数只需以上确界作绝对估计。按 H 在第 14 页对固定移位的核查，损失至多

```math
         O_b(UV L^{2C_\infty+3A_0}e^{-cL^{0.1}})
             +O_F(UV L^{-F})                                      \tag{13}
```

对任意后定的 $`F`$ 成立。这里 $`c>0`$ 可依赖带参数。单条边的根替换误差有任意固定对数精度，选择精度并不反馈到 (10)。故对数幂上确界仍然不影响 $`A_0,b`$。

展开去投影后的配对，由表上常值性去掉两个对称化。把每个辅助块的配对除以 $`d_0`$ 后相加，O (4.58) 的完全归一化为

```math
 \frac1{D'}\prod_i V_i^{-(J_*+2)}
     =v_0^2\prod_{i=1}^b\prod_{j=1}^{J_*}\frac1{V_i\ell_{i,j}} .
```

所以每个共享表位按 $`1/(V_i\ell)`$ 独立抽取。每个有序表属于恰好一个辅助块，未共享位固定，不另乘阶乘。由第 3.1 节的双向本原性，所恢复的正是 (8) 中每个外部元组乘以 (9) 成立的概率。这与 L (9.12) 中的 $`(d,abns)=1`$ 一致。

在固定 $`A,B,n,s`$ 下，任一表位的最大原子为 $`O(1/p_*)`$。$`ABns`$ 只有 $`O(L)`$ 个不同素因子，故表内重复或任何表位命中它的概率至多

```math
                 O_b((J_*^2+J_*L)/p_*).                            \tag{14}
```

这一上界逐元组成立。乘第 2 节给出的两部分绝对和即可去掉该概率，代价小于任意对数负幂乘 $`xT`$。若误把 $`(D',ns)=1`$ 当成自动成立，便会少计 (14) 的第二项。

最后 $`UV/d_0=T MH\asymp xT`$，辅助倍长块数 $`O_b(L)`$。故 (12)、(13) 的总贡献至多

```math
              O_b\big(xT L^{-E_0+2C_2+1}\big)+O_F(xT L^{-F+1}).
```

先取 $`E_0>E+2C_2+3`$，再取 (10) 需要的 $`A_0,b`$，之后可固定任意 $`C_\infty`$ 与各带指数，并取 $`F>E+3`$。第 2 节和 (13)、(14) 中的指数小量均足以吸收后来出现的所有固定对数幂，得到 (3)。

## 4　式 (4) 的 $`u`$ 截断及投影系数

固定 $`u`$，令 $`S(\theta,u)`$ 为 (4) 第一行绝对值内的和。按整数 $`z=B(kn+2)`$ 整理 $`\theta`$ 的频率。在整圆上用帕塞瓦尔，并用给定 $`z`$ 时可能的 $`B`$ 至多 $`\tau(z)`$ 个，得到

```math
 \begin{aligned}
 \int_{\mathfrak M}|S(\theta,u)|^2d\theta
 &\le\int_0^1 |S(\theta,u)|^2d\theta\\
 &\le L^{2C_\infty}\sum_{B\in\mathcal A\cap[T,4T]}
            \sum_{l\ll x}\tau(B(l+2))\tau(l)^2\\
 &\ll xT L^{2C_\infty+10}.                                         \tag{15}
 \end{aligned}
```

这里取 $`|\eta_A|\le1`$，一般固定上界只改变常数。第二行用 $`l=kn`$，同一 $`B,l`$ 的项数至多 $`\tau(l)`$。第三行由 $`\tau(B(l+2))\le\tau(B)\tau(l+2)`$、$`\sum_{B\le4T}\tau(B)\ll T L`$，再对 $`\tau(l+2)\tau(l)^2`$ 用柯西及 $`\tau^2\le\tau_4,\ \tau^4\le\tau_{16}`$。于是任何固定 $`c_0>0`$ 下，舍去 $`|u|>L^{c_0}`$ 的损失均为 $`O_F(xT L^{-F})`$。只需在全部参数选定后再选傅里叶衰减的阶数。

若在若干不交区间上把 $`\mathbf1_S`$ 减去分母 $`\le L^{A_0}`$ 的加法频率的正交投影，则所得 $`\beta`$ 的平方和至多 $`\# S`$。每区间长度若至少 $`L^{4A_0+2}`$，所用至多 $`O(L^{2A_0})`$ 个既约频率的归一化 Gram 矩阵为 $`I+o(1)`$。这是因为各非对角元为 $`O(L^{2A_0}/\text{区间长度})`$。投影系数向量的二范数至多常数，故由柯西投影的上确界为 $`O(L^{A_0})`$。更短的区间上直接用未归一化二范数，上确界至多 $`L^{2A_0+1}`$。两者都符合第 1 节的后定幂界。这里仅说明该选择可以用于小弧估计，主弧如何利用这些正交性还有独立的分析内容。
