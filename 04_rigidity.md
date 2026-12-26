# 04　短约数配权的刚性

本节说明一种看似自然的配平办法为何走不到近满覆盖，并指出精确的适用边界。这个结论允许系数取负、依赖 $`N`$、依赖固定模数下的实际位置，不要求有统一大小界。

## 1　只看大素因子样本就足以确定常值

固定 $`0<\alpha\le1/2`$、$`0<c<d\le1`$，以及整数 $`q\ge1`$。写 $`I=(cN,dN]\cap\mathbb Z`$，$`P^+(n)`$ 为 $`n`$ 的最大素因子。令

```math
 F_N(n)=\sum_{\substack{a\mid n\\a\le N^\alpha}}\lambda_{N,n\bmod q}(a),
 \qquad
 E=\{n\in I:P^+(n)>N^{1-\alpha}\}.
```

给每个剩余类一常数 $`b_{N,j}`$，也可随 $`N`$ 改变。

**定理 4。** 假如对每个固定 $`\eta>0`$，

```math
 \#\{n\in E:|F_N(n)-b_{N,n\bmod q}|>\eta\}=o(N),
 \tag{1}
```

则把 $`E`$ 换成整个 $`I`$ 后 (1) 仍然成立。换言之，在大素因子样本上依密度逼近一个分剩余类的常值，就在整个区间上依密度逼近同一常值。

不能直接用未经截断的莫比乌斯反演传递近似等式。若误差随约数个数一起放大，单有 (1) 不够控制它。下面先排除一小部分碰到约数截断边界的数，再只对有界个大素数做反演。

**第一步，取得小余因子的对数平均。** 将 $`\lambda_{N,j}(1)`$ 减去 $`b_{N,j}`$，可设目标常值为零。设 $`f_j(m)=\sum_{a\mid m}\lambda_{N,j}(a)`$，其中已将 $`a>N^\alpha`$ 的系数置零。令 $`c_0=c/2`$。对 $`m\le c_0 N^\alpha`$ 和单位类 $`u\bmod q`$，取素数

```math
 c N/m<p\le dN/m,\qquad p\equiv u\pmod q .
```

固定模数的算术级数素数定理给出 $`\gg_{c,d,q}N/(m\log N)`$ 个选择，且估计对上述 $`m`$ 一致，因为 $`N/m\to\infty`$ 一致成立。$`p>N^{1-\alpha}\ge N^\alpha`$，故 $`F_N(mp)=f_{mu\bmod q}(m)`$。从 $`mp`$ 可以恢复 $`p,m`$，因为这个范围内的大素因子唯一。由 (1) 对有限个 $`u`$ 求和，得

```math
 \sum_{m\in\mathcal B_\eta}\frac1m=o(\log N),\qquad
 \mathcal B_\eta=\{m\le c_0N^\alpha:\max_{u\in(\mathbb Z/q)^\times}
 |f_{mu\bmod q}(m)|>\eta\}.                                      \tag{2}
```

$`q=1`$ 时单位条件理解为不作限制。

**第二步，把很小的素因子保留成一个整体。** 先固定 $`0<\omega<\alpha/4`$，再固定 $`0<\delta<\omega^2`$。对 $`n\in I`$ 写

```math
 n=s h,\qquad s=\prod_{p\le N^\delta}p^{v_p(n)} .
```

$`h`$ 的全部素因子大于 $`N^\delta`$，计重至多 $`1/\delta`$ 个。除去 $`s>N^\omega`$ 的数，损失 $`O((\delta/\omega+o(1))N)`$。这是因为在 $`[N]`$ 上 $`\log s`$ 的均值至多 $`\sum_{p\le N^\delta}(\log p)/(p-1)\ll\delta\log N+1`$。

再除去有约数落在 $`(N^{\alpha-2\omega},N^\alpha]`$ 的数。令 $`v=2\omega/(\alpha-2\omega)`$，由 [Ford 定理 1(v)](https://arxiv.org/pdf/math/0401223#page=5)，损失至多

```math
 O\big(N v^{\delta_F}(\log(2/v))^{-3/2}\big),\qquad
 \delta_F=1-\frac{1+\log\log2}{\log 2}>0 .
```

这里 $`y=N^{\alpha-2\omega}\le\sqrt N`$ 且 $`2y\le N^\alpha\le y^2`$，符合引用范围。特别地，这笔相对损失在 $`\omega\downarrow0`$ 时趋于零。

对留下的 $`n`$，若 $`D\mid h,\ D\le N^\alpha`$，则 $`sD\le N^{\alpha-\omega}\le c_0N^\alpha`$。除去还存在这样一个 $`D`$ 使 $`sD\in\mathcal B_\eta`$ 的数。这一步对固定 $`\delta,\eta`$ 只损失 $`o(N)`$。事实上，固定 $`m=sD`$ 后，$`n/m`$ 的每个素因子都大于 $`N^\delta`$，且 $`m<cN`$，故 $`n/m>1`$。任取其中一个素因子 $`p`$，写 $`n/m=p w`$。对每个 $`w`$，素数个数至多
$`O_\delta(N/(mw\log N))`$。而

```math
 \sum_{\substack{w\le N\\p\mid w\Rightarrow p>N^\delta}}\frac1w
 \le\prod_{N^\delta<p\le N}(1-1/p)^{-1}=O_\delta(1)
```

由素数定理分部求和即得。结合 (2) 就证明了这项估计。

**第三步，只在大素因子上反演。** 固定一个留下的 $`n`$ 和 $`j=n\bmod q`$。每个 $`D\mid h,\ D\le N^\alpha`$ 均有 $`|f_j(sD)|\le \eta`$，因为 $`h/D`$ 与 $`q`$ 互素。由 $`(s,h)=1`$，

```math
 \begin{aligned}
 F_N(n)
 &=\sum_{\substack{D\mid h\\D\le N^\alpha}}
          \sum_{a\mid s}\lambda_{N,j}(aD)\\
 &=\sum_{\substack{D\mid h\\D\le N^\alpha}}
          \sum_{e\mid D}\mu(D/e)\, f_j(se).
 \end{aligned}
```

右端至多有 $`4^{1/\delta}`$ 项。要控制任意固定精度 $`\eta_0`$，取 $`\eta=4^{-1/\delta}\eta_0`$。先对固定 $`\omega,\delta`$ 令 $`N\to\infty`$，再令 $`\omega\downarrow0`$ 且 $`\delta<\omega^2`$，总损失为 $`o(N)`$。定理证毕。

## 2　对主覆盖有什么限制

在 $`xy-pqA=2,\ B=px,\ C=qy`$ 的构造中，令小标记 $`p`$ 的指数在 $`(0,1/4)`$。若 $`q`$ 或 $`y`$ 被要求为素数且指数严格位于 $`(1/4,3/4)`$，则含 $`>N^{3/4}`$ 素因子的数不能出现在 $`C`$ 位置。对带正余量的指数区间，两种标签的常数倍偏差都不影响这个结论。

假设三种位置的归一化非负度为 $`d_A,d_B,d_C`$。目标是总度在 $`L^1`$ 平均下趋于 1，每种位置的总度都为 $`|I|/3+o(N)`$。若 $`d_C`$ 在 $`E`$ 上的总质量为 $`o(N)`$，且 $`d_A+d_B`$ 在整个 $`I`$ 上能按密度逼近一项上节 $`\alpha=1/4`$ 的短约数和，则定理 4 强迫 $`d_A+d_B`$ 在全区按密度趋于 1。非负性给出

```math
 \liminf |I|^{-1}\sum_{n\in I}(d_A(n)+d_B(n))\ge1,
```

与目标的 $`2/3`$ 矛盾。

特别地，固定有限个剩余类后单独配平，或把短约数和中原有的对数系数换成任意实系数，都不足以解决这个缺口。结论只针对上面写明的边缘表示。它不限制根据整个搭档关系选边、不限于短约数和的交叉权重，也不排除使用一个没有中等素因子标记的边族。
