# 有界对偶的定量检验

本稿把 [弱极限证明](../../tensor/unbounded_dual.md) 改写成有限不等式。这里没有抽取子列，也不用逐个趋向零的无穷多素数带。解析计数部分用第 2 节列出的**数值误差接口**。给出这些接口的有效门槛以后，最后一节给出足够大起点的递归式。尚未给出这些接口自身的共同数值门槛。

## 1. 目标、参数与边权

令 $`I=(\alpha X,X]\cap\mathbb Z,\ \alpha=1/100,\ \lambda=1-\alpha,\ n=|I|,\ K=\sqrt X,\ L=\log X`$。对实函数 $`F`$ 和无序合法组 $`e`$，写
$`s_e=\sum_{x\in e}F(x)`$。本稿只需 $`r=1`$ 的边，即恰一名成员整除平方根的一侧。

**定量结论。** 给定 $`0<\varepsilon\le1`$，下列参数及第 2 节的误差要求足以保证

```math
 \|F\|_\infty\le1,\qquad \frac1n\sum_I F\ge-\eta,\qquad
 \frac{L^3}{nK}\sum_e(s_e)_+\le1
 \quad\Longrightarrow\quad
                         \frac1n\sum_I |F|<\varepsilon.           \tag{1}
```

只需在所取的三个族上保证第 2 节列出的正部预算，便可替代 (1) 的第三个假设。写

```math
 r=\varepsilon^2/100,\quad t=1/4-2r,\quad
 \Gamma=\varepsilon^2/300000,\qquad b=\Gamma/4 .
```

此处 $`r`$ 是指数截断，与上面边的类型计数无关。令 $`D`$ 为满足
$`(3+\log D)/D\le\Gamma/8`$ 的最小正整数二次幂。再取

```math
 \Delta=\max\!\left(\frac{\Gamma}{80D},
                           (\Gamma/480)^{4/3}\right),\qquad
 \eta=\Delta/4096,\qquad a=\min\!\left(\eta,\frac{\Gamma}{224D}\right).   \tag{2}
```

尤其 $`\eta\ge 3\cdot10^{-15}\varepsilon^{8/3}`$。主族的总截断取 $`\eta`$，比较只用较宽的四段

```math
              U=[r,1/4-r],\qquad E_0=U,\quad E_1=1/2-U,\quad
                   E_2=1/2+U,\quad E_3=1-U.                     \tag{3}
```

所有对数指数均以 $`X`$ 为底。

沿用 [主族稿](../../analytic/near-perfect.md) 的参数 $`P y=pq c+2,\ H=c,\ V=pP,\ J=qy`$。三族共有的实权为

```math
       \frac{4\sqrt{(H/X)(V/X)(J/X)}}{\lambda^2 K L}
```

乘该族两枚标记素数各自的自然对数。各变量为正整数，标签 $`H,V,J\in I`$。

- 主族 $`q,P`$ 为素数，其余自由。奇素权取 [主族稿 §2](../../analytic/near-perfect.md) 中至 $`R`$ 的乘积，二进权取 [传播稿 (B)](../../tensor/parity_propagation.md)。用 $`O,D_2,B_2`$ 表示奇数、$`2\bmod4`$、$`0\bmod4`$，依此顺序，整端 $`H`$ 与拆端 $`V`$ 的局部质量矩阵为

```math
 m=\frac1{32}\begin{pmatrix}12&9&3\\0&1&1\\0&1&5\end{pmatrix}.
```

  令 $`\mathcal W`$ 是主族 $`\log_Xq\in[\eta,1/4-\eta]\cup[1/4+\eta,1/2-\eta]`$ 的带权和除以 $`n`$。令 $`\mathcal P_{uv}`$ 取 $`\log_Xq\in E_0`$ 及正格 $`H\in u,V\in v`$，带权和除以 $`2t m_{uv}n`$。令 $`\mathcal P'`$ 取 $`\log_Xq\in E_1`$ 及全奇格，除以 $`2t m_{OO}n`$。
- 双小素 $`p,q`$ 为素数，$`\log_X q\in U`$，三个标签均奇，不再乘局部权；$`\mathcal S`$ 为其带权和除以 $`tn/2`$。
- 双大素 $`P,y`$ 为素数，$`\log_X q\in U`$，乘 [双大素稿 (4)](../../bulk/double_large.md) 的局部权；$`\mathcal L`$ 为带权和除以 $`4tn/5`$。

这些均是正测度，不要求其总质量严格为一。记 $`M_u`$ 为在 $`I`$ 的 $`u`$ 类中的精确均匀平均，$`M=M_O`$。记

```math
 Z_j(x)=\sum_{\substack{\ell\mid x,\ \ell\ {\rm prime}\\ \log_X\ell\in E_j}}\log_X\ell,
 \qquad M_{u,j}(G)=\frac{M_u(Z_jG)}{M_u(Z_j)},\qquad M_j=M_{O,j}.
```

$`M_j`$ 还可作用在两个变量的函数上，此时在 $`Z_j`$ 的每个加数里乘 $`G(\ell,x/\ell)`$。因此 $`M_j`$ 是真实概率。对奇平方自由 $`d`$，令

```math
 \chi_d(x)=\frac1{\varphi(d)}\sum_{h\bmod d}^{*}e^{2\pi i hx/d}
     =\prod_{\ell\mid d}\left(\mathbf1_{\ell\mid x}
                     -\frac{\mathbf1_{\ell\nmid x}}{\ell-1}\right).
```

$`\chi_1=1`$，均为模长至多一的实函数。下文对 $`d`$ 一律只取奇平方自由数。

## 2. 有限计数接口

所有误差界为绝对值上界，所有单变量或两变量测试 $`G,H_1`$ 均取实值、最大模至多一。接口不涉及未知对偶向量的任何性质。对每个给定的 $`X`$ 都是有限个计数和有限矩阵的范数。双线性误差若要直接枚举，可以在两个测试都取 $`\pm1`$ 时求最大值。给出数论估计的有效上界可以省去这种枚举。

**A. 普通倍数与素数对数。** 要求 $`X^\eta>(4/\alpha)^4`$，每个 $`M_u(Z_j)`$ 与 $`t`$ 相差至多 $`a`$。对 $`1<d\le D`$，

```math
 |M(\chi_d)|\le a,\quad M_2(\mathbf1_{d\mid x})\ge 1/(2d),\quad
                         M_1(\mathbf1_{d\mid x})\le2/d .          \tag{4}
```

令 $`E_*= [.27,.49]\cup[.51,.73]\subset E_1\cup E_2`$，
$`\mathcal B=\{x:\exists\text{ 素数 }\ell\mid x,\ \log_X\ell\in E_*\}`$。要求

```math
                     M(\mathbf1_{\mathcal B})\ge .55,\qquad
                     M_0(\mathbf1_{\mathcal B})\ge .55 .           \tag{5}
```

令 $`\xi=b\alpha\lambda/100`$，把 $`(\alpha,1]`$ 等分成 $`\lceil\lambda/\xi\rceil`$ 格。要求

```math
 X^{2r}\ge 80/\xi,\qquad
 W_*=\sum_{\log_X p\in E_1,\ p\ {\rm prime}}\frac{\log_Xp}{p}
                                       \ \ge .22 .                \tag{6}
```

这就保证每格 $`C`$ 中，单一标记和两个不同标记的奇数倍数计数分别在 $`X|C|/(2p)`$ 和 $`X|C|/(2pp')`$ 的 $`1\pm .05`$ 倍之间，因为对奇数公差的奇倍数取整误差至多一。普通计数可用比此更窄的实际误差。

**B. 主族与双大素边缘。** 要求 $`\mathcal W`$ 的度数 $`d_{\mathcal W}(x)`$（按尚未除以 $`n`$ 的权计算）满足

```math
              n^{-1}\sum_x |d_{\mathcal W}(x)-3|\le 40\eta.        \tag{7}
```

对 $`\mathcal P_{uv}`$，其 $`H,V,J`$ 边缘相对 $`M_u,M_{v,2},M_{z,0}`$ 的测试误差各至多 $`a`$，其中 $`z`$ 是该格输出状态。$`z=O`$ 当 $`u=v=O`$，$`z=B_2`$ 当 $`u=O,v=D_2`$，其余正格 $`z=D_2`$。另要求

```math
 \left|\mathcal P_{uv}[G(H)H_1(V)]
                         -M_u(G)M_{v,2}(H_1)\right|\le a.         \tag{8}
```

$`\mathcal P'`$ 的 $`H,V,J`$ 边缘与 $`M,M_3,M_1`$ 相差至多 $`a`$，$`\mathcal L`$ 的三个边缘与 $`M,M_2,M_3`$ 相差至多 $`a`$。

令 $`\mathcal P=\mathcal P_{OO}`$，还要求

```math
 \begin{aligned}
 &|\mathcal P[\mathbf1_{d\mid V}\chi_d(H)G(J)]|\le a
                                     &&(1<d\le D),\\
 &\mathcal P[\mathcal K^4]\le400,\qquad
 \mathcal K(H,V)=\sum_{1<d\le D}\mathbf1_{d\mid V}|\chi_d(H)| .   \tag{9}
 \end{aligned}
```

第二个条件只是一项实际计数，不需要检查四个任意函数的相关性。若不使用这个条件，把 (2) 中 $`\Delta`$ 改为 $`\Gamma/(80D)`$ 也成立。

**C. 双小素有限模及实格。** 对 $`\mathcal S`$，其 $`V,J`$ 边缘与 $`M_1,M_0`$ 的误差至多 $`b`$，在 $`V`$ 上允许保留标记 $`p`$，即测试任意 $`H_1(p,P)`$。要求

```math
 \left|\mathcal S[G(H)H_1(p,P)]-
    \sum_{d\le D}\mu_{\rm Mob}(d)\,M(G\chi_d)\,
                           M_1(H_1\mathbf1_{d\mid x})\right|\le b .\tag{10}
```

这里 $`\mu_{\rm Mob}`$ 是莫比乌斯函数。最后只用以下两类实格测试，实格取 (6) 指定的那一批。

```math
 \begin{aligned}
 &|\mathcal S[H_1(p,P)G(J)]|\le b
   &&\text{若每个 } p,C \text{ 上 }
       \sum_{pP\in XC,\ P\ {\rm odd}}H_1(p,P)=0,\\
 &|\mathcal S[h(V/X)G(J)]-M_1(h)M_0(G)|\le b
   &&\text{若 } h \text{ 在格内常值},\quad |h|\le1.
 \end{aligned}                                                     \tag{11}
```

式中 $`M_1(h)`$ 以标签的归一化实位置为自变量。第一行对所有可能的 $`p`$ 要求去均值，第二行允许格值随 $`X`$ 改变。

**D. 正部预算。** 要求 $`\mathcal W(s_+),\mathcal S(s_+),\mathcal L(s_+)`$ 各至多 $`\eta`$。由 (1) 第三个假设，一个充分的长度条件是

```math
 L^2\ge\frac{2048W_*'}{\lambda^2\eta^3},
       \qquad W_*'=3\prod_{3\le\ell\le R,\ \ell\ {\rm prime}}\ell/(\ell-1).
                                                                    \tag{12}
```

确实每份参数权至多 $`4W_*'L/(\lambda^2 K)`$。标记素数都超过或等于 $`X^\eta`$，每个标签至多有 $`1/\eta`$ 种标记，三个角色顺序至多六种。确定标记和顺序以后，参数完全确定。各辅助族的归一化分母至少为 $`tn/2`$。因 $`t\ge.23`$，(12) 有余量。若上游给的是 $`X^{-1/2+\zeta}\sum_e(s_e)_+\le 2X`$，只须在 (12) 之外另取 $`2X L^3/(nX^\zeta)\le1`$，或直接按同样的单项权界检验本节正部预算。

## 3. 为什么这些接口有余量

这些说明用来指定所需的解析输入及其精度，并不把一个定性 $`o(1)`$ 自动解释为已知起点。两种取整误差必须区分，普通倍数只需一维区间计数，带方程的边缘要用相应的解析估计。

- (4)、(6) 来自固定模的倍数计数与素数对数和。对 (5)，令

```math
          \Lambda=\log(49/27)+\log(73/51),\qquad
                        B_*=\log(73/51).
```

  在奇数标签上取容斥头两阶，第一阶主项为 $`\Lambda`$，第二阶至多 $`(\Lambda^2-B_*^2)/2`$，因为两个高于 $`X^{.51}`$ 的素因子不能同时出现。在 $`M_0`$ 下，先固定 $`q`$ 再数 $`x/q`$，第一阶同样成立，因为 $`qX^{.73}\le X^{.98}`$。第二阶可同样放大。第二阶取整时只对乘积不超过区间上端的素数组计 $`O(1)`$，固定前面的素数后对最后一个用素数计数上界，因其至少 $`X^{.27}`$，总损失 $`O(X/L)`$，带 $`q`$ 的版本先在 $`X/q`$ 上用同一估计再乘 $`\log_X q`$ 求和。以上给出下极限至少 $`\Lambda-(\Lambda^2-B_*^2)/2>.56`$，故 (5) 只需误差小于 .01。
- 对 (7)，[主族稿式 (8)](../../analytic/near-perfect.md) 用新二进权，三个位置之和的目标是 $`(1-8\eta)g(x)+2f(x)Z(x)`$，其中 $`Z`$ 是截断为 $`\eta`$ 的四段标记总量。因 $`g+2f=3,\ 0<g\le3/2,\ 0<f\le11/8`$，且 $`0\le Z\le1`$、$`n^{-1}\sum_x(1-Z(x))\to8\eta`$，目标与 $`3`$ 的平均差上极限至多 $`34\eta`$。故三项合计的误差可以要求小于 $`5\eta`$，另留 $`\eta`$ 给普通倍数计数。
- (8) 的有界测试估计见 [奇偶传播稿 (D)](../../tensor/parity_propagation.md)，与 $`X`$ 一起改变的测试也允许。对 (9) 第一行，只需在输出端的局部权中额外乘 $`\chi_d(H)\mathbf1_{d\mid V}`$。每个 $`\ell\mid d`$ 处条件于 $`\ell\mid V`$，原奇素权等于一，且 $`J=T^2 H V+2T`$（$`T=q/P`$）随着单位 $`T`$ 遍历单位。因为两个 $`T`$ 的输出差为两者差乘一个单位，这个断言在任意 $`\ell`$ 次幂模数下都成立。故在固定的输出类内，对 $`H`$ 平均 $`\chi_d(H)`$ 正好为零。可将 $`d`$ 并入固定模数应用主族稿 §4.2 的输出计数。大分母部分只看系数绝对上界。实际可直接取 $`R\ge D`$，但并非必需。
- (9) 第二行的极限上界可用 (8) 对固定模数的有界测试求得。在独立均匀的 $`H,V`$ 奇数剩余类空间上，令 $`a_\ell=|\chi_\ell(H)|`$。有 $`\mathbb E a_\ell=2/\ell`$，$`\mathbb E a_\ell^j\le1/(\ell-1)`$ 对 $`j\ge2`$ 成立。因此

```math
 \begin{aligned}
 \mathbb E\mathcal K^4
 &\le\prod_{\substack{\ell\le D\\\ell>2}}
       \mathbb E(1+\mathbf1_{\ell\mid V}a_\ell)^4\\
 &\le\prod_{\ell>2}\left(1+
       \frac{2^4-1+2((3/2)^4-1)}{\ell^2}\right)
   \le \exp(23.125/4)<326 .
 \end{aligned}
```

  第二行可直接用局部的精确表达
  $`1+(2^4-1)/\ell^2+(\ell-1)((1+1/(\ell-1))^4-1)/\ell^2`$，以及
  $`\sum_{\ell>2}\ell^{-2}\le\sum_{j\ge1}(4j(j+1))^{-1}=1/4`$。这里各乘积只取素数。若从 (8) 而非单项直接数 $`\mathcal K^4`$，可以把 (8) 的精度再取到 $`\min(a,1/D^4)`$，因为展开后至多 $`D^4`$ 项，各项均为两个有界测试的乘积。
- (10) 引用 [双小素的展开](../../tensor/bounded_dual.md) 第 2.2 节，允许第二端保留 $`p`$，理由与 [弱极限稿 (14)](../../tensor/unbounded_dual.md) 相同。在极限中固定奇平方自由 $`d`$ 有 $`M(|\chi_d|)\to2^{\omega(d)}/d,\ M_1(\mathbf1_{d\mid x})\to1/d`$。所以把该展开截在 $`D`$ 的误差上极限至多

```math
          \sum_{d>D}\frac{\tau(d)}{d^2}
              \le\frac{2(2+\log D)}{D}<b.
```

  最后一界由 $`\sum_{j\le t}\tau(j)\le t(1+\log t)`$ 分部求和得到。严格地，先截在更大的固定数 $`D'`$，只对 $`D<d\le D'`$ 用上述逐项极限，再让 $`D'`$ 增大。若构造有效门槛，可把 (10) 直接作为一个数值接口，或先在更大截断上把各项及尾部的总误差要求压到 $`b-2(2+\log D)/D`$ 以内。
- (11) 第二行是双小素在固定 $`q,y`$ 下的同余计数加一个实位格测试，见 [有界对偶稿 §2.1](../../tensor/bounded_dual.md)。第一行用 [弱极限稿 §6.1](../../tensor/unbounded_dual.md) 的两拆端双线性分离。说明格宽的显式取法如下。分离以后在各格只须以中点 $`A'`$ 代替 $`A=V/X`$，其中 $`B=J/X,\ r_0=pq/K,\ C=AB/r_0^2`$。原实权在归一化后的正测度极限是 $`\lambda^{-3}\,dA\,dB\,dC`$。这由先按 $`P,y`$ 数奇数，再对 $`p`$ 换元为 $`r_0`$，使用 $`|dC|=2AB\,dr_0/r_0^3`$ 得到。该公式也在 $`C`$ 端稍放宽的区间内成立。格内相对变化 $`|A'/A-1|\le\xi/\alpha`$，$`C`$ 同比变化，连续因子正好变化同样的相对量。仅边界 $`C`$ 距端点至多 $`2\xi/\alpha`$ 的两条带上需另算。未分离前后，可对这些固定条带用相同的分离估计，只测非负质量。因而误差上极限至多 $`20\xi/(\alpha\lambda)< b`$。替换后第一端每个 $`p`$ 每格上的和严格为零。对任意实际 $`X`$，(11) 直接以对应双线性量的有限误差为接口，不忽略边界项。

## 4. 有限奇素状态的直接提取

设 $`F`$ 满足 (1) 左侧。由 $`2s_+=s+|s|`$、(7) 和正部预算，

```math
       \mathcal W |s|\le45\eta,\qquad
       -\eta\le n^{-1}\sum F\le41\eta/3 .
```

每个需要的主族子概率都有 $`2t m_{uv}\ge .23/16`$，所以

```math
            \mathcal P_{uv}|s|\le\Delta,\qquad
            \mathcal P'|s|\le\Delta .                             \tag{13}
```

下文简记 $`\mu=M(F),\ m=M(F^2),\ a_j=M_j(F),\ b_j=M_j(F^2)`$；局部质量矩阵始终保留下标 $`uv`$。

在 (13) 取 $`v=B_2`$，三个 $`u`$ 均给 $`J`$ 状态 $`D_2`$。比较三行的一阶矩，得
$`|M_u F-M_{u'}F|\le2\Delta+6a\le3\Delta`$。再用全均值的上下界，得 $`|M_uF|\le4\Delta`$。对二次矩使用

```math
       |F(J)^2-(F(H)+F(V))^2|\le3|s|
```

及 (8)。每行误差至多 $`3\Delta+5a`$。比较两行时另加 $`2|M_u F-M_{u'}F|`$，得

```math
          |M_u(F^2)-m|\le 16\Delta.                              \tag{14}
```

用全奇格与 $`\mathcal P'`$ 的一阶矩，再用全奇格的二次矩，得

```math
  |a_0+a_2|,\ |a_1+a_3|\le6\Delta,\qquad
                    |b_0-m-b_2|\le12\Delta.                      \tag{15}
```

设 $`1<d\le D`$，记

```math
 R_d=M_2(\mathbf1_{d\mid x}),\qquad
 B_d=\mathcal P[|s|\mathbf1_{d\mid V}|\chi_d(H)|].
```

把 $`s`$ 乘 $`\mathbf1_{d\mid V}\chi_d(H)`$ 后取 $`\mathcal P`$ 平均。整端用 (8)，拆端 $`V`$ 用 (8) 和 $`|M\chi_d|\le a`$，输出 $`J`$ 用 (9)。于是

```math
          R_d\,|M(F\chi_d)|\le B_d+4a.                            \tag{16}
```

同样把平方差乘这个测试，整端平方项误差至多 $`a`$，$`V`$ 的平方项绝对值至多 $`2a`$，$`J`$ 的平方项绝对值至多 $`a`$，交叉项绝对值至多 $`2a+2R_d|M(F\chi_d)|`$。所以

```math
          R_d\,|M(F^2\chi_d)|\le5 B_d+14 a.                         \tag{17}
```

这些式子直接排除了有限个奇素标记方向，不必通过小指数段的平均来证明平稳分布。

合并误差时，按正测度 $`|s|\,d\mathcal P`$ 用 Hölder，而不是对每个 $`d`$ 重复支付完整误差。由 (9)、(13)，

```math
 \sum_{1<d\le D} B_d\le
 \min\!\left(D\Delta,\ \Delta^{3/4}(3\cdot400)^{1/4}\right)
 \le\min(D\Delta,6\Delta^{3/4})\le\Gamma/80 .                       \tag{18}
```

最后一步正是 (2) 的选择。由于 $`M_1(\mathbf1_{d\mid x})/R_d\le4`$，(10)、(16)、(17) 合起来对 $`j=1,2`$ 和 $`|H_1|\le1`$ 给出

```math
 \left|\mathcal S[F(H)^jH_1(p,P)]-M(F^j) M_1(H_1)\right|
 \le b+20\sum_d B_d+56Da\le\Gamma.                                \tag{19}
```

这里 $`\sum_d`$ 仍只取 $`1<d\le D`$。上面还剩 $`\Gamma/4`$ 的余量。

## 5. 强迫两个中段的方差都小

由双大素族正部界及单点边缘，
$`a_2+a_3\le\eta+3a+4\Delta\le5\Delta`$。
由双小素族、(19) 及单点边缘，
$`a_0+a_1\le\eta+\Gamma+2b+4\Delta\le2\Gamma`$。
结合 (15)，第二个和又至少为 $`-17\Delta`$。因此

```math
      |a_0+a_1|\le 2\Gamma,\qquad |a_1-a_2|\le3\Gamma,\qquad
                          \mathcal S|s|\le4\Gamma .                \tag{20}
```

最后一项直接由 $`2\mathcal S s_+-\mathcal S s`$ 得到。由 (19)、(20) 和双小素的平方差，得

```math
 |b_0-m-b_1|\le12\Gamma+\Gamma+2b+2(4\Delta+\Gamma)
                      \le20\Gamma,\qquad
                         |b_1-b_2|\le21\Gamma .                   \tag{21}
```

在每个 $`p`$ 和实格 $`C`$ 中，令 $`h_{p,C}`$ 是所有奇数 $`pP\in XC`$ 上 $`F(pP)`$ 的平均。写 $`G(p,P)=F(pP)-h_{p,C}`$，其中 $`C`$ 为标签所在格，$`|G|\le2`$。有 $`M_1 G=0`$ 和 $`M_1(G F)=M_1(G^2)`$。用 (19)、(11) 第一行和 (20)，

```math
 \begin{aligned}
 M_1(G^2)&\le|\mathcal S(Gs)|+|\mathcal S(G F(H))|
                         +|\mathcal S(GF(J))|+2b\\
          &\le 8\Gamma+2\Gamma+4b\le16\Gamma.                    \tag{22}
 \end{aligned}
```

### 5.1 两个标记共用同一标签

令 $`p`$ 取遍 $`E_1`$ 中的标记素数，写 $`w_p=(\log_Xp)/p,\ \bar h_C=W_*^{-1}\sum_p w_p h_{p,C}`$。用权重方差等式

```math
 \sum_p w_p|h_{p,C}-\bar h_C|^2
       =\frac1{2W_*}\sum_{p\ne p'}w_p w_{p'}|h_{p,C}-h_{p',C}|^2 .
```

对每个不同的 $`p,p'`$，在右侧用它们在 $`XC`$ 中的所有共同奇数倍数 $`x`$ 作中介，应用
$`|h_{p,C}-h_{p',C}|^2\le2|F(x)-h_{p,C}|^2+2|F(x)-h_{p',C}|^2`$
后取平均。由 (6) 的两种 $`1\pm.05`$ 计数，乘回奇数单标记数及标记的对数权，再对各格相加，得到

```math
 M_1\big((h_{p,C}-\bar h_C)^2\big)
       \le\frac{2\cdot1.05}{.95 W_*}\,M_1(G^2).
```

这里用了每个 $`x`$ 上 $`\sum_{p'\mid x}\log_Xp'\le1`$，因此不必按最多三个标记再付因子三。令 $`h_C`$ 是 $`F`$ 在 $`M_1`$ 测度下、给定实格的真实条件均值。它优于 $`\bar h_C`$ 的均方误差。按 $`p,C`$ 的正交分解给出

```math
          M_1((F-h_C)^2)\le12 M_1(G^2)\le192\Gamma.               \tag{23}
```

### 5.2 再消去实格

以 $`h(V/X)=h_C`$ 乘边和，利用 (19)、(20) 及 (11) 第二行，得到

```math
 |M_1(h^2)+(\mu+a_0)a_1|\le 4\Gamma+\Gamma+2b .
```

因为 $`M_1 h=M_1 F=a_1`$，且 $`|a_1+a_0|\le2\Gamma,\ |\mu|\le4\Delta`$，有
$`M_1(h^2)-a_1^2\le12\Gamma`$。结合 (23)、(21) 及 (20)，

```math
      M_1((F-a_1)^2)\le210\Gamma,\qquad
      M_2((F-a_1)^2)\le240\Gamma.                                \tag{24}
```

第二个界用 $`b_2-b_1`$ 和 $`2a_1(a_1-a_2)`$ 的绝对值。至此仍未把 $`a_1`$ 当成零。

## 6. 一个固定素因子区间把常数压到零

若 $`x\in\mathcal B`$，则 $`Z_1(x)+Z_2(x)\ge.27`$。由 (24)，

```math
 \begin{aligned}
 M(\mathbf1_{\mathcal B}(F-a_1)^2)
       &\le (t+a)(210+240)\Gamma/.27\le500\Gamma ,\\
 M_0(\mathbf1_{\mathcal B}(F-a_1)^2)&\le500\Gamma/(t-a)\le2200\Gamma .
 \end{aligned}
```

第二行只用 $`Z_0\le1`$。回到主族全奇格 $`\mathcal P`$。由 (5) 和边缘界，

```math
 \mathcal P(\mathbf1_{\mathcal B}(H)\mathbf1_{\mathcal B}(J))
       \ge .55+.55-1-3a\ge.09.
```

这里不要求整端与小素端独立。记交事件为 $`\mathcal J`$。在此事件上，用
$`3a_1=s+\sum_{x=H,V,J}(a_1-F(x))`$
及四项的平方上界，得

```math
 \begin{aligned}
 .81 a_1^2
 &\le 9a_1^2\mathcal P(\mathcal J)\\
 &\le4\big(3\Delta+(500+240+2200)\Gamma+12a\big)
 \le12000\Gamma .
 \end{aligned}
```

故 $`a_1^2\le15000\Gamma`$，由 (21)、(24) 有 $`b_1,b_2\le16000\Gamma`$。

在 $`\mathcal P'`$ 上用
$`F(V)^2\le2F(H)^2+2F(J)^2+3|s|`$，得
$`b_3\le2m+2b_1+3\Delta+5a`$。由 (15)，$`b_0\le m+b_2+12\Delta`$。四段合计因而至多

```math
                  \sum_{j=0}^3 b_j\le3m+80000\Gamma+20\Delta .
```

因 $`\sum_j Z_j(x)\le1`$，

```math
 \begin{aligned}
  m&\le 8r+4a+(t+a)\sum_j b_j\\
   &\le 8r+4a+\tfrac14(3m+80000\Gamma+20\Delta).
 \end{aligned}
```

这里 $`t+a\le1/4`$ 因为 $`a\le 2r`$。于是 $`m\le32r+80000\Gamma+20\Delta+16a`$。再由 (14)，

```math
        \frac1n\sum_I F^2\le32r+80000\Gamma+36\Delta+16a
                          <.59\,\varepsilon^2 .
```

柯西不等式推出 (1)。在这个方法中，两次求均值用到的面积是固定的，末步的损失不需要在 $`\log_Xp\to0`$ 的超小区间上做迭代。

## 7. 起点递归和上游截断

以下是一个可接收有效解析模量的明确递归。写 $`N_A(r,D,a,\xi)`$ 表示普通倍数和素数输入 (4)–(6) 以及 $`M_u Z_j`$ 的误差要求的门槛。$`N_A`$ 只涉及一维素数统计和倍数取整。其余模量取下列精确目标。

| 接口 | 必须在门槛后保持的有限误差 |
|---|---|
| $`R_{\rm loc}(r,\eta,D,a)`$ | 主族总截断、比较格和双大素边缘所需的奇素截断。给定下游精度后，先令固定模模型的尾部低于各自精度的三分之一 |
| $`N_{\rm main}(r,\eta,D,a,R)`$ | (7)、(8)、(9) 及 $`\mathcal P_{uv},\mathcal P'`$ 的三条单端误差 |
| $`N_{\rm large}(r,a,R)`$ | $`\mathcal L`$ 的三条单端误差各至多 $`a`$ |
| $`N_{\rm small}(r,D,b,\xi)`$ | $`\mathcal S`$ 的两个拆端、(10)、(11) 的误差各至多 $`b`$ |

这里需要的是**在所给精度之后始终有效**的模量，而非某次计算恰好通过的尺度。若几项解析估计原来按先 $`X\to\infty`$ 再 $`R\to\infty`$ 陈述，可先用其固定模模型的余项上界选 $`R`$。例如主族实际输出密度与理想密度的均方根尾部为 $`O(1/R)`$，双大素的边缘尾部为 $`O(1/R)`$；有显式常数即可直接代入。也可保留调用者另外给出的该模量。不需要不同族的 $`R`$ 相同，此处取共同值只为简化写法。

对给定 $`\varepsilon`$ 先按第 1 节定参数，再取 $`R\ge R_{\rm loc}`$，最后取

```math
 \boxed{\displaystyle
 X_{\rm test}=\left\lceil\max\left\{
       N_A,\ N_{\rm main},\ N_{\rm large},\ N_{\rm small},\
       (4/\alpha)^{4/\eta}+1,\
       \exp\sqrt{\frac{2048 W_*'}{\lambda^2\eta^3}}
                         \right\}\right\rceil .}                 \tag{25}
```

参数按上表传入。给出的递归已将本稿用到的紧性、弱极限、对角序列、无穷多个频率检验改成有限条误差约束。在没有有效的解析模量时，(25) 是条件式，不能把它当成已经得到的具体整数上界。

**上游的截断可直接代入。** 设 $`f`$ 是反例候选，$`T\ge1`$，
$`g=\min(T,\max(-2T,f))`$，$`F=g/(2T)`$。则 $`|F|\le1`$，每条边 $`s_e(F)_+\le (s_e(f))_+/(2T)`$。若已得

```math
      n^{-1}\sum |g|\ge m_0,\qquad n^{-1}\sum g\ge-\lambda_0,
       \qquad 0<m_0\le 2T ,
```

令 $`\varepsilon=m_0/(2T)`$。当 $`\lambda_0\le 2T\eta`$ 且第三个预算也成立，(1) 给出矛盾。由 (2) 的下界，

```math
                     2T\eta\ge
       3\cdot10^{-15}\,m_0^{8/3}(2T)^{-5/3}.                       \tag{26}
```

因此上游若能把均值损失控制为 $`C T^{-p}+u`$，只要 $`p>5/3`$ 就可以先选一个固定截断 $`T`$ 再选残差 $`u`$。充分条件之一为

```math
 T\ge\max\!\left(1,m_0/2,
        \big(2^{8/3}C/(3\cdot10^{-15}m_0^{8/3})\big)^{1/(p-5/3)}\right),
 \qquad
 u\le 1.5\cdot10^{-15}m_0^{8/3}(2T)^{-5/3}.
```

这里不要求原向量有任何一致的高阶矩。
