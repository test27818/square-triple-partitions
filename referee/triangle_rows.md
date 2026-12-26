# 三角法的逐点对称权

## 1. 可以直接调用的结论

令 $`X\to\infty,\ V=(X/100,X]\cap\mathbb Z,\ n=|V|,\ l=99X/100`$。取所有有序记录

```math
 (x,b,d,t,s),\qquad x,b\in V,\qquad d,t\in\mathbb Z_{>0},\qquad
 a=dt\in V,\qquad bd-xt=2s,\quad s\in\{1,-1\}.                 \tag{1}
```

$`d,t\asymp\sqrt X`$ 已由这些限制给出，不再加截断。对正整数 $`v`$，记 $`\iota(v)=O,L,H`$ 分别对应奇数、$`2\bmod4`$、$`0\bmod4`$。按 $`O,L,H`$ 顺序定义

```math
 U=\begin{pmatrix}5/4&1/2&1\\1/2&1/2&1\\1&1&0\end{pmatrix},
 \qquad
 \mathfrak C=\prod_{p>2}\frac{p(p-2)}{(p-1)^2},\qquad
 F(v)=\prod_{\substack{p\mid v\\p>2}}\frac{p-1}{p-2}.          \tag{2}
```

乘积下标 $`p`$ 均指素数。给每条记录权

```math
 \boxed{\ \omega(x,b,d,t,s)=
     \frac12\frac{2\sqrt{xab}}{n^2}\,
        U_{\iota(x),\iota(b)}\,\mathfrak C F(x)F(b).\ }       \tag{3}
```

这里对每个奇素数分别配权。因为 $`(x,b)\mid2`$，若 $`p>2`$ 整除 $`xb`$，则恰有一个 $`F`$ 提供 $`(p-1)/(p-2)`$，对应局部因子正好为 $`p/(p-1)`$。其余奇素数的局部因子为 $`p(p-2)/(p-1)^2`$。

**逐点定理。** 令 $`I,J`$ 为 $`(X/100,X]`$ 中任意两个实区间，长度记为 $`|I|,|J|`$。令 $`i=\iota(x)`$。对每个 $`x\in V`$、$`j\in\{O,L,H\}`$ 以及给定符号 $`s`$，有

```math
 \sum_{\substack{(1)\ \text{固定 }x,s\\ a\in I,\ b\in J,\ \iota(b)=j}}
      \omega
 =\frac12\,K_{ij}\,\frac{|I||J|}{l^2}
     +O\big((\log X)^{-1/6}(\log\log X)^{O(1)}\big),            \tag{4}
```

其中

```math
 K=\begin{pmatrix}
 5/8&1/8&1/4\\
 1/4&1/4&1/2\\
 1/2&1/2&0
 \end{pmatrix}.
```

误差对 $`x,s,I,J`$ 一致，是绝对误差。区间端点可以开或闭。对任意固定实数 $`k\ge0`$，有

```math
 \sup_{x\in V}\ \sum_{(1)\ \text{固定 }x}\omega
             \left(\frac b{\varphi(b)}\right)^k\ll_k 1 .       \tag{5}
```

特别地，把同一 $`x,b`$ 的记录权相加成 $`W_{xb}`$，则

- $`W`$ 非负对称、对角线为零。每一行和 $`1+o(1)`$ 一致成立，每个非零记录权 $`X^{-1/2+o(1)}`$。
- 给定 $`x`$，按行归一化抽样，$`a,b`$ 的实位极限为两个独立均匀分布。$`b\equiv x\bmod2`$ 的行概率至少 $`1/2-o(1)`$。任取长度均 $`\gg X`$ 的 $`I,J`$，联合要求 $`a\in I,b\in J,b\equiv x\bmod2`$ 的概率仍有正下界，且在此条件下 $`b/\varphi(b)`$ 的任意固定阶矩有界。
- $`W_{xb}\le X^{-1/2+o(1)}`$。每个允许的记录代表互异的三个数，且 $`xab+1=(xt+s)^2`$。交换 $`x,b`$ 时交换 $`d,t`$ 并将 $`s`$ 反号，所有条件和权不变。

这里的行指 (1) 中的 $`x`$ 或对称位置 $`b`$。没有把 $`a=dt`$ 当作第三个同权的均匀端点。对固定 $`x,b,s`$，可能的 $`d`$ 在模 $`x/(x,b)`$ 的一类里，而 $`(x,b)\le2,\ d\ll\sqrt X`$，所以至多一种。若 $`x=b`$，则 $`x\mid2`$；若 $`x=a`$ 则 $`d\mid2`$；若 $`b=a`$ 则 $`t\mid2`$。对大 $`X`$ 都不可能。$`H,H`$ 类型也不出现。由 $`bd\cdot xt=xab\asymp X^3`$ 及 $`bd-xt=2s`$，知 $`bd,xt\asymp X^{3/2}`$，故确有 $`d,t\asymp\sqrt X`$。

## 2. 逆元的区间估计

**可选的自包含证明。** [triangle_inverse.md](triangle_inverse.md) 直接在本题用到的 $`N\ll\sqrt X,\ M\asymp X,\ (a,M)\le(\log X)^{O(1)}`$ 上证明前缀上界 $`O(\sqrt X(\log X)^{-1/2}(\log\log X)^3)`$。采用它时本节可跳过 (6) 和降模容斥，直接对所有 $`1\le h\le L`$ 取 $`a=hA`$ 后以两个前缀相减，再读本节末段的区间截断证明。下面保留较短的文献证明，两路任选其一。

唯一的专门解析输入是 [J. Bourgain 与 M. Z. Garaev，*Kloosterman sums in residue rings*，Acta Arith. 164 (2014)，第 45 页定理 5](https://www.impan.pl/shop/publication/transaction/download/product/83636#page=3)，也见 [预印本第 4 页](https://arxiv.org/pdf/1309.1124#page=4)。原文在单位逆元上求和，模数可为合数。记 $`e_M(z)=\exp(2\pi iz/M)`$。对某个足够小的固定 $`c>0`$，当 $`N>M^c,\ (a,M)=1`$ 时，

```math
 \left|\sum_{\substack{1\le v\le N\\(v,M)=1}}
                  e_M(a\bar v)\right|
 \ll N(\log M)^{-1/2}(\log\log M)^{O(1)} .                   \tag{6}
```

这里只在 $`N=M^{1/2+o(1)}`$ 处使用。以下记 $`\mathcal E=(\log X)^{-1/2}(\log\log X)^{O(1)}`$，每次出现隐含的固定幂允许增大。

**区间引理。** 若 $`M\asymp X,\ (A,M)\le2`$，$`D`$ 为端点均在固定比例 $`\sqrt X`$ 范围内的任意区间，$`T`$ 为长度 $`O(X)`$ 的任意区间，则

```math
 \#\{u\in D,\ v\in T:(u,M)=1,\ v\equiv A\bar u\bmod M\}
 =|D|\frac{\varphi(M)}M\frac{|T|}M+O(\sqrt X\,\mathcal E).    \tag{7}
```

变量为整数。常数不依赖于 $`A`$，包括 $`A`$ 由一个很大的可逆模乘子决定的情形。

确实，取 $`L=\lceil(\log X)^2\rceil`$，$`1\le h\le L`$。令 $`g=(hA,M)\le2L,\ M'=M/g,\ a=hA/g`$。于是 $`(a,M')=1`$。从模 $`M`$ 降到模 $`M'`$ 时，还要排除整除 $`M`$ 而不整除 $`M'`$ 的素数。令它们的积为 $`R\mid g`$。容斥得到

```math
 \sum_{\substack{u\in D\\(u,M)=1}}e_M(hA\bar u)
 =\sum_{r\mid R}\mu(r)
   \sum_{\substack{v\in D/r\\(v,M')=1}}
       e_{M'}(a\bar r\,\bar v).
```

两个前缀的端点都是 $`\asymp\sqrt X/r=(M')^{1/2+o(1)}`$，故可各用 (6)。因 $`\sum_{r\mid R}1/r\ll 1+\log(2L)`$，上式为 $`O(\sqrt X\,\mathcal E)`$，一致于上述 $`h`$。这一步只对小频率作容斥，不能对任意非单位系数直接引用 (6)。

为说明区间截断的误差，模 $`M`$ 先取完整周期，余部化成圆周弧。对该弧两端各放宽或缩小 $`\delta_0=1/\log X`$，与积分为 1 的 Fejér 核 $`L^{-1}|\sum_{j=0}^{L-1}e^{2\pi ijt}|^2`$ 卷积。由核在 $`\|t\|\ge\delta_0`$ 的积分为 $`O(1/(L\delta_0))`$，加减这一常数即可逐点夹住弧指示函数。若弧太短或余弧太短，相应取空集或全圆。零频差 $`O(1/\log X)`$，第 $`h\ne0`$ 个系数 $`O(1/|h|)`$，只到 $`L-1`$。上述频率界求和只多 $`O(\log L)`$。最后 $`\#\{u\in D:(u,M)=1\}=|D|\varphi(M)/M+O(\tau(M))`$。这就给 (7)，也容许端点处的单点。 

## 3. 固定 $`x`$ 的原始局部计数

令

```math
 \Phi_o(x)=\prod_{\substack{p\mid x\\p>2}}(1-1/p).
```

令 $`D`$ 如 (7)，$`J\subset(X/100,X]`$，先不限制 $`a`$。固定奇正整数 $`r`$ 和 $`\sigma=0,1,2`$，令 $`q=2^\sigma r`$。数

```math
 d\in D,\quad b\in J,\quad q\mid b,\quad bd\equiv2s\bmod x .
```

若 $`(r,x)>1`$ 则没有解。否则令 $`G=(q,x)`$。当 $`G\nmid 2`$ 也无解。余下置 $`m=x/G,\ b=qv,\ h=(d,m)`$，则 $`h\mid(2/G,m)`$，且

```math
 d=hu,\quad M=m/h,\quad (u,M)=1,\qquad
 v\equiv\frac{2s}{Gh}\,\overline{q/G}\,\bar u\bmod M .
```

这里 $`(q/G,m)=1`$，右边系数和 $`M`$ 的最大公因数至多 2。对 $`D/h,J/q`$ 使用 (7)，每个 $`h`$ 的主项为

```math
 \frac{|D||J|}{x}\frac{G}{q}\frac{\varphi(x/(Gh))}{x/(Gh)} .
```

故总计数为

```math
 \frac{|D||J|}{x}\frac{\Phi_o(x)}r B_{i,\sigma}
       +O(\sqrt X\,\mathcal E),\qquad
 B=\begin{pmatrix}
 1&1/2&1/4\\
 3/2&1&1/2\\
 1&1/2&0
 \end{pmatrix}.                                                 \tag{8}
```

三列分别为不限制、要求偶、要求被 4 整除。特别是 $`x=2\bmod4,\sigma=0`$ 时，$`h=1,2`$ 给 $`1/2+1=3/2`$，若一开始只取 $`(d,x)=1`$ 会丢掉主项。对 $`x\equiv0\bmod4,\sigma=2`$ 的零项直接按无解计入。

相邻列相减，改成 $`b`$ 的三类 $`O,L,H`$，主项中 $`B_{i,\sigma}`$ 变为

```math
 T_{ij},\qquad
 T=\begin{pmatrix}1/2&1/4&1/4\\1/2&1/2&1/2\\1/2&1/2&0\end{pmatrix}.
```

也就是相对于自然列密度 $`(1/2,1/4,1/4)`$，有奇数时密度为 1，两偶中至少一个为 $`L`$ 时为 2，$`H,H`$ 时为 0。逐项乘 $`U`$ 得 $`K`$，三个行和都为 1。以上误差一致于任意 $`r`$，即使 $`J/q`$ 远短于 1 也只使用绝对误差。

## 4. 奇素数权与行内矩

要对每个 $`x`$ 一致，不能把所有大素数因子在 $`x`$ 上的权都按均值去掉。这里保留 $`F(x)`$ 原样，只对 $`b`$ 的权作可控截断。

对固定 $`k\ge0`$，写

```math
 G_k(b)=F(b)\Phi_o(b)^{-k},\qquad
 g_k(p)=\frac{p-1}{p-2}(1-1/p)^{-k}-1\quad(p>2).
```

有 $`0\le g_k(p)\ll_k 1/p`$，并将 $`g_k`$ 乘性延拓到奇无平方因子数，$`g_k(1)=1`$。取 $`Z=(\log X)^2,\ P_Z=\prod_{2<p\le Z}p`$。一致于 $`1\le b\le X`$，

```math
 G_k(b)=\big(1+O_k(1/\log X)\big)
            \sum_{\substack{r\mid P_Z\\r\mid b}}g_k(r),\qquad
 \sum_{r\mid P_Z}g_k(r)\ll_k(\log\log X)^{O_k(1)} .             \tag{9}
```

第一式因 $`b`$ 至多有 $`\log X/\log2`$ 个不同素因子。第二式由欧拉乘积与 $`\sum_{p\le Z}1/p\ll\log\log(3Z)`$ 得到，这个上界也可令 $`s'=1+1/\log Z`$，用 $`\sum_{p\le Z}1/p\le e\log\zeta(s')`$ 及积分判别直接证明。相同估计给 $`F(x)\ll(\log\log X)^{O(1)}`$。

用 (8) 的三类版本逐项相加，乘上 $`\mathfrak C F(x)U_{ij}`$。由于 (9) 的系数绝对和很小，全部误差仍为 $`O_k(\sqrt X\,\mathcal E)`$。主项的奇部因子是

```math
 \mathfrak C F(x)\Phi_o(x)
 \prod_{\substack{2<p\le Z\\p\nmid x}}\left(1+\frac{g_k(p)}p\right).
```

补回 $`p>Z`$ 的相对误差 $`O_k(1/Z)`$。当 $`k=0`$，若 $`p\mid x`$，局部乘积为

```math
 \frac{p(p-2)}{(p-1)^2}\frac{p-1}{p-2}(1-1/p)=1.
```

若 $`p\nmid x`$，局部乘积为

```math
 \frac{p(p-2)}{(p-1)^2}\left(1+\frac1{p(p-2)}\right)=1 .
```

所以主项逐素数精确抵消，**不要求 $`x/\varphi(x)`$ 有界**。一般 $`k`$ 得到

```math
 M_k(x)=\prod_{\substack{p>2\\p\nmid x}}
  \frac{1+g_k(p)/p}{1+g_0(p)/p},\qquad 1\le M_k(x)\ll_k1,       \tag{10}
```

因为每个比值为 $`1+O_k(p^{-2})`$。再补回 $`b/\varphi(b)`$ 的二进因子，记 $`\epsilon_j=0`$ 若 $`j=O`$，否则为 1。于是

```math
 \sum_{\substack{d\in D,\ b\in J\\bd\equiv2s\bmod x,\ \iota(b)=j}}
   U_{ij}\mathfrak C F(x)F(b)(b/\varphi(b))^k
 =
 \frac{|D||J|}{x}\,K_{ij}2^{k\epsilon_j}M_k(x)
 +O_k(\sqrt X\,\mathcal E).                                    \tag{11}
```

非负性保证 (9) 的逐点相对截断误差只乘上已估出的整张矩形总和。式 (11) 对 $`d,b`$ 的任意矩形成立，$`t=(bd-2s)/x`$ 随即为正整数。

## 5. 实位变换与误差

固定 $`x,s`$，把 $`d,b`$ 暂看成实变量。由

```math
 a=\frac{d^2 b-2sd}{x},\qquad
 \frac{\partial a}{\partial d}=\frac{2db-2s}{x},\qquad
 xab=(db-s)^2-1
```

知在有关范围内变换单调，且

```math
 \frac{2\sqrt{xab}}{n^2}\frac{dd\,db}{x}
   =\frac{\sqrt{(db-s)^2-1}}{db-s}\,\frac{da\,db}{n^2}
   =(1+O(X^{-3}))\,\frac{da\,db}{n^2}.                         \tag{12}
```

这里 $`dd`$ 表示变量 $`d`$ 的微分。这个因子来自实曲线的雅可比，符号的 $`1/2`$ 尚未乘入。

为将 (11) 用在弯曲边界，按 $`(d/\sqrt X,b/X)`$ 取固定紧矩形，覆盖全部可能参数且第一坐标下界严格正，例如 $`[1/200,20]\times[1/100,1]`$。切成边长至多 $`\xi=(\log X)^{-1/6}`$ 的等距格。变量 $`a/X`$ 在其上有一致有界的一阶导数，且对第一坐标的偏导一致有正下界。因此约束 $`a\in I,b\in J`$ 的边界格总面积 $`O(\xi)`$，一致于 $`I,J,x,s`$。函数 $`\sqrt X\,2\sqrt{xab}/n^2`$ 在该矩形上有界且一致 Lipschitz。用非负上下和，主项和积分相差 $`O_k(\xi)`$，所有矩形计数误差合计 $`O_k(\xi^{-2}\mathcal E)`$。由 (12) 并乘 $`1/2`$，得更强的统一公式

```math
 \sum_{\substack{(1)\ \text{固定 }x,s\\a\in I,\ b\in J,\ \iota(b)=j}}
  \omega (b/\varphi(b))^k
 =
 \frac{K_{ij}}{2}\,2^{k\epsilon_j}M_k(x)\frac{|I||J|}{l^2}
 +O_k\big((\log X)^{-1/6}(\log\log X)^{O_k(1)}\big).           \tag{13}
```

以 $`l^2`$ 代 $`n^2`$ 的误差为 $`O_k(X^{-1})`$。取 $`k=0`$ 得 (4)，对三类和两符号求和即得 (5)。

## 6. 可以直接使用的三角区间

取 $`I=[X/50,X/25]`$，若 $`x\le X/2`$ 取 $`J=[x,2x]`$，若 $`x>X/2`$ 取 $`J=[x/2,x]`$，并与 $`V`$ 的实区间相交。总有 $`|J|\ge X/100`$。由 (4)，对每个 $`x`$，满足 $`a\in I,\ b\in J,\ b\equiv x\bmod2`$ 的两符号记录权之和至少

```math
 \frac{1}{2}\frac{(1/50)(1/100)}{(.99)^2}-o(1)
 = \frac1{9801}-o(1).                                        \tag{14}
```

在此区间有 $`w=(x+b)/2\in V`$，且

```math
 2dw-x(t+d)=2s,\qquad 2tw-b(t+d)=-2s.
```

对应另两条记录为 $`(x,w,2d,t+d,s)`$ 和 $`(b,w,2t,t+d,-s)`$。新第三标号

```math
 a_1=2d(t+d)=2a(1+d/t),\quad a_2=2t(t+d)=2a(1+t/d)
```

均在 $`V`$，因为 $`d/t=x/b+2s/(bt),\ t/d=b/x-2s/(dx)`$，二者均在 $`[1/2-o(1),2+o(1)]`$。每条新记录分别由原记录单射得到，第一条给定 $`x,w,2d,t+d,s`$ 后先还原 $`b=2w-x`$，第二条同理。两条边各自的三个标号互异由 (1) 的一般论证保证。没有假设三条边的第三标号彼此或与别的边互异。

由 (5)，在 (14) 中附加 $`b/\varphi(b)\le C`$ 只损失 $`O_k(C^{-k})`$ 质量。可取一个充分大的绝对 $`C`$ 保留一致正比例。另有

```math
 1\le F(v)\le\mathfrak C^{-1}v/\varphi(v).
```

因此在这个附加限制下，原记录权至多是第一条新记录权的绝对常数倍。对第二条新记录，类似上界为 $`O(F(x))`$ 倍，若未限制 $`x/\varphi(x)`$ 不宜直接写成绝对常数倍。此处专门标明两侧的差异，供后续负对偶论证使用。
