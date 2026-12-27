# 给定标签按短素因子质量越过四分之一，倍长块费用为常数

这是 [exterior_stability](exterior_stability.md) 的有限版本所需的中端选择。不求给定实际标签的一个特定子集和落入随机格。选取费用逐个标签分配，随后只对整数 $`p`$ 的倍长区间核算最坏上界。

设

```math
 I=(.01X,X],\quad n=|I\cap\mathbb Z|,\quad Q=\sqrt X,\quad
 \lambda=.99,\quad \ell=\log X,\quad L=1.5\ell,\quad
   \log\ell\ge160,\quad H=\lceil e^{63}\rceil,\quad \delta=H^{-1}.
```

对奇数层按 $`M f=(2/n)\sum_{v\in I,\ v\ {\rm odd}}f(v)`$ 计。$`w_l=\log_X l`$ 总是素数的指数，所有求和中的素数均按不同因子计。令

```math
 \begin{split}
 W_0(v)&=\sum_{l\mid v,\ w_l\in[\delta,.25-\delta]} w_l,\qquad
 U(v)=\tfrac14\sum_{l\mid v,\ w_l\in[.25+\delta,.5-\delta]}w_l,\\
 W(v)&=\sum_{l\mid v,\ w_l\in[4\delta,.25-8\delta]}w_l,\qquad
       x=M F_+,\qquad |F|\le1 .
 \end{split}
```

这里及下文，$`M F_+`$ 表示 $`M(F_+)`$。

## 1　有限选择

可取非负系数 $`a(p,P)`$ 满足以下三条。$`P`$ 是自由奇整数，不要求素数，$`p`$ 是奇平方自由数。非零项要求

```math
  V=pP\in I,\quad (p,P)=1,\quad
       .25+4\delta<\log_X p\le.5-4\delta,\quad
       w_l\ge4\delta\ \text{对所有素数 }l\mid p .
```

记 $`A_0(v)=\sum_{pP=v}a(p,P)`$ 及 $`a^*(p)=\sup_P a(p,P)`$。则

```math
 \begin{split}
    &0\le A_0(v)\le\mathbf1_{\{F(v)>0\}},\\
    &M[F_+\{(W_0-.25)_++U\}]
                  \le M(F A_0)+.001x+40\delta,                  \tag{1}\\
    &\sum_{D\le p<2D}a^*(p)\le22D/\ell \qquad(D>0).            \tag{2}
 \end{split}
```

式 (1) 的 $`U`$ 特意按 $`1/4`$ 倍的整个中段计，因而不用另作按斜率测试的小端投影。

只考虑 $`F(v)>0`$ 且 $`v`$ 不含任何 $`l\ge X^{4\delta}`$ 的平方因子的标签。第一批，给每个 $`w_l\in(.25+4\delta,.5-4\delta]`$ 的素因子以 $`p=l`$，给权 $`w_l/4`$。第二批，置 $`\theta=.25+4\delta`$，仅当 $`u_v=W(v)-\theta\ge.001`$ 时使用。用 $`W(v)`$ 的那份素因子，每次按未取各枚 $`w_l`$ 的比例抽一枚，不放回，取累计量首次严格超过 $`\theta`$ 时的乘积 $`p`$。将总质量 $`u_v`$ 按这个选择的真实概率分给各份 $`p`$。最后一步增加至多 $`.25-8\delta`$，故所有指数都合法。两批所用素因子集合不交，每人总权至多一。

核对 (1)。未选到的平方标签比例至多 $`3\sum_{k\ge X^{4\delta}}k^{-2}<\delta`$。对任何上述固定指数条带 $`[s,t]`$，以奇数倍数计数得

```math
 M\!\left(\sum_{l\mid v,\ s\le w_l\le t}w_l\right)
            \le t-s+30/\ell+4X^{-1/2}
```

（上端不超过 .5）。可用[带标记窄带 §2](marked_gap.md) 的初等对数调和和。$`W_0-W`$ 条带总宽 $`10\delta`$，$`U`$ 丢掉的条带宽至多 $`6\delta`$，前者还要付 $`\theta-.25=4\delta`$ 及丢掉的 $`.001x`$。合计小于 (1) 所给预算。

## 2　为什么能在一个块里同时对所有 P 取上确界

对第二批将 $`u_v`$ 分入 $`[u,2u)`$，取 $`u=.001\cdot 2^j,\ 0\le j\le9`$。固定 $`u`$ 后，每个有序路径 $`l_1,\ldots,l_k`$ 的权至多

```math
        2u\prod_{i=1}^k\frac{w_{l_i}}{\theta+u-s_{i-1}},
                       \qquad s_i=\sum_{j=1}^i w_{l_j},\
                              s_0=0 .
```

这条上界已经不依赖 $`P`$。把最后一枚以外的前缀乘积记作 $`d`$。若最后一枚要使 $`p\in[D,2D)`$，它必在 $`[D/d,2D/d)`$。此段若有合格素数，则 $`D/d\ge X^{4\delta}/2`$。按[第 51 篇 §2](../51_local_character.md)的模一公式，
$`\sum w_{l_k}\le1.01D/(\ell d)`$。最后一步的分母仍然保留。

现在允许前缀有重复素数，保留 $`s_{k-1}\le\theta`$。对 $`0\le v\le\theta`$，所有后续前缀含最后分母的调和总费用满足

```math
 T(v)=\frac{1+\displaystyle\sum_{\substack{l\ \text{属 }W\text{ 的指数段}\\w_l\le\theta-v}}
                                (w_l/l)\,T(v+w_l)}
                      {\theta+u-v}.
```

这是有限递推，因为每枚指数至少 $`4\delta`$。上式不要求 $`l`$ 整除某个给定标签。由
$`\sum_{w_l\le z} w_l/l\le z+10/\ell`$，常数 $`1/(u-10/\ell)`$ 是其上解。按剩余可取枚数归纳即有 $`T(0)\le1/(u-10/\ell)`$。所以一个 $`u`$ 段对 (2) 的费用至多

```math
           2.02\,\frac{u}{u-10/\ell}\,\frac D\ell<2.021D/\ell .
```

十段相加再给第一批素数 $`1.01D/(4\ell)`$，得到 (2)。这避免了把每个可能路径的个数或 $`1/\delta`$ 直接乘入结果。

## 3　小端的真实标记乘子

在全奇方程 $`Py=pq c+2`$ 中写 $`A=pP/X,\ B=qy/X,\ C=c/X`$。对固定的 $`q`$ 和实际 $`B\in(.01,1]`$ 设

```math
 \Gamma_q(B)=\frac{4\ell}{\lambda^2}
       \sum_{\substack{p,P\\ q\nmid P}}
         a(p,P)\frac{AB}{(pq)^2}
              \mathbf1_{\{.01< AB/(pq/Q)^2\le1\}} .              \tag{3}
```

非零时 $`.009<pq/Q\le10`$，所以 $`3\delta<\log_X q<.25-3\delta`$。有

```math
                   0\le\Gamma_q(B)\le64,\qquad
                    {\rm Var}_{B}\Gamma_q<10^6                \tag{4}
```

其中 $`{\rm Var}_{B}`$ 指总变差。确实，令 $`r=pq/Q`$，固定 $`p`$ 后只须 $`A\le A_{\max}=\min(1,r^2/B)`$。当 $`A_{\max}\ge .01`$ 时
$`\sum_{P\ {\rm odd},\,A\le A_{\max}} A\le1.001 X A_{\max}^2/(4p)`$。代入后上界为

```math
       1.03\ell\sum_p \frac{a^*(p)}p
                         \min(r^2/B,B/r^2).
```

以 $`p_*=Q\sqrt B/q`$ 为分界，左右按二倍区间求和。每一侧的最后因子上界之和至多 $`4/3`$，(2) 给 $`1.03\cdot22\cdot8/3<64`$。对总变差，(3) 每项随 $`B`$ 是线性函数乘一个区间指示，故至多为线性系数的两倍。由 $`r>.009`$，抹去 $`A_{\max}^2`$ 后得到上界 $`2\cdot1.03\cdot22\cdot(4/3)/.009^2<10^6`$。

令 $`G(v)=\sum_{q\mid v}w_q\Gamma_q(v/X)`$。有 $`0\le G\le64`$。将各 $`\Gamma_q`$ 换成在公共实位网格上取左端或右端值的阶梯函数，网宽不超过 $`H^{-16}`$，记新的为 $`\widetilde G`$。由 (4)，固定 $`q`$ 的奇倍数在每格的质量至多 $`2 H^{-16}/q+4/X`$。乘各格振幅再相加，有

```math
                 M|G-\widetilde G|
                         \le10^6(2H^{-16}+4X^{-3/4})<H^{-14}.   \tag{5}
```

这一步允许 $`\Gamma_q`$ 依赖每个实际 $`q`$，不需要它在 $`\log_X q`$ 上连续。
