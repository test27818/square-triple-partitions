# 用绝对值和有界凸函数降低截断代价

这是 [定量检验](quantitative_dual.md) 的另一组参数。仍用原稿中的 $`I,\lambda,n,K,L`$、三类边权、各个位置及概率记号。目标仍是该稿 (1)。本版把方差比较改为条件符号测试，使高截断时要求的均值余量从截断高度的负 $`5/3`$ 次幂改善为负 $`1/3`$ 次幂。常数代价较大，可取两版中较好者。第 7 节还给出进一步优化的参数。

## 1. 参数

给定 $`0<\varepsilon\le1`$，置

```math
  r=\frac{\varepsilon}{10^6},\quad
  \Gamma=\frac{\varepsilon}{2\cdot10^{10}},\quad b=\Gamma/4,\quad
  \Delta=(\Gamma/48)^{4/3},\quad
  \eta=\Delta/4096,\qquad
  H=R=\left\lceil10^4/\eta\right\rceil .                           \tag{1}
```

$`D`$ 仍取满足 $`(3+\log D)/D\le\Gamma/8`$ 的最小正整数二次幂，$`a=\min(\eta,\Gamma/(224D))`$，$`\xi=b\alpha\lambda/100`$。整端在本稿记为 $`c`$，避免与控制参数 $`H`$ 混用。取

```math
        U=[r,1/4-r],\qquad t=|U|,\qquad U_*=[.244,.249],\qquad
                     B_*=[.25001,.49999].
```

$`t>.249,\ \Delta\le\Gamma/10^4`$。令 $`\mathcal B`$ 是标签中含一枚对数指数落入 $`B_*`$ 的素因子的集合。记 $`\mathcal S_*`$ 为双小素族中只用 $`\log_X q\in U_*`$ 的部分，按 $`|U_*|n/2`$ 归一。故在非负函数上 $`\mathcal S_*\le 50\mathcal S`$。

本稿仍采用 显式接入稿（另稿 `tensor/explicit_bridge.md`） 的门槛，使用 (1) 的新 $`H=R`$。实际用到的误差与 [定量稿第 2 节](quantitative_dual.md) 相同，去掉原来的中段命中要求 (5)，改为本稿第 3 节的有限检验。单端误差放宽到 $`128\eta=\Delta/32`$，如显式接入稿第 1 节。新参数有 $`D\le H,\ 1/a\le H^2,\ 1/\xi\le H`$，可由 $`G_*=1/\Gamma,\ D\le64G_*\log(32G_*)`$ 直接核对。若要免去这几项比较，直接取

```math
 H=R=\left\lceil\max(10^6,10^4/\eta,D,\sqrt{224D/\Gamma},
                                           1/\xi,1/r)\right\rceil
```

亦可。

## 2. 只需一阶矩

设 $`|F|\le1`$，满足定量稿 (1) 左侧。记 $`\mu=M(F), a_j=M_j(F)`$。沿用定量稿 (13)、(15) 的一阶部分与 (16)，有

```math
 |\mu|,\ |M_u(F)|\le4\Delta,\quad
 |a_0+a_2|,\ |a_1+a_3|\le6\Delta,\quad
      \mathcal P_{uv}|s|,\ \mathcal P'|s|\le\Delta .
```

这里和以下公式都使用同一 $`F`$。定量稿 (16) 与 (10) 对任一 $`|G(p,P)|\le1`$ 给出

```math
   |\mathcal S[F(c)G(p,P)]-\mu M_1(G)|
               \le b+4\sum_{1<d\le D}B_d+16Da\le\Gamma .           \tag{2}
```

因为 $`\sum B_d\le6\Delta^{3/4}=\Gamma/8`$。不再要求定量稿 (17) 的二阶结论。双大素给 $`a_2+a_3\le5\Delta`$，所以

```math
        -17\Delta\le a_0+a_1\le2\Gamma,\qquad
         \mathcal S|s|\le2\eta+17\Delta+4\Delta+\Gamma+2b
                                      \le2\Gamma .                 \tag{3}
```

### 2.1 用标记条件下的符号测试替代平方

取定量稿的实格。对每个中等素数 $`p`$、每个格 $`C`$，令 $`h_{p,C}`$ 为所有奇数 $`pP\in XC`$ 上 $`F(pP)`$ 的平均。把
$`\operatorname{sgn}(F(pP)-h_{p,C})`$
减去同样位置上的平均得到 $`G(p,P)`$，令 $`\operatorname{sgn}(0)=0`$。此时 $`|G|\le2,\ M_1(G)=0`$，并且

```math
            M_1(GF)=M_1(|F-h_{p,C}|).
```

对边和乘 $`G`$，用 (2)、(3) 及定量稿 (11) 第一行，得

```math
         M_1(|F-h_{p,C}|)\le4\Gamma+2\Gamma+4b\le7\Gamma .
```

取 $`w_p=(\log_Xp)/p,\ W_*=\sum_{\log_Xp\in E_1}w_p\ge.22`$，令 $`\bar h_C=W_*^{-1}\sum w_p h_{p,C}`$。每格满足

```math
 \sum_p w_p |h_{p,C}-\bar h_C|
       \le W_*^{-1}\sum_{p,p'} w_p w_{p'} |h_{p,C}-h_{p',C}|.
```

在右侧仍以同一批同时被 $`p,p'`$ 整除的真实标签作中介，用一次三角不等式，不需平方。由单、双标记计数的 $`1\pm.05`$ 界以及
$`\sum_{p\mid x}\log_Xp\le1`$，得

```math
 M_1(|h_{p,C}-\bar h_C|)
        \le\frac{2\cdot1.05}{.95 W_*}\, M_1(|F-h_{p,C}|).
```

于是 $`M_1(|F-\bar h_C|)\le78\Gamma`$。若 $`h_C`$ 为 $`M_1`$ 下 $`F`$ 给定实格的平均，则
$`M_1(|F-h_C|)\le2M_1(|F-\bar h_C|)\le156\Gamma`$。

最后在双小素边和上乘 $`\operatorname{sgn}(h_C-a_1)`$。按实格取条件均值，利用 (2)、(3) 及定量稿 (11) 第二行，

```math
 M_1(|h_C-a_1|)\le
       2\Gamma+\Gamma+2b+|a_0+a_1|+|\mu|\le6\Gamma.
```

因此

```math
                     M_1(|F-a_1|)\le180\Gamma.                    \tag{4}
```

## 3. 让三名成员同时落在中间素数带

下面只在双小素上限制 $`\log_X q\in U_*`$。这是 [双小素奇数稿](../../absorb/odd_kernel.md) §3 的重叠思路。这里稍微加宽了极小标记区间，给出明确数值余量，并把实位置改为 $`I=(X/100,X]`$。

### 3.1 整端的局部密度

令

```math
      R_D(x)=\prod_{3\le\ell\le D}
                       \left(1-\chi_\ell(x)/\ell\right),
```

乘积及下文素数求和均只取素数。对 $`F_0`$ 为任意模长至多一的测试，两种双小素平均都满足

```math
   |\mathcal S[F_0(c)]-M(F_0 R_D)|\le\Gamma,\qquad
   |\mathcal S_*[F_0(c)]-M(F_0 R_D)|\le\Gamma .                    \tag{5}
```

另有 $`\mathcal S_*`$ 的两个拆端平均对比其真实标记均值的误差不超过 $`b`$，两种标记区间分别为 $`1/2-U_*,U_*`$。

为证这些结论，对 $`U,U_*`$ 分别用 [普通与双小素模量稿](explicit_small.md) 的第 3、4 节。对窄区间而言，归一化因子 $`1/|U_*|=200`$，原先使用 $`1/t`$ 的每项被放大至多 50 倍。第 3 节的 $`H^{-100}`$ 及第 4.1 节的 $`H^{-12}`$ 均有余量。第 4.2 节中 $`M_1(\mathbf1_{d\mid x})`$ 或窄带的对应式都可以换成 $`1/d`$，每项误差至多 $`10^5 X^{-1/2}`$。对 $`D<d\le H^{3200}`$ 的尾部，按该稿的 $`2(2+\log D)/D`$ 界不变，因为已按**实际的标记总量**归一。这里如该稿使用控制参数 $`H^2`$，其中分母上界恰为 $`H^{3200}`$。由 (2) 的长度门槛，所有固定幂次代价均在严格余量 $`2/D`$ 内。故两种平均都可在误差 $`b`$ 内换成

```math
                 \sum_{d\le D}\frac{\mu_{\rm Mob}(d)}{d}
                                        M(F_0\chi_d).
```

这正是展开 $`R_D`$ 后的头部。余项按完整周期有绝对均值至多
$`\sum_{d>D}\tau(d)/d^2\le2(2+\log D)/D`$。
这里 $`\prod_{\ell\le D}\ell\le e^{4D}`$；若按单个 $`d`$ 取整，$`M|\chi_d|`$ 的加性误差至多 $`3d/X`$，累积至多 $`3\cdot2^D/X`$。故 (5) 成立。另有

```math
            0\le R_D(x)\le \exp\left(\sum_{j\ge1}
                                   \frac1{2j(2j+1)}\right)
                         =e/2<1.36.                              \tag{6}
```

### 3.2 两个明确的下界

记 $`u=.25001,\ v=.49999,\ A=\log(v/u)`$。中段 $`\mathcal B`$ 的定义要求标签含有至少一个对数指数在 $`[u,v]`$ 的素因子。我们证明

```math
       \mathcal S_*(\mathbf1_{\mathcal B}(c))>.4668,\qquad
       \mathcal S_*(\mathbf1_{\mathcal B}(J))>.5395.                \tag{7}
```

**整端。** 在 $`M(R_D\mathbf1_{\mathcal B})`$ 中作三阶容斥。因为 $`4u>1`$，没有更高阶。对每个所选素数组合，其积记为 $`m`$，只计 $`m\le X`$。所有这些素数都超过 $`D`$。$`R_D`$ 在奇数中的完整周期均值为一，奇数倍数 $`m n`$ 仍遍历同一模类。由 (6)，

```math
        |M(R_D\mathbf1_{m\mid x})-1/m|\le10 e^{4D}/X .
```

每一阶有序组合数至多 $`16X/L`$。固定最后一个素数以外的全部素数，若其积为 $`a'`$，最后一项至多有 $`4X/(u L a')`$ 个选择。先前各项的倒数和均小于一，故所述上界成立。

由普通模量稿第 1 节的分部求和，素数倒数测度在 $`[u,v]`$ 的任意子段上与 $`ds/s`$ 的差小于 $`50/L`$。在至多三变量的 $`\sum s_i\le1`$ 区域内，每个切片仍为区间，逐坐标替换的误差至多 $`150/L`$。重复素数的倒数权合计至多 $`6X^{-u}`$。因此容斥的三项合计误差小于 $`10^{-5}`$，因为
$`500e^{4D}/L+500/L+6X^{-u}<10^{-5}`$
由显式接入稿 (2) 直接给出。得到

```math
 M(R_D\mathbf1_{\mathcal B})
 \ge A-\frac{A^2}2+
 \frac{(1-3u)^3}{36(u+(1-3u)/4)^3}-10^{-5}>.4670.
```

第三项下界来自单纯形 $`s_i\ge u,\ \sum_{i=1}^3s_i\le1`$ 的体积及其质心。上面 $`s_i\le v`$ 自动成立，因 $`1-2u<v`$。函数 $`1/(s_1s_2s_3)`$ 对数凸，故可直接用质心处的值。用 (5) 即得 (7) 第一式。

**小素拆端。** 给定标记 $`q`$，$`J=qy`$，$`y`$ 在 $`(X/(100q),X/q]`$ 中取奇数。其尺度指数在 $`[.751,.756]`$。$`q`$ 在中段之外。下界只用容斥前两项。按同样的取整、分部求和及切片估计，第一项为 $`A`$，第二项主量上界为

```math
 \frac12\int_{1/4}^{1/2}\log\frac{.756-t'}{.25}\,\frac{dt'}{t'}
     \le \frac12\int_0^1
       \left(\log2-\sum_{j=1}^4\frac{w^j}{j\,2^j}
                                 +\frac{.024}{2-w}\right)\frac{dw}{1+w}
     <.15321 .
```

这里 $`w=4t'-1`$，并使用 $`\log(2.024-w)\le\log(2-w)+.024/(2-w)`$。最后一项的积分贡献为 $`.008\log2`$，其余可按
$`J_0=\log2,\ J_j=1/j-J_{j-1}`$ 计算，其中 $`J_j=\int_0^1w^j/(1+w)\,dw`$。误差预算仍小于 $`10^{-5}`$，取整时把 $`X`$ 换为 $`X/q`$，每个所选素数仍有 $`\log p\ge u L`$。因 $`A>.69308`$，给定任何 $`q`$ 的条件占比均超过 $`.5398`$，按标记权平均、再付 $`b`$ 得第二式。

### 3.3 共同的常数很小

因为 $`1/2-U_*\subset [u,v]`$，$`\mathcal S_*`$ 中的 $`V`$ 全部属于 $`\mathcal B`$。这里用的是实际 $`p`$ 的指数，和 $`1/2-\log_X q`$ 的差小于 $`6/L`$，而两处端点都有固定余量。由 (7) 和 $`\mathcal S_*(1)\le1+b`$，三名成员同时在 $`\mathcal B`$ 的质量至少 $`.005`$。

由 (4) 及 $`t+a\le.25<u`$，

```math
            M(\mathbf1_{\mathcal B}|F-a_1|)\le180\Gamma .
```

所以在 $`\mathcal S_*`$ 下，限制三端都在 $`\mathcal B`$，下列每一项的平均都有上界。

```math
\begin{array}{c|c|c}
 \text{测试}&\text{可用上界}&\text{放大后的上界}\\\hline
 |s|&50\cdot2\Gamma&100\Gamma\\
 |F(V)-a_1|&50(180\Gamma+2b)&9050\Gamma\\
 |F(J)-a_1|&50(180\Gamma/(t-a)+2b)&36200\Gamma\\
 |F(c)-a_1|&50(1.36\cdot180\Gamma+2\Gamma)&12400\Gamma
\end{array}
```

这里把 $`\mathcal S_*`$ 放大到 $`50\mathcal S`$ 后，对 $`J`$ 用 $`Z_0\le1`$，对 $`c`$ 用 (5)、(6)。利用三角不等式，$`3\cdot.005|a_1|`$ 至多为四项上界之和，故

```math
             |a_1|\le 4\cdot10^6\Gamma,\qquad
                M_1(|F|)\le 4.1\cdot10^6\Gamma.                  \tag{8}
```

## 4. 从一个中段推到全部奇数，避免转成二次矩

写 $`M=M_O,\ T=M(|F|),\ w_j=M_j(|F|)`$。在 $`\mathcal S`$ 上，用三角不等式和 (5)、(6)、(3)，

```math
                    w_0\le1.36 T+w_1+5\Gamma .
```

在 $`\mathcal P_{OO}`$ 上，以 $`\operatorname{sgn}(F(V))`$ 乘边和。由 [定量稿 (8)](quantitative_dual.md)，整端的混合项绝对值至多 $`|\mu|+a`$。由此
$`w_2\le w_0+6\Delta`$。
在 $`\mathcal P'`$ 上直接用三角不等式得
$`w_3\le T+w_1+2\Delta`$。
所以

```math
 \begin{split}
 T&\le 8r+4a+(t+a)\sum_{j=0}^3 w_j\\
  &\le 8r+4a+\tfrac14(3.72 T+4w_1+10\Gamma+8\Delta).
 \end{split}
```

系数之所以小于一，来自 $`e/2<1.36<1.5`$ 的逐点欧拉乘积上界。由 (8) 可取

```math
                        T\le115r+6\cdot10^7\Gamma.                \tag{9}
```

## 5. 有界凸函数将绝对值从奇数传给偶数

取 $`S=\max_u M_u(|F|)`$。若 $`S=0`$ 无事可证。否则用凸偶函数

```math
  \psi(z)=
   \begin{cases}
          z^2/(20S),& |z|\le 10S,\\
          |z|-5S,&|z|>10S .
   \end{cases}
```

它的导数绝对值至多一，且 $`0\le\psi(z)\le|z|`$。对任意 $`z,y`$，

```math
 \psi(y+z)-\psi(y)-\psi'(y)z
  \ \ge\ \frac{|z|}{40}\mathbf1_{|z|\ge S/2}\mathbf1_{|y|\le9S}.
                                                                    \tag{10}
```

确实右端非零时，从 $`y`$ 沿 $`z`$ 的方向走前 $`S/2`$ 长度，二阶导数恒为 $`1/(10S)`$。积分余项至少为
$`\int_0^{S/2}(|z|-w)\,dw/(10S)\ge |z|/40`$。
其他位置用凸性。

取达到 $`S`$ 的 $`u`$，比较 $`\mathcal P_{u B_2}`$ 与 $`\mathcal P_{O B_2}`$。两者的 $`V`$ 边缘同为 $`M_{B_2,2}`$ 到误差 $`a_{\rm end}`$，$`J`$ 边缘同为 $`M_{D_2,0}`$ 到同样误差。对第一份取 $`z=F(c),y=F(V)`$。$`M_u(|F|\mathbf1_{|F|\ge S/2})\ge S/2`$，并且

```math
       M_{B_2,2}(\mathbf1_{|F|>9S})
                    \le \frac1{9(t-a)}<1/2 .
```

由整端与 $`V`$ 两端的双线性估计，(10) 右侧平均至少为 $`(S/4-a)/40`$。左侧的线性项绝对值至多 $`4\Delta+a`$。其余两项分别用 $`\psi(F(J))`$ 与 $`\psi(F(V))`$ 代替，代价至多 $`\Delta`$，因为 $`\psi`$ 偶且 Lipschitz 常数为一。再把这两个边缘转到第二份测度，代价至多 $`4a_{\rm end}`$。第二份测度下，

```math
 |\psi(F(J))-\psi(F(V))|\le |F(c)|+|s|,
```

故均值至多 $`T+a_{\rm end}+\Delta`$。合计

```math
          (S/4-a)/40\le T+6\Delta+a+5a_{\rm end},
              \qquad S\le160T+1200\Delta .
```

由 (1)、(9)，

```math
 n^{-1}\sum_I|F|\le S
       \le18400r+9.6\cdot10^9\Gamma+1200\Delta
       < .50\,\varepsilon .
```

这证明了定量稿 (1)，并有近一倍余量。没有用 $`F`$ 的连续性；(10) 的右侧是两个单变量的有界测试的乘积，左侧用到的是两个单端和一个双线性测试。

## 6. 可直接代入的改进

这一版取

```math
             \eta=\frac1{4096}
                    \left(\frac{\varepsilon}{9.6\cdot10^{11}}\right)^{4/3}
                   >2.5\cdot10^{-20}\varepsilon^{4/3}.            \tag{11}
```

与原版 $`3\cdot10^{-15}\varepsilon^{8/3}`$ 取较大的容差，使用相应的整套参数。设截断后的平均绝对值至少 $`m_0`$，截断区间为 $`[-2T_0,T_0]`$，取 $`\varepsilon=m_0/(2T_0)`$。原尺度下可容许的均值损失至少为

```math
                   2.5\cdot10^{-20} m_0^{4/3}(2T_0)^{-1/3}.
```

若上游给出 $`C T_0^{-p}+u`$ 且 $`p>1/3`$，只需

```math
 T_0\ge\max\!\left(1,m_0/2,
        (2^{4/3}C/(2.5\cdot10^{-20}m_0^{4/3}))^{1/(p-1/3)}\right)
```

并令 $`u`$ 至多占上面可容许均值损失的一半。这些常数没有改变 显式接入稿（另稿 `tensor/explicit_bridge.md`） 中行列式的输入形式。

## 7. 可选的高阶估计

若希望继续降低截断的幂次，可任选整数 $`j\ge5`$，置

```math
 \begin{aligned}
  A_j&=2^j+2(3/2)^j-3,\\
  C_j&=\exp\left(\min\left\{ A_j/4,\
               \tfrac\pi2\sqrt{A_j}-\log A_j+\log4-2\right\}\right),\\
  B_j&=(6C_j)^{1/j},\\
  \Delta_j&=\min\left\{\frac{\Gamma}{10^4},
                       \left(\frac{\Gamma}{8B_j}\right)^{j/(j-1)}
                \right\},\qquad \eta_j=\Delta_j/4096 .
 \end{aligned}
```

可以用 $`\Delta_j,\eta_j`$ 代替 (1) 中的 $`\Delta,\eta`$，并取

```math
 H=R=\left\lceil\max\left\{10^6,10^4/\eta_j,D,
                      \sqrt{224D/\Gamma},1/\xi,1/r,j\right\}\right\rceil . \tag{12}
```

选择 $`j`$ 在确定带数之前进行。要改的只有 (2) 中的 Hölder 估计。我们证明

```math
                           \mathcal P(\mathcal K^j)\le 2C_j .       \tag{13}
```

由此 $`\sum B_d\le(6C_j)^{1/j}\Delta_j^{1-1/j}\le\Gamma/8`$，其余步骤完全一样。

### 7.1 逐素上界

记 $`K_0=\prod_{\ell\le D,\ \ell\mid V,\ \ell>2}(1+|\chi_\ell(c)|)`$。则 $`\mathcal K\le K_0`$。令

```math
 \Xi(V)=\prod_{\ell\le D,\ \ell\mid V,\ \ell>2}
      \left(\frac{2^j}{\ell}+\left(1-\frac1\ell\right)
                      \left(1+\frac1{\ell-1}\right)^j\right).
```

在模 $`D'=4\prod_{3\le\ell\le R}\ell`$ 的完整周期上，固定奇数 $`V`$ 与两个单位 $`q,P`$，主族全奇权 $`W K_0^j`$ 关于 $`c`$ 的均值恰为 $`(3/4)\Xi(V)`$。二进处只保留 $`c`$ 奇，权 $`3/2`$；若 $`\ell\mid V`$ 则奇素权等于一，若 $`\ell\nmid V`$ 则对 $`c`$ 平均就是一。注意这里不逐项使用 $`D^j`$ 次带 $`H^{-6}`$ 误差的抽象检验。

$`\Xi`$ 在奇数上的周期均值至多 $`\prod_{\ell>2}(1+A_j/\ell^2)`$。这是因为每个素数的增量乘 $`\ell^2`$ 后为

```math
   2^j-1+(\ell-1)\left((1+1/(\ell-1))^j-1\right)\le A_j .
```

一方面乘积至多 $`e^{A_j/4}`$。另一方面，
$`f(v)=\log(1+A_j/v^2)`$ 在 $`v>0`$ 凸，所以全部大于一的奇数处的 $`f`$ 之和至多 $`\frac12\int_2^\infty f(v)\,dv`$。在 $`(0,\infty)`$ 分部积分得积分为 $`\pi\sqrt{A_j}`$。去掉 $`(0,2)`$ 时至少扣除
$`\int_0^2(\log A_j-2\log v)\,dv=2\log A_j-4\log2+4`$。
这给出 $`C_j`$ 的第二个上界。

### 7.2 从周期均值回到真实边

记 $`B_0=\exp(H^2)`$。由 $`D,j\le H`$ 有 $`K_0^j,\Xi(V)\le 2^{Dj}\le B_0`$，且 $`D'\le B_0`$。固定 $`V=pP`$ 和 $`q`$，$`P`$ 是大素数标记。此时 $`p\asymp K/q\ge .005 X^{1/4}`$，$`P\ge X^{1/2+r}/200,\ P>pq`$。在任一有解的项上，
$`c\equiv-2\overline{pq}\bmod P`$。沿此级数，$`c`$ 模 $`D'`$ 依次遍历完整周期。实际 $`c`$ 位于两个实区间之交，实权为单调有界函数。故以 $`(3/4)\Xi(V)\,dc/P`$ 替换该离散加权和，每个 $`q`$ 的绝对误差至多 $`100B_0^4`$。对 $`q`$ 带对数求和并除以 $`K`$，其代价至多 $`10^4B_0^4/p<B_0^{-100}`$。若 $`V`$ 偶，实际项为零。

固定 $`c`$ 后在 $`q\in[.005K/p,20K/p]`$ 上对带对数素数和换成区间积分，可用 [显式标记稿 §2](../analytic/explicit_marks.md) 的普通素数估计。实权仍单调，实际区间截取只改变端点。分部求和的误差乘上 $`\Xi(V)`$ 及 $`X/(KP)`$ 后至多 $`10^8 H B_0/\log X<B_0^{-100}`$，用到了 $`X/(pP)\le100`$。没有向素数剩余类索要高阶矩。

对 $`B=J/X=q(pqc+2)/(PX)`$ 有精确关系

```math
       \frac{4\sqrt{(V/X) B (c/X)}}{\lambda^2 K P}
                    \frac{dq}{dB}
       =\frac2{\lambda^2 X}
                      \frac{\sqrt{VJc}}{pqc+1}\le\frac2{\lambda^2 X}.
```

所以对 $`c,B`$ 积分给上界 $`2`$。每个奇数 $`V`$ 的总贡献在全奇格归一化以前、计入标记对数后，至多

```math
              ((3/2)\Xi(V)+2B_0^{-100})\log_X P .
```

大素数 $`P`$ 在 $`V`$ 中唯一；若不存在就没有贡献。实际 $`\log_X P`$ 离 $`1/2+U`$ 至多 $`10/L`$。在这个略扩的范围内，固定 $`P`$ 后 $`p`$ 在长度 $`\lambda X/P`$ 的区间上取奇数，且 $`\Xi(pP)=\Xi(p)`$。按奇数完整周期计数，总和至多
$`(\lambda X/(2P))C_j+4B_0^2`$。扩展段内 $`\sum(\log_XP)/P\le t+40/L`$，且 $`P\le e^{10}X^{3/4}`$。全部取整损失除以 $`n`$ 后小于 $`B_0^{-50}`$。最后除以 $`2t m_{OO}n=(3/4)tn`$，即得 (13)。

因此可以按给定 $`\varepsilon`$ 比较原二次矩版、本稿 (1) 和任意有限个 $`j`$ 的 (12)，取最小的 $`H`$。若只关心量级，令 $`j=\max(5,\lfloor\log_2\log(1/\Gamma)\rfloor)`$ 就有

```math
                \eta_j=\varepsilon^{1+o(1)},\qquad
                H=\varepsilon^{-1-o(1)}
                  \qquad(\varepsilon\downarrow0).
```

这改善的是从有界对偶测试到解析参数的代价，未把带标记二次矩本身的起点改成单指数。
