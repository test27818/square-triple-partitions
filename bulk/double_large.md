# 双大素数族的局部权和两个拆端的次数

取 $`K=\sqrt N,\ L=\log N`$，$`0<\delta<1/8`$，$`\mathcal T=[\delta,1/4-\delta]`$。在

```math
  P y=p q c+2,\qquad a=pP,\quad b=qy                            \tag{1}
```

中要求 $`P,y`$ 为素数，$`p,q,c`$ 是正整数，$`\log_N q\in\mathcal T`$。固定 $`0<\alpha<\beta\le1`$，三个标签 $`a,b,c`$ 都在 $`I_N=(\alpha N,\beta N]`$ 中。设 $`\lambda=\beta-\alpha,\ A=a/N,\ B=b/N,\ C=c/N`$。在 $`q\asymp U`$ 倍长块内，令

```math
        S=K/U,\quad M=KU,\quad Y=N/U,\qquad
        p\asymp S,\ P\asymp M,\ y\asymp Y.
```

常数可依赖固定区间。两素数都大于 $`K`$ 一个幂次，故 $`p,q,c`$ 及三个标签都为奇数。因 $`P,y`$ 分离且 $`P,y>pq`$，$`p,q>2`$，可直接由 (1) 检查 $`a,b,c`$ 互异，只有 $`c`$ 整除平方根 $`Py-1`$ 加减一所得的数。具体地，若 $`a\mid Py`$，则 $`p\mid y`$，与 $`p<y`$ 矛盾。类似地 $`b\nmid Py`$。又 $`(pqc,Py)\mid2`$，故 $`a,b\nmid pqc`$。若 $`a=b`$ 则 $`P\mid qy`$，但 $`P\ne y`$ 且 $`P>q`$。

用同一标记顺序的权

```math
    \frac{4\sqrt{ABC}}{\lambda^2}
    \frac{(\log P)(\log y)}{K L}\ W(p,q,c),                     \tag{2}
```

$`W`$ 见第一节。设 $`d_a,d_b`$ 分别表示该标签位置上的加权次数。以 $`\simeq`$ 表示在 $`I_N`$ 上的绝对误差均值先令 $`N\to\infty`$ 取上极限、再令 $`R\to\infty`$ 后为零。本稿证明

```math
 \begin{aligned}
 d_a(v)&\simeq \frac85\mathbf1_{v\ {\rm odd}}
       \sum_{\substack{P\mid v,\ P\ {\rm prime}\\
                       \log_N P\in1/2+\mathcal T}}\log_N P,\\
 d_b(v)&\simeq \frac85\mathbf1_{v\ {\rm odd}}
       \sum_{\substack{y\mid v,\ y\ {\rm prime}\\
                       \log_N y\in1-\mathcal T}}\log_N y .
 \end{aligned}                                                     \tag{3}
```

两个拆端的结论独立于大素数替换引理。本稿只给出整端 $`c`$ 所需的局部恒等式，不主张已在这里完成其全局计数。

## 1　局部模型

固定 $`R\ge3,\ D=2\prod_{3\le\ell\le R}\ell`$，$`\ell`$ 遍历素数。取

```math
 W(p,q,c)=\frac85\prod_{3\le\ell\le R} W_\ell(p,q,c),\qquad
 W_\ell(p,q,c)=
 \begin{cases}
  (\ell-1)/\ell,&\ell\mid p q c,\\
  (\ell-1)^2/(\ell(\ell-2)),&\ell\nmid p q c .
 \end{cases}                                                       \tag{4}
```

二进权延拓为常数 $`8/5`$，实际参数中 $`p,q,c`$ 都为奇数。

在任意奇素数 $`\ell`$ 处，固定 $`P,y`$ 之一为单位，由方程求另一个单位引入的局部因子是

```math
             \frac{\ell}{\ell-1}\mathbf1_{\ell\nmid p q c+2}.
```

同样，若固定 $`p,q,c`$，对 $`P,y`$ 两个独立单位计 $`P y\equiv p q c+2`$ 的概率并乘 $`\ell`$，所得仍是该因子。它乘 $`W_\ell`$ 后，任意固定 $`p,q,c`$ 中两个分量，对第三个分量均匀平均，结果为一。若固定分量中有非单位，则乘积恒为一；否则在 $`\ell`$ 个取值中，一个给一，一个给零，其余 $`\ell-2`$ 个给 $`(\ell-1)/(\ell-2)`$。这些密度只依赖模 $`\ell`$，在更高次幂上无需改变。

未调整的 $`\ell>R`$ 处，固定三者中一个 $`v_0`$，其余两个均匀平均，得到

```math
      \begin{cases}
       \ell/(\ell-1),& \ell\mid v_0,\\
       1+1/(\ell(\ell-1)),& \ell\nmid v_0 .
      \end{cases}                                                  \tag{5}
```

两种值均大于一，必须控制随 $`R`$ 增大的总误差。

二进处 $`P,y`$ 为奇数，局部因子 $`2\mathbf1_{p q c\ {\rm odd}}`$。乘 $`8/5`$ 再固定三者之一，对另两个平均，得到
$`\frac45\mathbf1_{v_0\ {\rm odd}}`$。
因此三端的奇类密度均为 $`4/5`$。这里只取 $`t=\log_N q`$ 位于 $`1/4`$ 以下的一半区间；若把互换 $`(p,P)\leftrightarrow(q,y)`$ 的另一半也分别加权，需作相应的重数校正。

## 2　拆端矩形计数

给定 $`q\asymp U`$，$`y\asymp Y`$ 素数，暂去掉 $`\log y`$ 和实变量权。在 $`p\in I_p\asymp S,\ P\in I_P\asymp M`$ 的公共矩形内，令

```math
 G_q(y)=\sum_{p,P}(\log P)\, W\!\left(p,q,\frac{Py-2}{p q}\right)
                   \mathbf1_{pq\mid Py-2},\qquad
 B_q=\int_{I_p\times I_P}\frac{dp\,dP}{p q}.                     \tag{6}
```

求和中的 $`P`$ 是素数，不整除时记零。以下结论同时允许

```math
               N^\delta\ll U\ll N^{1/2-\delta},                  \tag{7}
```

以便最终交换两个拆端使用。$`I_p,I_P`$ 可为尺度内任意子区间，但不随 $`q`$ 改动。存在 $`\mathcal E_R(q)\ge0`$，使

```math
 \left|G_q(y)-B_q\,\frac45\mathbf1_{q\ {\rm odd}}\right|
       \le B_q\mathcal E_R(q)+|E_q(y)|,\qquad
 \begin{cases}
 \dfrac1U\displaystyle\sum_{q\asymp U}\mathcal E_R(q)\ll1/R,\\[4pt]
 \dfrac1{U Y}\displaystyle\sum_{q\asymp U}
             \displaystyle\sum_{\substack{y\asymp Y\\y\ {\rm prime}}}
             (\log y)|E_q(y)|^2=o_{\delta,R}(K^2).
 \end{cases}                                                       \tag{8}
```

首项的隐常数独立于 $`R`$。第二项在固定 $`R`$ 下对尺度和上面矩形一致。若 $`q`$ 偶，则主项和实际计数都为零。

取 $`e(u)=\exp(2\pi i u)`$。对每个 $`h\bmod D`$，要求 $`c\equiv h`$ 等价于

```math
               y\equiv(2+p q h)\overline P\bmod Dp q .
```

$`P> D p q`$ 对充分大 $`N`$ 成立，横线表示乘法逆元。将指示函数对 $`y`$ 作傅里叶展开，合并相同既约频率。记 $`(j,d)=1`$ 的频率 $`j/d`$ 对应系数为

```math
 C_{d,j}(q)=\sum_{\substack{p,P\\d\mid Dp q}}
  \frac{\log P}{D p q}\sum_{h\bmod D}
     W(p,q,h)e\!\left(-\frac{j(2+p q h)\overline P}{d}\right).    \tag{9}
```

包含 $`d=1`$ 的常数项。用 $`H=L^{20}`$ 区分大小分母。

## 3　任意公共因子下的大分母

一般 $`q`$ 未必是素数。写

```math
                 g=(d,q),\qquad r=d/g.
```

则 $`g\mid q,\ r\mid Dp,\ r\ll_D S`$，$`d\mid q r`$。任意两个分母的最小公倍数至多 $`q r_1 r_2\ll_D U S^2=O_D(Y)`$。因此 [间距估计](../analytic/near-perfect.md) (11)（这里允许额外损失一个对数因子） 给出

```math
 \frac1Y\sum_{y\asymp Y}
 \left|\sum_{d>H}\sum_j^* C_{d,j}(q)e(jy/d)\right|^2
 \ll_D L\sum_{d>H}\sum_j^*|C_{d,j}(q)|^2.                           \tag{10}
```

星号表示分子按模分母取所有可逆类。这里左边先对所有整数 $`y`$ 求和，仅取素数 $`y`$ 并带回 $`\log y`$ 至多再损失 $`O(L)`$。

**求逆保持本原频率的平方和。** 令

```math
          \mathcal A(f)=\sum_{i\bmod f}^{*}
                  \left|\sum_{P\in I_P}(\log P)e(iP/f)\right|^2 .
```

当 $`P`$ 均与 $`f`$ 互素时，改用 $`\overline P`$ 给出完全相同的 $`\mathcal A(f)`$。展开后，内层拉马努金和
$`c_f(\overline P-\overline{P'})`$
恰等于 $`c_f(P-P')`$，因为相差乘一个单位。这对合数 $`f`$ 同样成立。

在 (9) 中固定 $`p,h`$，令 $`u=(2+p q h,d)`$，则 $`u\mid2D`$。约分到模 $`f=d/u`$，每个既约分子由至多 $`u`$ 个原分子产生。故对 $`j`$ 取平方和，内层素数和的贡献至多 $`u\mathcal A(d/u)`$。再用向量三角不等式和
$`\sum_{p\asymp S,\ r\mid Dp}1/(p q)\ll_D1/(q r)`$，得

```math
       \sum_j^*|C_{d,j}(q)|^2
          \ll_D\frac1{q^2 r^2}
             \sum_{\substack{u\mid 2D\\u\mid gr}}\mathcal A(gr/u).
                                                                    \tag{11}
```

特别地，右侧除外因子和整除关系外已不依赖 $`q`$。

对 $`q`$ 平均时，给定 $`g\mid q`$ 的频率 $`\ll 1/g`$。按 $`G\le g<2G`$ 用倍长区间分组。固定 $`r,u`$ 后，$`f=gr/u`$ 互异，所有出现的既约频率两两间距 $`\gg(Gr)^{-2}`$。用同一间距估计的对偶式和 $`\sum_{P\in I_P}(\log P)^2\ll ML`$，得

```math
 \sum_{\substack{g\asymp G\\u\mid gr}}\mathcal A(gr/u)
                   \ll L^2(M+G^2r^2)M .
```

由 $`M=KU,\ US=K`$，(11) 给出

```math
\begin{aligned}
 \frac1{U K^2}\sum_{q\asymp U}\sum_{d>H}\sum_j^*|C_{d,j}(q)|^2
 &\ll_D L^2\sum_{r\ll_D S}\frac1{r^2}
     \sum_{\substack{G\ll U,\ 2G r>H\\G\ {\rm dyadic}}}
                  \left(\frac1G+\frac{G r^2}{M}\right)\\
 &\ll_D L^2\left(\frac{\log(2H)}H+\frac1U\right).               \tag{12}
\end{aligned}
```

第一项用 $`\sum_G1/G\ll\min(1,r/H)`$，第二项用 $`\sum_G G\ll U`$。即使乘回 (10) 和素数支撑共损失的 $`O(L^2)`$，也仍为 $`o(1)`$。这一估计把 $`r`$ 大、公共因子 $`g`$ 大两种情形合并处理了。

## 4　素数取值上的小分母

固定 $`d\le H`$。把 (9) 中 $`h`$ 的平均从模 $`D`$ 提升到模 $`dD`$，此时可去掉条件 $`d\mid Dp q`$。确实，固定原来的 $`h\bmod D`$ 后，对它的 $`d`$ 个提升求相位平均，恰好产生这一整除条件。对自由整数 $`p`$ 按模 $`dD`$ 取平均，并用 [Siegel–Walfisz 定理](https://arxiv.org/pdf/2108.10878#page=3) 对 $`P`$ 按模 $`d`$ 的单位取平均。用分部求和处理 $`1/p`$，对任意固定 $`A_0>0`$ 得

```math
 \begin{aligned}
 C_{d,j}(q)&=B_q\,B_d(q)+O_{D,\delta,A_0}(K L^{-A_0}),\\
 B_d(q)&=\mathbb E_{p_0,h\bmod dD}
      W(p_0,q,h)\,\frac{c_d(2+p_0 q h)}{\varphi(d)} .
 \end{aligned}                                                      \tag{13}
```

此处 $`p_0,h`$ 在全环独立均匀。因 $`(j,d)=1`$，对单位 $`\overline P`$ 的平均与 $`j`$ 无关。所有剩余类数至多是 $`L`$ 的固定幂，素数定理的对数精度可任取，整数取整损失是 $`O_D(L^{O(1)}/S)`$ 的相对量级。取 $`A_0>50`$ 后，至多 $`H^2`$ 个频率的总误差为 $`o_{\delta,D}(K)`$。

这里 $`y\asymp Y`$ 也只取素数，故 $`y>H`$，且

```math
                 \sum_{j\bmod d}^*e(jy/d)=\mu(d).
```

因此小频率的主项为 $`B_q\sum_{d\le H}\mu(d)B_d(q)`$。只需考察无平方因子的 $`d`$。

对每个素数 $`\ell`$，置

```math
 u_\ell=\mathbb E_{p_0,h\bmod\ell} W_\ell(p_0,q,h),\qquad
 v_\ell=\mathbb E_{p_0,h\bmod\ell}
       W_\ell(p_0,q,h)\frac{c_\ell(2+p_0 q h)}{\ell-1},
```

其中 $`W_2=8/5,\ W_\ell=1`$ 若 $`\ell>R`$。由中国剩余定理及拉马努金和的乘法性，

```math
                B_d(q)=\prod_{\ell\mid d}v_\ell
                              \prod_{\ell\mid D,\ \ell\nmid d}u_\ell .
```

对 $`d\mid D`$ 的全部项求带 $`\mu`$ 的和，得 $`\prod_{\ell\mid D}(u_\ell-v_\ell)`$。由于

```math
        1-\frac{c_\ell(t)}{\ell-1}
                          =\frac{\ell}{\ell-1}\mathbf1_{\ell\nmid t},
```

第一节的局部计算表明该乘积恰为 $`\frac45\mathbf1_{q\ {\rm odd}}`$。当 $`N`$ 足够大时 $`H>D`$，因而所有这些项均已保留。

对奇素数 $`\ell\le R`$，有 $`0\le u_\ell\le1`$，$`v_\ell=u_\ell-1`$。前者在 $`\ell\mid q`$ 时直接得出，否则由

```math
          u_\ell=\frac{\ell-1}{\ell}
            \left(1+\frac{(\ell-1)^2}{\ell^2(\ell-2)}\right)\le1
```

得出。所以 $`\prod_{\ell\mid D}(|u_\ell|+|v_\ell|)`$ 有绝对常数上界。对 $`\ell>R`$，由 (5) 得

```math
 |v_\ell|=
  \begin{cases}
   1/(\ell-1),&\ell\mid q,\\
   1/(\ell(\ell-1)),&\ell\nmid q.
  \end{cases}
```

于是所有含 $`>R`$ 素因子的 $`d`$ 的贡献绝对值之和至多

```math
 \mathcal E_R(q)=4\left[
       \prod_{\ell>R}(1+1/(\ell(\ell-1)))
       \prod_{\substack{\ell>R\\\ell\mid q}}(1+1/(\ell-1))-1\right].
```

第一个乘积为 $`1+O(1/R)`$。把第二个乘积减一后展开，在 $`q\asymp U`$ 上平均，非空的各项由

```math
 \sum_{\substack{d>1\\\ell\mid d\ \Rightarrow\ \ell>R}}
                       \frac{\mu^2(d)}{d\varphi(d)}=O(1/R)
```

的常数倍控制。结合 (12)、(13)，这就证明了 (8)。

## 5　两个拆端及归一化

先固定 $`b=q y`$ 和该素因子 $`y`$。在 (6) 上恢复 (2) 的实变量权、$`(\log y)/(K L)`$。令 $`r_0=p q/K`$，则 $`AB=r_0^2 C+O(N^{-3/2})`$，且在极限关系下

```math
       \frac{dp\,dP}{Kp q}=\frac{dr_0\,dA}{r_0^2}
                           =\frac{dA\,dC}{2\sqrt{ABC}}
```

取绝对雅可比。乘 $`4\sqrt{ABC}/\lambda^2`$ 后对 $`A,C`$ 积分给出系数 2。由 (8) 得主项
$`(8/5)\mathbf1_{b\ {\rm odd}}\log_N y`$。固定 $`b`$ 后 $`\log_N y=1-\log_N q+O(1/L)`$，故可把 $`\log_N q\in\mathcal T`$ 改用 $`\log_N y\in1-\mathcal T`$，区间边界另算。

固定 $`a=pP`$ 和该素因子 $`P`$ 时，交换 $`(p,P)\leftrightarrow(q,y)`$，取新区间尺度 $`U'=S,\ S'=U,\ M'=Y,\ Y'=M`$，仍满足 (7)。局部权在 $`p,q`$ 交换下不变，故同一证明给出 $`(8/5)\mathbf1_{a\ {\rm odd}}\log_N P`$。改变分块方向时，用 $`\log_N p=1/2-\log_N q+O(1/L)`$，先将 $`\mathcal T`$ 改为 $`\log_N p\in1/2-\mathcal T`$，再把它换成 $`\log_N P\in1/2+\mathcal T`$。

为说明误差的累加，在每个固定 $`U`$ 的倍长块内将 $`q,y,p,P`$ 各自除以其尺度后作公共网格。切分与标签的上下界处理可用 [近满覆盖稿第 5 节](../analytic/near-perfect.md) 的矩形夹逼。具体地，固定 $`q,y`$ 时，决定 $`A,C`$ 的两个函数对 $`P/M`$ 的斜率都在正的紧区间内，故贴近端点的网格体积为 $`O(\xi)`$，$`\xi`$ 是归一化网格宽。对固定网格，(8) 中的均方余项经柯西及素数定理给出 $`o_{\delta,R,\xi}(N/L)`$ 的每块总度误差，因为 $`UY=N`$。第一项 $`\mathcal E_R(q)`$ 与 $`p,P`$ 的非负积分主量相乘，每块在合并各格后至多 $`O(N/(RL))`$，常数不随网格细分增大。每个指数端点的 $`O(1/L)`$ 邻域只占有界个倍长块，按同一估计得总度 $`O_{\delta,R}(N/L)+o_{\delta,R}(N)`$。先令 $`N\to\infty`$，再令 $`\xi\downarrow0`$，最后令 $`R\to\infty`$，即得 (3)。

相同论证可把 $`4\sqrt{ABC}/\lambda^2`$ 乘以固定连续函数，也可把指数区间改成上述半段内的有限个固定子区间。重要的是平均前始终让素数序列所在的矩形只依赖公共尺度，使 (11) 右边能在不同的 $`q`$ 上共用。
