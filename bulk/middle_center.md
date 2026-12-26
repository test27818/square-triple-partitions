# 中间指数的拆端与整端之间的小集估计

## 1　范围和结论

令 $`K=\sqrt N,\ L=\log N`$，取

```math
 N^\delta\ll U\ll N^{1/4-\delta},\qquad
 S=K/U,\quad M=K U,\quad Y=N/U .
```

各变量在相应尺度的固定比例区间内，

```math
      p\asymp S,\quad P\asymp M,\quad q\asymp U,\quad
      y\asymp Y,\quad c\asymp N,\qquad Py=p q c+2.                 \tag{1}
```

本节字母的大小写不表示素性。在 $`p,P`$ 两个位置中任选一个标记为素数，在 $`q,y`$ 中也任选一个标记为素数。标记位置有权 $`(\log z)\mathbf1_{z\ {\rm prime}}`$，其余位置权一，记为 $`w_z`$。因此 $`a=pP`$ 的标记指数在 $`(1/4,3/4)`$，另外一个拆端 $`b=qy`$ 的标记指数在这个范围之外。下面同时覆盖四种选法。

设

```math
       T(F,G)=\frac1{N K}\sum_{Py=p q c+2}
          w_p w_P w_q w_y F(p,P)G(c),                            \tag{2}
```

$`F,G`$ 的范数分别按 $`\mu(p,P)=w_p w_P/N`$、$`\nu(c)=1/N`$ 计算。两测度总质量均有界。若 $`E,B`$ 为两个集合，令 $`\sigma=\mu(E),\ \theta=\nu(B)`$。

**定理。** 对所有 $`E,B`$ 有一致上界

```math
        T(\mathbf1_E,\mathbf1_B)
             \ll_\delta \sqrt{\sigma\theta}
            \big((\sigma\theta)^{1/28}+N^{-\delta/25}\big).       \tag{3}
```

隐常数可依赖固定比例的范围。乘任意额外有界权仍可用其上确界乘右侧。无需移位素数的替换定理。

特别要注意不同坐标的自然密度。若 $`E`$ 是 $`a=pP`$ 落入大小 $`s`$ 的真实集合，$`\sigma\ll_\delta sL/N`$，而 $`B`$ 的 $`\theta`$ 为 $`|B|/N`$。故对整端集合 $`|B|/N`$ 足够小的情形，即使拆端集合在个别块内的占比不小也能利用 (3)。第 6 节说明如何在所有尺度相加。

以下只证非负上界，可以放宽 $`y`$ 区间到由 $`p,P,q,c`$ 决定的完整固定比例范围。令

```math
 h(n)=\prod_{\ell\mid2n}(1-1/\ell)^{-1},\qquad
 H=N^{\delta/4},\quad Z=N^{\delta/100}.
```

$`\ell`$ 遍历素数。将证明，对 $`1\le J\le H`$，

```math
 \begin{split}
 |T(F,G)|\ll_\delta{}&
 J^2\|h(pP) F\|_1\|G\|_1+
 J^{-1/3}\|h(pP)F\|_2\|G\|_2\\
 &+N^{-\delta/15}\|F\|_2\|G\|_2 .                               \tag{4}
 \end{split}
```

可以先把测试换成其绝对值。$`h(n)\ll L`$ 是逐点界，$`\mathbb E_\mu h(pP)^k\ll_k1`$ 对任意固定 $`k`$ 都成立。前者用 $`\ell\le L`$ 的积放到所有整数上，后者用标记素数 $`>N^\delta`$ 和另一个自由整数被 $`d`$ 整除的概率上界 $`O(1/d)`$，展开欧拉乘积即得。

## 2　按拆端选取一个非负上界筛

以下筛掉 $`q,y`$ 中的那个素数条件，**保留 $`p,P`$ 的标记**。固定 $`p,P`$，只用 $`\ell\le Z,\ \ell\nmid2pP`$ 的素数。定义

```math
 \gamma_\ell=
 \begin{cases}
   1/\ell,&\text{若标记的是 }q,\\
   (\ell-1)/\ell^2,&\text{若标记的是 }y ,
 \end{cases}
 \quad
 g_\ell=\frac{\gamma_\ell}{1-\gamma_\ell}.
```

将 $`\gamma,g`$ 乘法延拓到这些素数的无平方因子乘积。以下 $`d,e`$ 只取这些乘积，包括 1。记 $`z`$ 为被筛的变量，$`X_\ell=\mathbf1_{\ell\mid z}`$，并置

```math
 \mathcal H=\sum_{d\le Z} g(d),\qquad
 V(z)=\mathcal H^{-1}\sum_{d\le Z}
                \prod_{\ell\mid d}\frac{\gamma_\ell-X_\ell}{1-\gamma_\ell}.
                                                                    \tag{5}
```

因为标记素数若存在必大于 $`Z`$，在素数处 $`V(z)=1`$，故

```math
          w_q w_y\le 2L\, V(z)^2.
```

将上界展开成 $`\sum_{d\le Z^2}\lambda_d\,\mathbf1_{d\mid z}`$。每个 $`\lambda_d=N^{o(1)}`$ 一致于 $`p,P`$。确实，(5) 中某个 $`\mathbf1_{e\mid z}`$ 的系数绝对值至多
$`\prod_{\ell\mid e}(1-\gamma_\ell)^{-1}`$，因为其余素数带来的 $`g`$ 和不超过 $`\mathcal H`$。平方后固定最小公倍数的分解重数至多 $`\tau(d)^2`$。

**两个筛系数估计。**

```math
 \mathcal H\gg\frac{\log Z}{h(pP)},\qquad
 \left|\sum_{d:\ v\mid d}\lambda_d\gamma(d)\right|
        \le \frac{2L}{\mathcal H}\,3^{\omega(v)}g(v).              \tag{6}
```

第二式的 $`v`$ 为可用素数的无平方因子乘积，$`\omega(v)`$ 是不同素因子个数。若 $`v`$ 不符合这一条件则左边为零。且 $`g(v)\le1/v`$ 在标记 $`y`$ 时成立，因为 $`(\ell-1)/(\ell^2-\ell+1)<1/\ell`$。

证明第一式时，将 $`g_\ell`$ 放小为 $`(\ell-1)/(\ell^2-\ell+1)`$，在 $`\ell\mid2pP`$ 时放小为零，得到系数 $`g'_\ell`$。对 $`\ell>Z`$ 也按同一规则定义。将 $`1/n`$ 写成无平方因子的 $`g'`$ 与非负函数 $`b`$ 的狄利克雷卷积。在素数幂处递推
$`b(\ell^j)=\ell^{-j}-g'_\ell b(\ell^{j-1})`$
即知 $`0\le b(\ell^j)\le\ell^{-j}`$。因此

```math
  \sum_{n\le Z}\frac1n\le\mathcal H\sum_n b(n)
     =\mathcal H\prod_\ell\frac{1}{(1-1/\ell)(1+g'_\ell)}
                  \ll \mathcal H h(pP).
```

未禁素数处的乘积收敛。

证明第二式时，暂把 $`X_\ell`$ 视为独立、均值为 $`\gamma_\ell`$ 的伯努利变量，$`B_\ell=(X_\ell-\gamma_\ell)/(1-\gamma_\ell)`$。则

```math
 \mathbb E B_\ell=0,\quad
 \mathbb E B_\ell^2=g_\ell,\quad
 \mathbb E B_\ell^3=g_\ell(1-g_\ell),\quad
 \mathbb E X_\ell B_\ell=\gamma_\ell .
```

所以所求的带符号和为 $`2L\,\mathbb E V^2\prod_{\ell\mid v}B_\ell`$，这里期望作用于整个乘积。将 (5) 展开两次，非零项在 $`v`$ 外的素数必须成对出现，贡献的和至多 $`\mathcal H`$。每个 $`\ell\mid v`$ 必在两次展开中至少出现一次，有三种模式，每种贡献的绝对值至多 $`g_\ell`$。合并即得 (6)。特别地，$`v=1`$ 时左侧正好为 $`2L/\mathcal H`$。

## 3　整端的高频部分

把 $`q,y`$ 的原权换为上述上筛后，对固定 $`c`$ 令

```math
 \mathcal F(c)=\frac1K\sum_{p,P,q}
   w_p w_P F(p,P)\sum_{d\le Z^2}\lambda_d\,
      \mathbf1_{P\mid p q c+2}\mathbf1_{d\mid z}.
```

若标记 $`q`$，第二个指示直接要求 $`d\mid q`$，令 $`w=P`$。若标记 $`y`$，则两个指示合为 $`dP\mid p q c+2`$，令 $`w=dP`$。固定 $`d`$ 与 $`g_0=(p q,w)\mid2`$，其余无解，于是 $`c`$ 在模 $`w/g_0`$ 的一个剩余类，类值为 $`-(2/g_0)\overline{p q/g_0}`$。把这样的指示作有限傅里叶展开。

固定 $`d,g_0`$，先合并同一既约频率 $`j/r`$ 的系数 $`C_{r,j}`$。对 $`B_0\le r<2B_0`$，有

```math
       \sum_{r\asymp B_0}\sum_{j\bmod r}^* |C_{r,j}|^2
         \ll N^{o(1)}(1/B_0+1/K)\|F\|_2^2.                       \tag{7}
```

为证此式，固定 $`P`$ 并对 $`j\bmod r`$ 正交。两个相位相同要求 $`p q/g_0`$ 模 $`r/(r,2/g_0)`$ 同余。一个剩余类至多有 $`N^{o(1)}(1+K/r)`$ 个 $`(p,q)`$，由 $`\tau(pq)\le N^{o(1)}`$ 可知。因此不含 $`w_P/(K w)`$ 的内和在 $`j`$ 上的平方和至多

```math
            N^{o(1)}(K+r)U\sum_p w_p |F(p,P)|^2.
```

此处所有筛系数上界均已包括。外层用
$`\sum_{P:r\mid w}w_P/w\ll N^{o(1)}/r`$
和柯西不等式。因 $`w=D_1P`$ 其中 $`D_1=1`$ 或 $`d`$，该求和只涉及 $`P`$ 是 $`r/(r,D_1)`$ 的倍数。于是

```math
  \sum_j^*|C_{r,j}|^2\ll
 \frac{N^{o(1)}(K+r)U}{K^2 r}
       \sum_{P:r\mid w}\frac{w_P}w\sum_p w_p|F(p,P)|^2 .
```

按 $`r\asymp B_0`$ 加总时每个 $`w`$ 只计 $`\tau(w)`$ 次，再用 $`w\gg M,\ N/M=S,\ US=K`$，即得 (7)。

由 [间距估计 (7)](bulk.md)，在 $`c`$ 上高于 $`H`$ 的各倍长分母块的归一化平方均值至多

```math
       N^{o(1)}(1+B_0^2/N)(1/B_0+1/K)\|F\|_2^2 .
```

范围 $`H/2\le B_0\ll M Z^2\ll N^{3/4-\delta+2\delta/100}`$ 中，右侧至多 $`N^{-\delta/4+o(1)}\|F\|_2^2`$。取根号后对所有分母块和 $`d\le Z^2`$ 求和，归一化二范数 $`\ll N^{-\delta/15}\|F\|_2`$。

## 4　整端的低频部分

固定 $`p,P`$，写 $`h_0=(p,P)\mid2`$，若不整除 2 则原和与上筛和都无解。置 $`p=h_0 p', P=h_0 P'`$。继续以 $`d`$ 表示筛除数，故 $`(d,2pP)=1`$。两种情形可统一写成

```math
       q=l\,d_1\,u,\quad l\mid P',\quad h_0 l\mid2,\qquad
       (u,d_2P'/l)=1,
       \quad
       (d_1,d_2)=
       \begin{cases}
           (d,1),&z=q,\\
           (1,d),&z=y .
       \end{cases}
```

这里 $`l=(q,P')`$，$`g_0=h_0 l`$，故分类唯一。$`c`$ 的同余模数是
$`m_0=d_2P'/l`$，对应的类为
$`-(2/g_0)\overline{p'd_1u}`$。$`p'd_1`$ 与 $`m_0`$ 互素。

对既约频率 $`j/r`$，其中 $`r\le H,\ r\mid m_0`$，在 $`q`$ 的原区间 $`I_q`$ 中对所有相应的 $`u`$ 求相位和，得到

```math
 \frac{|I_q|}{l d_1}
       \frac{\varphi(m_0)}{m_0}\,
       \frac{c_r(2/g_0)}{\varphi(r)}
        +O\big(r\,\tau(m_0)\big).                                  \tag{8}
```

$`c_r`$ 表拉马努金和。确实，先按 $`u\bmod r`$ 的可逆类分开，再对 $`m_0`$ 中不整除 $`r`$ 的素数作容斥，各类的计数有相同主项，误差各至多 $`\tau(m_0)`$。求逆并乘单位仍是可逆类的置换，故得 (8)。由拉马努金和的素数幂公式，$`|c_r(2/g_0)|\le2`$。

把 (8) 的取整误差乘回 $`1/m_0`$ 等因子，每个频率在全部 $`d`$ 上总误差至多

```math
             N^{o(1)} Z^2\,\frac{r}{U}\,\|F\|_1.
```

这里用了 $`m_0\gg M,\ \sum_{p,P}w_pw_P|F|=N\|F\|_1`$，以及 $`N/(K M)=1/U`$。低分母频率共 $`O(H^2)`$ 个，间距至少 $`H^{-2}`$，总二范数误差 $`\ll N^{o(1)}Z^2 H^2/U\cdot\|F\|_1\ll N^{-\delta/15}\|F\|_2`$。

再看主项。把 (8) 乘 $`1/m_0`$，得到

```math
      \frac{|I_q|h_0}{P}
        \frac{\varphi(P'/l)}{P'/l}
        \frac{c_r(2/g_0)}{\varphi(r)}\,
        \gamma(d).                                                  \tag{9}
```

固定 $`p,P,l,r`$ 后，其余对 $`d`$ 的依赖仅是条件 $`r\mid m_0`$。标记 $`q`$ 时须 $`r\mid P'/l`$，对 $`d`$ 无要求。标记 $`y`$ 时，$`r`$ 唯一分解为 $`r_1r_2`$，其中 $`r_1\mid P'/l`$，$`r_2\mid d`$，因为 $`(d,P)=1`$。若不能如此分解则该项为零。此时 (6) 给出的 $`3^{\omega(r_2)}g(r_2)`$ 不超过 $`3^{\omega(r_2)}/r_2`$。标记 $`q`$ 时用 $`r_2=1`$ 即可。

记合并后的低分母主项系数为 $`B_{r,j}`$。由于 $`N|I_q|/(KP)\ll1`$ 且 (6) 给出 $`L/\mathcal H\ll_\delta h(pP)`$，有

```math
 \begin{aligned}
 |B_{r,j}| &\ll_\delta\|h(pP)F\|_1,\\
 |B_{r,j}| &\ll_\delta
 \frac{\|h(pP)F\|_2}{\varphi(r)}
    \sum_{r_1r_2=r}\frac{3^{\omega(r_2)}}{r_2\sqrt{r_1}}
       \ll_{\delta,\varepsilon} r^{-3/2+\varepsilon}\|h(pP)F\|_2.  \tag{10}
 \end{aligned}
```

第一行用了每个固定 $`p,P,l`$ 时的分解唯一，且 $`r_2`$ 只能含奇素数，故 $`3^{\omega(r_2)}/r_2\le1`$。第二行按各分解求和，以 $`\mu(r_1\mid P)\ll1/r_1`$ 和柯西估计。若 $`P`$ 是素数，则除 $`r_1=1`$ 外概率为零，因为 $`r_1\le H<P`$。若 $`P`$ 无素性要求，用整数计数即可。最后一项用 $`\tau(r),3^{\omega(r)},r/\varphi(r)=r^{o(1)}`$。

对 $`r\le J`$ 直接取绝对值相加。对 $`J<r\le H`$ 依 (10) 和间距估计，平方均值至多

```math
      O_{\delta,\varepsilon}\!\left(
         \sum_{r>J} r^{-2+2\varepsilon}\right)\|h(pP)F\|_2^2
           \ll_\delta J^{-2/3}\|h(pP)F\|_2^2 .
```

这里可取 $`\varepsilon=1/6`$。结合第 3 节的高分母和 (8) 的取整误差，再与测试 $`G`$ 作内积，即证 (4)。

## 5　小集结论

令 $`z_0=\sigma\theta>0`$，在 (4) 中取 $`J=\min(z_0^{-3/14},H)`$，超过一的密度可先用总质量的固定上界调整常数。对 $`h`$ 用 28 阶矩和赫尔德不等式，

```math
        \|h\mathbf1_E\|_1\ll \sigma^{1-1/28},\qquad
        \|h\mathbf1_E\|_2\ll \sigma^{1/2-1/28}.
```

第一项及未触及 $`H`$ 时的第二项均至多 $`O_\delta(z_0^{1/2+1/28})`$。若 $`J=H`$，则用 $`h\ll L`$ 及 $`H^{-1/3}=N^{-\delta/12}`$。故 (3) 成立。

## 6　从逐块到全体真实标签

在 [近满覆盖稿 (7)](../analytic/near-perfect.md) 的边权尺度中，每份权的实变量因子一致有界，另有归一化 $`1/(K L)`$。因此 (3) 对一块的真实边权上界须乘 $`N/L`$ 和相应的固定常数。设整端真实集合 $`B`$ 大小为 $`\theta N`$，拆端真实集合 $`E_0`$ 大小为 $`\sigma_0 N`$。令 $`\sigma_i`$ 为第 $`i`$ 个倍长块上的 $`\mu`$ 质量，条件是 $`pP\in E_0`$。因标记素因子指数有固定正下界，每个 $`a`$ 只有有界种标记，且对给定 $`p`$ 只允许 $`U\asymp K/p`$ 的有界多个块。所以

```math
       \sum_i\sigma_i\ll_\delta L\sigma_0,\qquad
       \sup_i\sigma_i=O_\delta(1).
```

由 $`\sum_i\sqrt{\sigma_i}\ll_\delta L\sqrt{\sigma_0}`$，整端和该中间指数拆端之间的总权为

```math
   O_{\delta,R}\!\left(
         N\sqrt{\sigma_0\theta}
            \big(\theta^{1/28}+N^{-\delta/25}\big)\right).           \tag{11}
```

因此在任意趋零的密度上，只要整端集合大小不超过此拆端集合大小，触及二者的边权总和就是拆端集合基数的 $`o(1)`$ 倍。本步没有要求拆端集合在各个素因子尺度上均匀分散。若改成两个拆端互相测试，则两边都可能集中在同一小段指数，此处的求和理由不能直接套用。

**限制。** 本估计依赖 $`M\le N^{3/4-\delta}`$，以便在 (7) 中保留幂次节省。若要直接测试外侧指数 $`<1/4`$ 或 $`>3/4`$ 的拆端和整端，分母尺度超过这一上限，当前论证没有给出同样的结论。
