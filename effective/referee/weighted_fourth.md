# 有界对偶的带标签四次矩，取 $`H=\lceil e^{200}\rceil`$

沿用 short_dual（另稿 `referee/short_dual.md`） 及[一阶对偶](../tensor/linear_dual.md)的边权、归一化、实格和记号。当前所需的总接口是

```math
 \boxed{\quad T_0=10^{60},\quad j=5,\quad T=6^5T_0,\quad
        H=R=\lceil e^{200}\rceil,\quad
        \eta=10^4/H,\quad t_X=\log\log X\ge1340.\quad}              \tag{1}
```

另要求主覆盖及稀疏权的实际模量满足各自的假设。主覆盖用 [紧度数稿](../analytic/tight_degree.md) 或 [合并版](../analytic/compact_degree.md)，在其中全奇格的输出投影证明上增加下文 §1 的测试。该测试只需要原来的小指数段算术估计。稀疏权要 $`A=10^5,C_s=6000,b_2=23`$，其它参数见 §5。本稿不把 (1) 的 $`1340`$ 当作全题独立地板。

新点在保留四次矩的三个标签。用 $`\mathcal P=\mathcal P_{OO}`$，记整端 $`c`$、大素标记端 $`V=pP`$、小素标记端 $`J=qy`$，$`Py=pqc+2`$。原先 Hölder 时以 $`|s|\le3`$ 直接估 $`\mathcal P(|s|\mathcal K^4)`$。本稿利用 $`\mathcal P`$ 各端的 $`|F|`$ 平均很小，使该范数的四次方多省近一个截断高度。

## 1　输出端的非负有限模检验

设 $`m\le H`$ 是奇平方自由数，给 $`l\mid m`$ 的每个素数 $`l`$ 取一个 $`j_l\in\{1,2,3,4\}`$。定义

```math
 \begin{split}
 U_m(c,V)&=\mathbf1_{m\mid V}\prod_{l\mid m}|\chi_l(c)|^{j_l},\\
 b_l(j)&=\frac1l+\frac{1-1/l}{(l-1)^j},\qquad
 b_m=\prod_{l\mid m} b_l(j_l),\qquad C_m=\frac{b_m}{\varphi(m)} .
 \end{split}
```

以下所有素因子乘积均按不同素数。对任意 $`0\le G\le1`$，有

```math
 \boxed{\qquad
    \mathcal P[U_m(c,V)G(J)]
       \le C_m\big(M_0 G+10^8/H\big)+ H^{-2} .\qquad}              \tag{2}
```

这里 $`M_0=M_{O,0}`$ 是真实标记概率。

证明见 [紧度数 §6](../analytic/tight_degree.md)、[合并版 §5](../analytic/compact_degree.md) 及 [显式度数 §5](../analytic/explicit_degree.md) 的同一输出展开，以下逐项说明变化。单大素小指数段的 $`q,P`$ 大于 $`H`$。在实际整数和里 $`U_m`$ 只依赖 $`p,c\bmod m`$，模不超过一。给原有局部项 $`W_2\delta_e`$ 另并 $`m`$，与原 $`\mathbf1_{d_0\mid V}\chi_{d_0}(c)`$ 的测试取 $`d_0=m`$ 同模数。局部截断、大分母、含 $`q`$ 的分母、普通小分母逐类取整和实位外包的代价均不会增加。这些估计每项只使用测试的上确界与模数。具体地，合并版的 $`4H^8m<L^2`$，每项每格算术绝对费用除以 $`\sqrt X`$ 后 $`\le L^{-100}`$，实位与短展开尾按原非负包络。实特征修正可在 $`l\mid m`$ 处直接去掉测试，在其它导子素数照原证付费，仍至多 $`10^4\sqrt{m/L}`$。恢复短展开的输出二范数误差仍为 $`H^{-3}`$。共同 Gram 增益及正格归一后，用 $`10^6`$ 倍放大二者，因 $`L=\log(X^{3/2})\ge H^{20/3}`$ 且 $`h=\log H\ge200`$，有

```math
        10^6(H^{-3}+10^4 H^{-17/6})<H^{-2}/10 .
```

其它绝对费用按合并版 §§3–5 的 $`24H^{-6.2}`$、$`H^{-13}`$、$`H^{82}L^{-100}`$ 和实端点 $`10^8/\log X`$ 放大 70 后也小于 $`H^{-2}/10`$。本处只做小段输出，不用整端的素数替换误差。

与有符号版本不同，主特征的输出不消失。采用公共有限环，固定给定单位 $`q`$，$`p,c`$ 独立均匀，$`P`$ 为独立均匀单位。对 $`l\mid m`$，条件 $`l\mid V`$ 等价于 $`l\mid p`$，占 $`1/l`$，此时原局部权恰为一。给定 $`p,c`$，$`2+pqc`$ 是单位，故 $`y=(2+pqc)\bar P`$ 在任意 $`l^a`$ 的单位群上均匀，与 $`c`$ 无关。再对 $`c`$ 平均给 $`b_l(j_l)`$。相对全环的输出密度即

```math
     \frac1l\,b_l(j_l)\frac{l}{l-1}\mathbf1_{l\nmid y}.
```

乘起来得 $`C_m\mathbf1_{(y,m)=1}`$。其余校正过的奇素数处输出密度仍为一，二进与原全奇格相同。对未校正 $`l>H`$ 的有限乘积，沿[显式度数 §5](../analytic/explicit_degree.md) 末段的独立乘积二范数误差 $`\le10/H`$，乘上新因子后变成 $`\le10C_m/H`$。主部 $`C_m\mathbf1_{(y,m)=1}`$ 乘二进指示的全部频率分母都整除 $`4m\le L^{500}`$，所以它在低频投影中被精确保留。其余项先用帕塞瓦尔再转回真实区间，Gram 因子至多 2。按每格的非负积分 $`B_q`$ 累加，费用与原输出主量 $`20B_q/H`$ 完全相同，另乘 $`C_m`$。归一放宽至 $`10^8C_m/H`$ 有余量。主部乘非负 $`G`$ 后删去 $`(y,m)=1`$ 只增大，按真实标记总量还原即得 (2)。这里没有假定低频投影算子保持正性。

## 2　四次矩的三个分量

令

```math
 \varepsilon=\frac1{4T},\quad
 r=\frac{\varepsilon}{10^6},\quad D=H,\qquad
 \mathcal K=\sum_{\substack{1<d\le H\\d\ {\rm 奇平方自由}}}
                  \mathbf1_{d\mid V}|\chi_d(c)|.
```

$`D`$ 不必为二次幂，它只作求和上限。下文使用

```math
 |F|\le1,\qquad \sum_I|F|\le2\varepsilon X,\qquad
 -149<\log\varepsilon<-148,\qquad 200\le h<200.001 .
```

因此 $`M|F|\le5\varepsilon`$，$`M_0|F|,M_2|F|\le20\varepsilon`$。这是由奇数人数 $`\ge.49 X`$、$`Z_j\le1`$ 及 $`M Z_j\ge.249`$ 给出。断言

```math
     \mathcal P\big[(|F(c)|+|F(V)|+|F(J)|)\mathcal K^4\big]
                                  \le e^{25}\varepsilon .          \tag{3}
```

### 2.1　整端及大素标记端

四次方按有序四元组 $`d_1,\ldots,d_4`$ 展开。每项令 $`m=[d_1,\ldots,d_4]\le H^4`$，$`j_l`$ 为包含 $`l\mid m`$ 的成员数。积恰为 $`U_m`$，即使 $`m>H`$ 也使用同一记号。每项在 $`c,V`$ 上分离，故按 [合并版 (C1) 后的双线性界](../analytic/compact_degree.md) 换成 $`M\otimes M_2`$，总费每端 $`\le H^4 H^{-5}=H^{-1}`$。随后只需对不含 $`|F|`$ 的一端在模 $`m`$ 下换成均匀模型。对 $`M_2`$ 先固定 $`E_2`$ 的大素数标记，因留下的整数尺度至少 $`X^{1/4}`$，对 $`m`$ 的倍数频率偏差至多 $`10^5X^{-1/4}`$。对 $`M`$ 的模 $`m`$ 有界测试，周期取整误差至多 $`3m/X`$。在上述至多 $`H^4`$ 项上均小于 $`H^{-2}`$。

设 $`W(x)=\prod_{3\le l\le H,\ l\mid x}(1+24/l)`$。固定 $`c`$ 时，将 $`d_i`$ 的上限与 $`d_i>1`$ 限制去掉，但只允许 $`l\le H`$ 的素因子，所有项非负。所得条件四次矩至多

```math
 \prod_{3\le l\le H}
      \left(1+\frac{(1+|\chi_l(c)|)^4-1}{l}\right)
                  \le e^{5/2}W(c).
```

确实 $`l\mid c`$ 时用 $`1+15/l`$。其它素数用 $`(1+1/(l-1))^4-1\le65/(8(l-1))`$，而
$`\sum_{j\ge3,\ j\ {\rm 奇}}1/(j(j-1))=1-\log2`$。反过来，固定 $`V`$，对应上限为

```math
  \prod_{\substack{3\le l\le H\\l\mid V}}\left(1+\frac{A_l}{l}\right)
       \le W(V),\qquad
     A_l=19+\frac6{l-1}+\frac4{(l-1)^2}+\frac1{(l-1)^3}<24 .
```

这是 $`1+\sum_{j=1}^4\binom4j b_l(j)`$。

对于 $`M'=M,M_2`$，有

```math
 M'(W^{24})\le10\prod_{3\le l\le H}
         \left(1+\frac{(1+24/l)^{24}-1}{l}\right)<e^{320}.         \tag{4}
```

第一步将 $`W^{24}`$ 按整除指示作非负展开，数到 $`X`$ 的倍数至多 $`X/d`$，用 $`Z_2\le1`$ 和 $`MZ_2\ge.249`$ 即可。小于 500 的奇素数乘积小于 $`10^{135}`$，可用有理数直接验。其余部分对数至多 $`576e^{576/499}/499<4`$，这是用 $`\exp(v)-1\le v e^v`$ 后对全部整数的平方倒数求和。故 (4) 成立。由 Hölder，若 $`M'|F|\le c_0\varepsilon,\ c_0\ge1`$，则

```math
       M'(|F|W)\le(c_0\varepsilon)^{23/24}e^{320/24}
                       \le c_0\varepsilon \exp(469/24).
```

所以前两端合计至多

```math
        (5e^{5/2}+20)e^{469/24}\varepsilon+3/H <e^{24.1}\varepsilon .
```

### 2.2　输出端

这里不把 $`G(J)`$ 当作 $`c,V`$ 的分离测试。先对 $`m\le H`$ 逐项用 (2)。给定 $`m`$，每个 $`l\mid m`$ 可指定包含它的任一非空子集，故四元组至多 $`15^{\omega(m)}`$ 个。求和可用

```math
 \begin{split}
 \sum_{\rm 四元组} C_m
   &\le\prod_{l\ge3}\left(1+\frac{A_l}{l(l-1)}\right)
                 \le\exp(24(1-\log2))<e^8,\\
 H^{-2}\sum_{m\le H}^{\rm sf}15^{\omega(m)}
   &\le H^{-.92}\zeta(1.08)^{15}
                   \le H^{-.92}13.5^{15}<e^5\varepsilon .
 \end{split}
```

第一式只在 $`m\le H`$ 的使用中需要，但上界补到任意平方自由积。第二式在每个素数处用 $`1+15v\le(1-v)^{-15}`$。因而这段不超过 $`e^{12}\varepsilon`$。

当 $`m>H`$ 时，先去掉 $`|F(J)|\le1`$。如 §2.1，把两端改成独立并换成完整周期，全部四元组费用仍小于 $`2/H`$。每项模型为 $`b_m/m`$。在非负和中放开每个 $`d_i`$ 的大小和素因子范围，Rankin 估计为

```math
 \begin{split}
 \sum_{m>H}\frac1{m^2}\prod_{l\mid m}A_l
     &\le H^{-.9}\prod_{l\ge3}\left(1+\frac{A_l}{l^{1.1}}\right)\\
     &\le H^{-.9}\zeta(1.1)^{19}
             \exp\left(\frac{33}4(1-\log2)\right)
             < e^{18}\varepsilon ,
 \end{split}
```

和中只取奇平方自由 $`m`$。用 $`A_l-19\le(33/4)/(l-1)`$ 及 $`\zeta(1.1)\le11`$ 即可。这段只用双线性检验，未扩充 (2) 的模数范围。加上 §2.1 得 (3)。

## 3　用 (3) 替换原四次矩

沿用 short_dual（另稿 `referee/short_dual.md`） 的设定和符号，但现在用 (1) 的 $`T,H,\eta`$ 及

```math
 \Delta=4096\eta,\qquad
 \Gamma=10^{-9}\varepsilon,\quad b=\Gamma/4,\quad
 \xi=.01\cdot .99 b/100,\qquad a=H^{-2}.
```

有 $`\Delta/\Gamma<2\cdot10^{-6}`$，$`224Da<\Gamma`$，$`\xi,r,\eta\ge H^{-1}`$，$`2(3+\log D)/D\le b`$。所有普通误差仍可按 $`a`$，单端费用仍按 $`\Delta/32`$。$`D=H`$ 可以不是二次幂，上游计数允许任意整数上限。

对 $`|F|\le1,\ \sum_I|F|\le2\varepsilon X`$ 再设 $`n_X^{-1}\sum F\ge-\eta`$ 和三份正部预算 $`\le\eta`$。写 $`s=F(c)+F(V)+F(J)`$。由总度与正部预算，$`\mathcal W|s|\le45\eta`$。全部正格与 $`\mathcal P'`$ 仍有 $`|s|`$ 平均 $`\le\Delta`$。**全奇格**的分母用 $`2(.25-2r)\cdot12/32`$，所以

```math
              \mathcal P|s|\le245\eta,\qquad
                 \frac{245\eta}{\varepsilon}<e^{-36.78}.
```

沿[定量对偶 (16)](../tensor/quantitative_dual.md)，

```math
 R_d |M(F\chi_d)|\le B_d+4a,\qquad
 B_d=\mathcal P\big[|s|\mathbf1_{d\mid V}|\chi_d(c)|\big],
 \qquad R_d=M_2(\mathbf1_{d\mid V}) .
```

由 (3)，在 $`|s|\,d\mathcal P`$ 上用 Hölder，

```math
 \sum_{1<d\le D} B_d\le (\mathcal P|s|)^{3/4}
                              (e^{25}\varepsilon)^{1/4}
       \le e^{(-3\cdot36.78+25)/4}\varepsilon<.55\Gamma .           \tag{5}
```

倍数检验要保留比值，$`M_1(\mathbf1_{d\mid V})/R_d\le1.001`$，由标记倍数的取整误差 $`\le10^5 X^{-1/4}`$ 直接得。于是双小素 (10) 对任意 $`|A_1|\le1`$ 给出

```math
 |\mathcal S[F(c)A_1(p,P)]-M(F)M_1(A_1)|
 \le b+1.001(.55\Gamma+4Da)<\Gamma .                              \tag{6}
```

这正好恢复一阶对偶 (2)，不再需要旧的 $`\Delta=(\Gamma/48)^{4/3}`$。

沿一阶对偶 §§2–4，剩下的用法只要 $`\Delta\le\Gamma/10^4`$、$`\mathcal S`$ 输出与实格误差合格，以及两种中段重叠下界。得

```math
      M_1(|F-a_1|)\le180\Gamma,\qquad
                     m_O=M(|F|)\le115r+6\cdot10^7\Gamma .          \tag{7}
```

这里 $`a_1=M_1F`$。没有把它预先当成零。

## 4　奇数向偶数的损耗从 160 降到 29

记 $`S=\max_u M_u|F|`$，取达到它的二进状态 $`u`$。$`S=0`$ 情形无事可证。取

```math
       \psi(y)=\begin{cases}y^2/(14S),&|y|\le7S,\\
                       |y|-7S/2,&|y|>7S.\end{cases}
```

它是一阶连续的凸偶函数，$`0\le\psi(y)\le|y|`$，导数模至多一。对任意 $`y,z`$，

```math
  \psi(y+z)-\psi(y)-\psi'(y)z
        \ge\frac{2|z|-S}{14}\mathbf1_{|y|\le6S}.                  \tag{8}
```

确实 $`|y|\le6S`$ 时沿 $`z`$ 方向的前 $`\min(S,|z|)`$ 长度均为曲率 $`1/(7S)`$，积分后在 $`|z|\le S`$ 得 $`|z|^2/(14S)\ge(2|z|-S)/14`$，在 $`|z|>S`$ 得所写的右端。其它 $`y`$ 用凸性。即使右端为负，求期望时仍保留该仿射下界。

在 $`\mathcal P_{u B_2}`$ 上取 $`z=F(c),y=F(V)`$。任一整数至多有一枚 $`E_2`$ 素因子且 $`Z_2\le .75`$，故

```math
      M_{B_2,2}(|F|\le6S)\ge1-.75/(6\cdot .249)>.49.
```

将 (8) 的右侧用双线性检验，因 $`|2|z|-S|\le2`$，均值至少 $`(.49 S-2a)/14`$。线性项的绝对值至多 $`4\Delta+a`$。其它两项如一阶对偶 §5，将 $`\psi(F(c)+F(V))`$ 以 $`\psi(F(J))`$ 代替，代价至多 $`\Delta`$。再把 $`V,J`$ 两个边缘送回 $`\mathcal P_{O B_2}`$，单端误差共 $`4\Delta/32`$。后者上两项之差平均至多 $`m_O+\Delta+\Delta/32`$。合得

```math
                S\le29m_O+250\Delta<1.75\varepsilon               \tag{9}
```

由 (7) 的 $`29(115/10^6+.06)=1.743335`$ 与 $`250\Delta/\varepsilon<10^{-10}`$ 即知。这里有意保留最后输入是 $`F=g_T/(2T)`$ 的实际范数，而未要求对一切向量证明 $`S<\varepsilon/2`$。

## 5　双小素长度与余尾

在 $`t_X\ge1340`$ 时，$`\ell\ge H^{20/3}`$。使用 41（另稿 `41_small_projection.md`） 的单变量法。该稿取 $`t_X\ge3000`$，在此列出降低门槛所需的全部比较。

* 其 §1 取 $`D_*<10^9H,\ 3\log D_*+4\log\log D_*<700`$。$`\ell^{.15}/(20t_X^2)>110t_X`$，故 $`d\le\ell^{1.4}`$ 全部可按无例外精度 $`\ell^{-100}`$ 计。$`X^{1/(10H)}\ge\ell^{10000}`$。两个拆端的 $`10^{24}H^2/\ell+10^{24}H^4\ell X^{-1/(3H)}<H^{-4}`$。原 §1 的实格大筛余项 $`H^{20}\ell^3 X^{-1/(2H)}<H^{-400}`$。
* 其 §§2–3 的费耶尔系数和至多 $`12t_X`$，三个频段及端点费用在每块除以 $`X\sqrt X`$ 后的和至多

```math
    12\cdot10^4 t_X\big(H^5\ell^{-7}
                +10^8\ell^{-.7}+\ell^{-80}\big)+10^{40}\ell^{-2}
            <\ell^{-.64}.
```

这里 $`\log(12\cdot10^{12}t_X)<.04t_X`$。合并时 $`4X/(\theta n_X)<10^3`$，$`\theta\ge.005`$，故连同移端点、实际总量的 $`10^{11}/\ell`$，总计仍小于 $`\ell^{-.58}`$。尾部另付 $`\ell^{-1}`$，这些小量及 $`3\cdot2^D/X`$ 均在 $`H^{-3}`$ 内。比较在端点成立，之后 $`t_X`$ 增大时指数对数比递增。
* 普通标记和、实格倍数及 [short_small §4](short_small.md) 的窄段命中只另需 $`51/\ell<a,\ X^{2r}\ge80/\xi`$ 及 $`500D/\ell+500/\ell+10^5DX^{-1/2}+2(2+\log D)/D+H^{-6/5}<10^{-5}`$，均已满足。因此两份 $`R_D`$ 的平均误差不超过 $`2b`$。若 $`t_X\ge2801`$，可以完全绕过 41 的改门槛，用 [short_small](short_small.md) 直接代入。

余尾取 [threshold_tail](threshold_tail.md) 的 $`b_0=15,b_1=20,b_2=23,\lambda_0=e^{-200}`$ 及 $`q=3\cdot10^{-5}`$。令 $`F_0=\lambda_0+\ell^{-.08},\ E_s=\ell^{-3}+36000X^{-.0009}`$。有

```math
  -43.68<\log(\eta T)<-43.67,\qquad
  q^5/(\eta T)<.00023,\qquad
  F_0,E_s<e^{-106}.
```

仍用 $`M=28\eta`$ 的度数上界。由余尾 (9)–(10) 得

```math
         p(T)<.0004\eta T,\qquad \sum_I g_T>-.001\eta T X,\qquad
                   \|g_T\|_1>.99X .
```

因此 $`F=g_T/(2T)`$ 的平均至少 $`-\eta`$，$`\sum|F|\le2\varepsilon X`$，三份正部预算仍由 $`\ell^2\ge2048\cdot3H/(.99^2\eta^3)`$ 与 $`2X\ell^3/(n_X X^{.001})\le1`$ 得到。但其平均绝对值大于 $`1.98\varepsilon`$，与 (9) 矛盾。于是分层输入成立，余量仍为 $`\lambda_0`$，按 short_dual §3（另稿 `referee/short_dual.md`） 收口。

实际选带数可单独计算。[合并版 (C2)](../analytic/compact_degree.md) 所需右侧只有 $`h+28+2\log(1+h)<238.61`$。可在 $`[.04,.19]`$ 上取 $`K=39,\ m=543`$，两次相邻的对数尺度之比取 $`2.00001`$，在 $`t\ge2505`$ 时满足。这一代入还需相应的实际长矩、主弧及稀疏权，不由 (1) 单独推出。
