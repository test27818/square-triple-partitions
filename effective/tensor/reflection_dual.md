# 两次反射控制一阶对偶，无须窄段三端同时命中

接[一阶对偶稿 §§1–2](linear_dual.md) 和 [46](../46_flag_coupling.md)。原思路先证明含中段素因子的标签上 $`F`$ 接近同一个常数，再找三端同时含此因子的正质量子族。这里改用普通宽段上两个尾部的正部测试。只需在三张单点测度下分别计数中段标签。

## 1　结论

沿用 $`M,M_0,M_1,M_2,M_3`$ 及主族 $`\mathcal P=\mathcal P_{OO},\mathcal P'`$、双小素 $`\mathcal S`$、双大素 $`\mathcal L`$ 的记号。取 $`0<r<10^{-6}`$，四个标记区间宽度 $`t_*=1/4-2r`$。仍用

```math
 Z_j(x)=\sum_{\ell\mid x,\ \log_X\ell\in E_j}\log_X\ell,
                 \qquad M_j(f)=\frac{M(Z_j f)}{M Z_j}.
```

各 $`\ell`$ 只计不同素数。$`M`$ 是奇数标签上的均匀概率。设

```math
 0<\Gamma<10^{-6},\qquad 0<\Delta\le\Gamma/100,\qquad
 0<\delta\le\min(r,\Delta/32),\qquad |M Z_j-t_*|\le\delta .
```

$`\delta`$ 是普通计数和双线性测试的误差。单端误差可放宽为 $`\Delta/32`$。记

```math
 m=M F,\qquad a_j=M_j F,\qquad s=F(c)+F(V)+F(J),\qquad |F|\le1.
```

下列条件足够。
* $`|m|\le4\Delta,\quad |a_0+a_2|\le6\Delta,\quad |a_0+a_1|\le2\Gamma`$，且 $`M_1|F-a_1|\le180\Gamma`$。
* $`\mathcal P|s|,\mathcal P'|s|\le\Delta,\quad\mathcal S|s|\le2\Gamma`$。$`\mathcal P`$ 的三个边缘与 $`M,M_2,M_0`$ 及 $`\mathcal P'`$ 的三个边缘与 $`M,M_3,M_1`$ 分别相差至多 $`\Delta/32`$。$`\mathcal P`$ 在 $`c,V`$ 的双线性检验上与 $`M\otimes M_2`$ 相差至多 $`\delta`$。
* $`\mathcal S`$ 的 $`V,J`$ 边缘与 $`M_1,M_0`$ 分别相差至多 $`\Gamma/4`$。其 $`c`$ 边缘与 $`R_D\,dM`$ 相差至多 $`\Gamma`$，其中 $`0\le R_D\le1.36`$。另有 $`|\mathcal S F(c)-m|\le\Gamma`$。

误差按所有模长至多一的测试计算。选

```math
 {\cal B}=\{x:\exists\text{ 素数 }p\mid x,\ 
                                .25001\le\log_Xp\le.49999\}.
```

若 $`M({\cal B})\ge.45,\ M_0({\cal B})\ge.45,\ M_2({\cal B})\ge.36`$，则

```math
                     M|F|\le 200000\Gamma+2300r .                 \tag{R1}
```

这替换一阶对偶稿 §§3–4 的结论。若其余二进正格有同一套误差，可接[带标签四次矩稿 §4](../referee/weighted_fourth.md)的凸函数传播，得

```math
             \max_u M_u |F|
                       \le 29(200000\Gamma+2300r)+250\Delta .      \tag{R2}
```

这里只用了该稿的奇偶传播不等式，不使用四次矩。

## 2　三种单点概率

这里给出所需的初等下界。在 $`\log\log X\ge300`$ 且 $`|M Z_j-t_*|\le\delta`$ 下可直接使用。记 $`L=\log X`$。按[普通计数](explicit_small.md)的素数倒数和分部求和，区间 $`[u,v]\subset[.25,.75]`$ 的两种素数质量

```math
        \sum_{X^u\le p\le X^v}\frac1p,\qquad
        \sum_{X^u\le p\le X^v}\frac{\log_Xp}{p}
```

分别与 $`\log(v/u)`$、$`v-u`$ 相差至多 $`100/L`$。这只用普通稿 §1 的单项估计。固定 $`q`$ 为 $`E_0`$ 标记，$`q<X^{1/4}`$，它不在中段。给定该标记后，余因子在 $`(.01X/q,X/q]`$ 的奇数上均匀。无标记情形就令 $`q=1`$。

取中段的一、二阶容斥。单素标记的余因子倍数比例为 $`1/p+O_*(4q/X)`$。二素数时只对 $`p p'\le X/q`$ 计取整，不满足时项为零。对任一前一素数 $`p`$，后一素数个数至多 $`16X/(q p L)`$，由 $`\vartheta(v)\le4v`$ 得出。候选第一素数的倒数和小于一，所以全部取整费用低于 $`200/L`$。令 $`A=\log(.49999/.25001)`$，得到

```math
                M({\cal B}), M_0({\cal B})
                         \ge A-A^2/2-10^{-4}>.45 .
```

在 $`M_2`$ 里只计下列子集。大素数标记指数 $`u\in[.501,.745]`$，中段素数指数 $`v\in[.251,.999-u]`$。两枚素数积不超过 $`X^{.999}`$，并且 $`u+2\cdot .251>1`$，所以对每个大素数标记不会重复计算中段命中。奇数倍数的取整相对误差至多 $`4X^{-.001}`$。对两个坐标先后用上式和单调函数分部求和，$`M Z_2\le.25`$，故

```math
 M_2({\cal B})
      \ \ge\ 4\int_{.501}^{.745}\log\frac{.999-u}{.251}\,du
                                  -10^{-4}>.376>.36 .
```

这证得全部三个输入，没有单独取窄区间的双小素记录。

## 3　两个尾部

将 $`F`$ 同时变号不改变第 1 节的输入，因此可设 $`a=a_1\ge0`$。定义

```math
     U(x)=(F(x)-a)_+,\qquad V_-(x)=(-F(x)-2a)_+ .
```

这两个函数模长至多一。写 $`U=M U(x),V=M V_-(x)`$，下标 $`j`$ 表示 $`M_j`$ 的均值，横线表示与 $`R_D\,dM`$ 积分。下文边中的第二标签用 $`v`$，以便和 $`V`$ 区分，$`I(x)={\bf1}_{x\in{\cal B}}`$。

中段的每一枚素数都是 $`E_1`$ 标记，并有 $`\log_X p>.25\ge M Z_1`$，所以

```math
 \begin{split}
 M(I|F-a|)&\le180\Gamma,\\
 M_0(I|F-a|)&\le724\Gamma,\qquad
 M_2(I|F-a|)\le543\Gamma .
 \end{split}                                                       \tag{R3}
```

后两项用 $`M Z_j\ge.249`$，$`Z_0\le1`$，$`Z_2\le.75`$。最后一条来自每个标签中大于平方根的素因子至多一枚。

$`\mathcal S`$ 中 $`F(v)`$ 接近 $`a`$，故 $`F(J)`$ 接近 $`-a-F(c)`$。$`\mathcal P'`$ 中 $`F(J)`$ 接近 $`a`$，故 $`F(v)`$ 接近同一个反射值。两次使用 1-Lipschitz 正部，可得

```math
  |U_0-\overline V|,\ |V_0-\overline U|\le184\Gamma,\qquad
  |U_3-V|,\ |V_3-U|\le181\Gamma .                                \tag{R4}
```

例如前者代价为
$`\Gamma/4+2\Gamma+180\Gamma+2\cdot\Gamma/4+\Gamma`$，后者为 $`4\Delta/32+\Delta+180\Gamma`$。特别地

```math
                   U_0\le1.36V+184\Gamma .
```

$`U_1,V_1`$ 都至多 $`180\Gamma`$。因各 $`Z_j`$ 总和逐点不超过一而缺额平均至多 $`8r+4\delta`$，有
$`4U\le32r+16\delta+\sum U_j`$，$`V`$ 亦同。代入 (R4)，得

```math
 \begin{split}
          U_2&\ge4U-2.36V-550\Gamma-32r,\\
          V_2&\ge4V-2.36U-550\Gamma-32r.
 \end{split}                                                       \tag{R5}
```

## 4　一份接近 $`-2a`$ 的子测度

在 $`\mathcal S`$ 中限制 $`J\in{\cal B}`$，把结果投到 $`c`$ 上，记为 $`\sigma`$。由 (R3) 与 $`\mathcal S |s|\le 2\Gamma`$，

```math
 \sigma(1)\ge.45-\Gamma/4,\qquad
                    \sigma(|F+2a|)\le907\Gamma.
```

这里 $`2+180+.5+724+.5=907`$。将 $`\sigma`$ 逐点截到 $`R_D dM`$，即用两者的较小质量，得 $`\rho`$。因为完整 $`c`$ 边缘与 $`R_D dM`$ 的每个指示测试误差至多 $`\Gamma`$，删掉的总量至多 $`\Gamma`$。于是

```math
        0\le\rho\le R_D dM\le1.36dM,\quad
        \rho(1)\ge.45-1.25\Gamma,\quad
                           \rho(|F+2a|)\le907\Gamma .             \tag{R6}
```

若 $`\rho({\cal B})\ge.05`$，在该集合上用 $`3a\le |F-a|+|F+2a|`$，得到 $`.15a\le(907+1.36\cdot180)\Gamma<1152\Gamma`$，故 $`a\le7680\Gamma`$。记 $`T=M|F|,\ w_j=M_j|F|`$。按一阶对偶稿 §4 的三角界，

```math
 w_0\le1.36T+w_1+5\Gamma,\quad w_2\le w_0+6\Delta,\quad
                                w_3\le T+w_1+2\Delta .
```

第二条只用 $`\mathcal P`$ 的双线性界，以 $`\operatorname{sgn} F(v)`$ 乘边和。由 $`w_1\le7860\Gamma`$，

```math
 .07 T\le 8r+4\delta+w_1+2.5\Gamma+2\Delta ,
```

已给 (R1)。

余下 $`\rho({\cal B})<.05`$。令

```math
           u(x)=(1-I(x))\frac{\rho(\{x\})}{1.36M(\{x\})}.
```

则 $`0\le u\le1`$，$`uI=0`$，且

```math
             M u\ge.292,\qquad M(u|F+2a|)\le667\Gamma .          \tag{R7}
```

这里 $`(.40-1.25\Gamma)/1.36>.292`$。$`u`$ 只看一个真实标签，允许用于另一计数族的双线性检验。

## 5　由两个独立标签控制两侧尾部

在 $`\mathcal P`$ 中写 $`z=F(c),\,y=F(v)`$。使用以下逐点不等式

```math
 \begin{split}
 (-z-y-a)_+\ \ge{}&
      I(c)(-y-2a)_+ +u(c)(a-y)_+
                      + I(v)(-z-2a)_+\\
   &-I(c)|z-a|-u(c)|z+2a|-I(v)|y-a|.
 \end{split}                                                       \tag{R8}
```

逐种验证。若 $`I(c)=1,I(v)=0`$，直接以 $`a`$ 代 $`z`$。若两指示均为一，则 $`u=0`$，且两项正尾各不超过同一变量的 $`|F-a|`$，所以右侧非正。若两指示均为零，用
$`(-z-y-a)_+\ge(a-y)_+-|z+2a|`$，再用左侧非负。余下 $`I(c)=0,I(v)=1`$，用

```math
         (-z-y-a)_+\ge(-z-2a)_+-(y-a)_+,\qquad
         u(c)(a-y)_+-|y-a|\le-(y-a)_+ .
```

(R8) 左边与 $`U(J)`$ 的差不超过 $`|s|`$。右侧前三项是两个标签的分离测试，绝对上限分别为 $`1,2,1`$。最后三项费用按 (R3)、(R7) 及单端误差。又

```math
       M_2(a-F)_+=U_2+a-a_2\ge U_2-3\Gamma
```

因为 $`|a_0+a_2|\le6\Delta`$ 和 $`|a_0+a|\le2\Gamma`$。用三个中段单点概率，合计得

```math
                  U_0\ge .45 V_2+.292 U_2+.36 V-1400\Gamma.
                                                                    \tag{R9}
```

这里 $`180+667+543=1390`$，余下最多 $`3\Gamma+4\delta+\Delta+8\Delta/32`$。尤其同一个 $`c`$ 被用于前两项时，$`I(c)`$ 和 $`u(c)`$ 的支撑不交，第三项与它们可能重叠的情形已由 (R8) 处理，不能先把三个事件的概率直接相加。

将 (R5) 代入 (R9)，同时用 $`U_0\le1.36V+184\Gamma`$，便有

```math
        .106 U+.11088V\le1993\Gamma+24r,\qquad
                            U+V\le19000\Gamma+227 r.             \tag{R10}
```

两个正系数分别来自 $`.292\cdot4-.45\cdot2.36`$ 和
$`.45\cdot4-.292\cdot2.36+.36-1.36`$。前一系数控制上尾，后一系数控制下尾。

最后用一个一阶矩消去 $`a`$。由 $`|\mathcal S F(c)-m|\le\Gamma`$、$`|m|\le4\Delta`$ 及 $`c`$ 边缘误差，有 $`|M(R_D F)|\le3\Gamma,\ M R_D\le1+2\Gamma`$。按 (R6)

```math
 \begin{split}
       3a(.45-1.25\Gamma)-907\Gamma
        &\le \rho((a-F)_+)\\
        &\le M(R_D(a-F)_+)\\
        &= aM R_D-M(R_D F)+\overline U
                                \le (1+2\Gamma)a+3\Gamma+1.36U .
 \end{split}
```

故 $`.349 a\le1.36U+910\Gamma`$。用 $`M|F|=2M F_+-m\le 2a+2U+4\Delta`$，再代入 (R10)，得到

```math
              M|F|\le200000\Gamma+2300r .
```

这证明了 (R1)。

## 6　与 46 的接口

在上游给出的归一度数误差 $`40\eta`$、三份正部预算 $`\eta`$ 以及 $`n_X^{-1}\sum F\ge-\eta`$ 下，仍有
$`\mathcal W|s|\le45\eta`$。取 $`\Delta=4096\eta`$，归一后的正格、两大素的单端误差均不超过 $`\Delta/32`$。有 $`|\mu|=|M F|\le4\Delta`$、$`|a_0+a_2|,|a_1+a_3|\le6\Delta`$，同[定量稿 §§4–5](quantitative_dual.md)。若由 [46 (46.0)](../46_flag_coupling.md) 或其它方法得到[一阶对偶稿 (2)](linear_dual.md) 的误差 $`\Gamma`$，并有普通宽段 $`\mathcal S`$ 的边缘、(11) 实格及 $`R_D`$ 边缘误差分别不超过 $`\Gamma/4,\Gamma/4,\Gamma`$，则本稿全部输入都满足。具体核对如下。

* $`\mathcal L`$ 的均值比较给 $`a_2+a_3\le5\Delta`$，故 $`a_0+a_1\ge-17\Delta`$。$`\mathcal S`$ 的均值比较给 $`a_0+a_1\le\eta+4\Delta+\Gamma+2b\le2\Gamma`$，其中 $`b=\Gamma/4`$。
* $`\mathcal S|s|\le2\eta+21\Delta+\Gamma+2b\le 2\Gamma`$。对给定素数和实格的条件符号检验，仍有 $`4\Gamma+2\Gamma+4b\le7\Gamma`$。由[一阶对偶 §2.1](linear_dual.md) 同一格上的倍数计数，前后两步放大到 $`78\Gamma,156\Gamma`$。实格均值的误差 $`2\Gamma+\Gamma+2b+|a_0+a_1|+|m|<6\Gamma`$，故 $`M_1|F-a_1|\le180\Gamma`$。
* 在 $`\mathcal S`$ 的联合结论取 $`G=1`$，即得 $`|\mathcal S F(c)-m|\le\Gamma`$。$`R_D`$ 是一阶对偶稿 §3.1 的非负乘积。在实际用法，它的边缘误差由普通宽段的截断和完整乘积尾部给出。

这些比较把第 1 节的 $`\Delta\le\Gamma/100`$ **一并放宽为 $`\Delta\le\Gamma/50`$** 仍成立。确实 $`2\eta+21\Delta+\Gamma+2b<1.93\Gamma`$，且 $`4\Delta\le.08\Gamma`$。前面 (R4)、(R5)、(R9) 的取整仍有效。$`|m|+2\Gamma\le2.08\Gamma`$，第 5 节的 $`3\Gamma`$ 仍足够。因此后续可以直接使用较宽范围。
