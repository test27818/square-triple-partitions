# 宽标记带下的有效素数、主弧与端点范数

本稿直接按 [effective_primes](effective_primes.md)、[effective_major](effective_major.md) 的有限不等式重新估计。采用它们列出的显式素数零点区和整数指数和。长尺度由实际区间规定，**不要求 $`10^6\le L^{.005}`$**。

## 1　可直接代入

设

```math
 \begin{gathered}
  L=\log x,\quad t=\log L\ge500,\quad
     Z=\exp(L^{.38}),\quad V(Z)=\prod_{p\le Z}(1-1/p),\\
  M,N\ge x^{1/4},\quad 10^{-8}x\le Z_0=MN\le10^8x .
 \end{gathered}                                                   \tag{1}
```

这里 $`H_{\rm det}=10^6`$ 若出现，只是上游对实际尺度的标签，本稿不使用它。实际 $`M,N`$ 自动小于 $`x^2`$。令 $`K\ge1`$，所用素数带为 $`[\exp(m_i),\exp(2m_i)]`$，规定

```math
 \boxed{\qquad
       m_-:=m_1\ge10^{10}t,\qquad
      10^{14} t\le m_+:=m_K\le L^{.36},\qquad
                              m_{i+1}\ge2m_i .
       \qquad}                                                   \tag{2}
```

相邻带的公共端点只分给一边。因而 $`m_-\ge5\cdot10^{15}t,\ m_+\ge10^{17}t`$ 的版本直接在内。这里可以把两项下限制得更低，是因为本稿只负责主弧，不负责根替换、坏位置及记忆相异性。

用 [effective_major §1](effective_major.md) 的函数 $`\eta,\psi`$，同样取移位 $`s=1,\pm2`$。主弧参数取

```math
 120\le A_0\le3000,\quad 11\le C\le3100,\quad
           1\le E\le400,\qquad P_0=100+A_0+C+E .
```

实际可取 $`A_0=3000,\ C=3100,\ E=80`$，此时 $`P_0=6280`$，六素数用途的分段幂 $`P_{\rm cut}=300P_0=1884000`$。

在下列两种用法下，对每个非空标记积倍长块 $`T`$，[根平均稿](../absorb/root_effective.md)第 1 节所定义的主弧比较量都满足

```math
                   |\mathcal Q_T^{\rm maj}|
                       \le xT L^{-E-2}.                         \tag{3}
```

带积的倒数归一化沿用 $`v_0=\prod_i V_i^{-1},\ V_i=\sum_{p\text{ 在带 }i}1/p`$。分母 $`\le L^{A_0}`$，半径 $`2L^{A_0}/T`$。以下系数均按计数测度，分别在 $`[M,2M]`$、$`[N,2N]`$。

* **大素数替换。** 令

```math
      \nu(m)=\frac{\mathbf1_{P^-(m)>Z}}{V(Z)},\qquad
      \nu^\sharp(m)=\nu(m)(1-\chi_*(m)m^{\beta_*-1})
```

其中 $`\chi_*`$ 按 §2 保留相应实例外，没有时权就是 $`\nu`$。取

```math
  \alpha_m=\mathbf1_I(m)m^{iv}
     \big(\mathbf1_{m\ {\rm prime}}-\nu^\sharp(m)/\log m\big),
    \quad |v|\le L^{11},\qquad |\beta_n|\le1 .
```

$`I`$ 可为首段的任意子区间，$`\beta_n`$ 不要求避开带内素数。则

```math
   \|\alpha\|_2\|\beta\|_2\le \sqrt{Z_0}L^{-.49},\qquad
   \|\alpha\|_\infty\|\beta\|_\infty\le2 .                       \tag{4}
```

所以可在允许任意给定第一系数的小弧命题中取二范数指数零。也可先把 $`\alpha`$ 乘 $`L^{.49}`$，用指数零，再把小弧结果乘回 $`L^{-.98}`$。这最后一步以小弧命题对放大后的上确界仍适用为前提。

* **六素投影。** 采用 [effective_major §1](effective_major.md) 的第二种长系数假设，$`\alpha`$ 支撑于无 $`\le Z`$ 素因子的整数，$`|\alpha|,|\beta|\le L^C`$。固定其余因子后有一枚素数变量在长尺度 $`[Y,2Y]`$ 的一个子段内，$`x^{10^{-4}}\le Y\le x^2`$，其余元组数乘 $`Y`$ 之和至多 $`10^{20}M`$。第二系数需对每一分段的各模 $`d\le L^{A_0}`$ 的各类求和为零，分段长度至多 $`10 N L^{-300P_0}`$。采用[更新的稀疏稿 §4.1](../absorb/effective_11.md)的计数及普通正交残差时，有

```math
    \|\alpha\|_2\|\beta\|_2\le \sqrt{Z_0} L^{-3.3}\sqrt{\sigma},
      \qquad
    \|\alpha\|_\infty\|\beta\|_\infty\le L^{A_0+3}.              \tag{5}
```

$`\sigma`$ 是 $`F(n)=\mathbf1_S(n)n/\varphi(n)`$ 的支撑比例 $`|S|/X`$，$`x=X^{3/2}`$。使用这一条只需给定网格和分解数的上界，不用该稿控制其余稀疏损失的 $`t`$ 门槛。若 $`\sigma\ge L^{-40}`$，可以在小弧中将 $`\alpha`$ 放大 $`L^{3.3}/\sqrt\sigma`$，上确界乘积仍不超过 $`L^{A_0+27}`$。此时须在主弧中仍用未放大系数的实际六素分解。

## 2　素数定理和代入范围

[有效素数稿 (2)、(4)](effective_primes.md) 对

```math
      L^{-.19}/100\le\delta\le1/2,\quad
                   1\le A\le10^9,\quad 1\le B\le10^8
```

下的 $`x^\delta\le Y\le x^2`$、模数 $`d\le L^B`$ 及 $`|u|\le x^4`$ 成立，精度为 $`Y L^{-A}`$。该两式本身不涉及 $`Z`$。

代入 $`D_*=10^5(A+B+30)/\delta`$，即使把精度提高两阶仍有

```math
        \log D_*\le38+.19t,\qquad
 3\log D_*+4\log\log D_*
             \le114+.57t+4\log(38+.19t)<t .
```

末式在 500 已成立，此后左侧斜率小于一。特别地，积分主项与唯一性证明完全沿用原稿 §§2–4 中列出的显式估计。

在同一个 $`x`$ 及全部需要的固定模上先确定至多一枚本原非主实特征 $`\chi_*`$。若它的导子 $`r_*\le L^{1.4}`$，则

```math
    y^{\beta_*-1}
      \le \exp(-L^{.11}/(200 t^2))
      < L^{-10^{10}}\qquad(y\ge x^\delta).
```

用了 $`1-\beta_*\ge1/(\sqrt{r_*}\log^2r_*)`$ 和 $`e^{.11t}>2\cdot10^{12}t^3`$。因此低于此门槛的修正可以并入误差，只须先以 $`A+2`$ 计算。本文只在原子测度和主弧需要时约定这个选择。若希望保留更小导子的原例外公式也可以，原稿的高频估计仍直接成立。

真正用在 $`\alpha`$ 上的修正只须保留 $`r_*\le L^{A_0}`$ 的特征。若另有一份需要更大模数的固定类计数，可把其例外积分单列。对使用同一份 $`\nu^\sharp`$ 和同一范围模数的计算，不容许暗中换成不同特征。在较大导子的修正也要留在粗糙权中时，只要它与测试特征的模数均不超过这一份 $`L^B`$，下一节即适用。

## 3　把粗糙门槛改为 $`\exp(L^{.38})`$

不能照搬旧式 $`e\log(1+\log Z)`$ 的粗略上界来断言 $`V(Z)^{-1}\le L`$，因为 $`.38e>1`$。这里直接改用阶乘估计。对 $`v\ge2`$，

```math
 \sum_{p\le v}\frac{\log p}{p}
 \le\frac{\log(\lfloor v\rfloor!)+\vartheta(v)}{v}
                   \le \log v+4 .
```

第一式由 $`\sum_{p\le v}\lfloor v/p\rfloor\log p\le\log(\lfloor v\rfloor!)`$，第二式用 [effective_major §2](effective_major.md) 的 $`\vartheta(v)\le4v`$。置 $`s=1+1/\log Z`$，则

```math
   \sum_{p\le Z}\frac1p
     \le \log\zeta(s)+\frac1{\log Z}\sum_{p\le Z}\frac{\log p}p
     \le \log(1+\log Z)+1+\frac4{\log Z}.
```

因 $`1-e^{-v}\le v`$，第一步是在 $`\sum p^{-s}`$ 上补回差额。高次幂的对数项不超过
$`\sum_{j\ge2}1/(j(j-1))=1`$，所以

```math
        V(Z)^{-1}\le L^{.39},\qquad
  \prod_{p\le Z}(1+1/p)\le L^{.39},\qquad
                 \sum_{p\le Z}1/p\le .39t.                     \tag{6}
```

末步只用 $`\log(1+e^{.38t})+2+4e^{-.38t}<.39t`$，在 (1) 有余量。

**低频。** 置 $`P'=A+B+30,\ j=2\lceil50P't\rceil`$。在本稿数值范围有

```math
 \log(j+1)<.07t,\quad
 Z^{j+1}\le \exp(L^{.45}),\quad
  (j+1)L^{.38}+2Bt\le\delta L/4,\qquad L^B<Z .
```

对第一个式子只须检查 $`\log(1.2\cdot10^{11}t)<.07t`$。第三个式子右侧至少 $`L^{.81}/400`$。其它式子直接由 $`t=500`$ 后的单调性得到。故 [effective_primes §5.1](effective_primes.md) 的相邻两阶容斥对任意特征 $`\xi`$（模数 $`d'\le L^{2B}`$ 且其素因子都不超过 $`Z`$）仍给

```math
 \left|\sum_{n\in I'}\nu(n)\xi(n)
                   -|I'|\mathbf1_{\xi\ {\rm principal}}\right|
                                 \le Y L^{-10P'} ,              \tag{7}
```

其中 $`I'\subset[Y,2Y]`$，$`x^\delta\le Y\le x^2`$。明确地，与原稿相同的相对误差上界

```math
 4 L\left[\left(\frac{.39e\,t}{j}\right)^j+
                       \frac{(1+d')Z^j}Y\right]
```

已小于 $`L^{-10P'}`$。第一项也控制相邻截断多项式与真指示之间的绝对误差均值。将 $`\xi`$ 取为 $`\chi`$ 或 $`\chi\chi_*`$，每个乘积特征的导出模至多 $`L^{2B}`$，每个素因子至多 $`L^B<Z`$。当 $`|u|\le L^{A+10}`$ 时，分部求和至多多付 $`10(1+|u|)`$，仍足以给出两个相同主积分。

**高频。** 上述截断的每个筛因子 $`d''`$ 满足 $`Y/(d'd'')\ge x^{\delta/2}`$，所以可用 [effective_primes (13)](effective_primes.md)。对全体类计数时类数抵消 $`1/d'`$，再用 (6) 中的绝对倒数和。对 $`|u|>L^{A+10}`$ 且 $`\le x^4`$，两份粗糙多项式之和的相对上界可取

```math
       2L^{-10P'}+1000L^2\big(|u|^{-1}
                                 +\exp(-\delta^3 L/10^5)\big).
```

由于 $`\delta^3 L\ge L^{.43}/10^6\ge10^6 P't`$，该项合并素数积分仍足够。故长尺度上同时有

```math
 \left|\sum_{n\in I'}
        ((\log n)\mathbf1_{n\ {\rm prime}}-\nu^\sharp(n))
                       \chi(n)n^{iu}\right|\le 2 Y L^{-A},
          \qquad |u|\le x^4,\qquad \operatorname{mod}(\chi)\le L^B .
                                                                  \tag{8}
```

在此式中要求保留 $`L^B`$ 以内未按 §2 忽略的那一枚例外；只取主弧时直接令 $`B=A_0`$。分部求和除掉 $`\log n`$，费用至多 $`4Y L^{-A}/\log Y`$。

**额外容斥长度。** 后续整端投影若另取
$`j'=2\lceil10^5\cdot3001\,t\rceil`$，同样有
$`Z^{j'+1}<\exp(L^{.45})`$。若只须 $`j'=2\lceil t^2\rceil`$，则在 $`t\ge500`$ 有 $`Z^{j'+1}\le\exp(L^{.42})`$。约数位置的次数变化必须与这一处同步，不能继续写 $`Z^{j'+1}\le\exp(L^{.36})`$。

## 4　主弧分离、标记频率和大值区间

记 $`B_1=20P_0,\ B_2=120P_0,\ P_{\rm cut}=300P_0,\ S_0=L^{B_1}`$。
由 (2) 及 [effective_major §2](effective_major.md) 的素数倒数和估计，

```math
 \tfrac14\le V_i\le8,\qquad K\le 1+.36t/\log2,\qquad
              m_+-\log4\le\log T\le4m_+ .
```

若需要 $`1/2\le V_i\le1`$，可按[六素数显式稿 (5)](../absorb/six_effective.md)取
$`|V_i-\log2|\le5/m_i`$，包括分开相邻端点所需的微小放宽。每个标记素数大于 $`L^{A_0}`$，且
$`2L^{.36}< L^{.38}`$ 故小于 $`Z`$。标记积本身在这里不要求小于 $`Z`$。若另处需要，$`\log A\le4L^{.36}<L^{.38}`$ 也成立。

首先核查[旧主弧 §2](effective_major.md) 及其 [Mellin 微元](../../bulk/shift_review.md) 的尺度条件。由 $`\log T\ge m_+-\log4`$ 可知半径 $`2L^{A_0}/T`$ 的弧两两不交，且 $`Z_0\le10^8x`$ 使

```math
              8Z_0 S_0<x^{1.1},\qquad
                         5Z_0S_0+L^{11}<x^4 .
```

弧数、特征、两普通类和实权截断采用旧主弧 §2 的上界。该节 (3)–(4) 的导数计算及平方系数和只要求 $`t\ge100`$、$`M,N`$ 在 (1) 区间。带积多项式的上界四只用 $`\sum_A v_0/A=1`$ 及 $`A\le4T`$，不随最大带移动。

因此以 $`Z_0T`$ 归一后的尾界仍为 $`L^{-30P_0}`$。剩余部分中，抽出最大带的一枚素数，取倍长子段 $`P\le p<2P`$。由

```math
                 m_+/2\le\log P\le2m_+,\qquad
                 4L^{.36}<4L ,
```

这种子段数至多 $`4L`$。Mellin 分离、除去其余标记及 $`1/V_K`$ 的二范数总放大不超过 $`L^{11P_0}`$。故只需在 $`|u|\le2Z_0S_0`$ 上证明

```math
   \int |R(u)\mathcal A(u)\mathcal B(u)|^2\,du
                            \le L^{-100P_0},\qquad
    R(u)=P^{-1}\sum_{p}b_p p^{iu},\quad |b_p|\le1 ,             \tag{9}
```

其中 $`\mathcal A,\mathcal B`$ 是旧主弧稿的两条归一化长 Dirichlet 多项式。这里的 $`b_p`$ 可包括分离时的全部额外平移与特征，不要求其平移参数在素数定理范围内。

取 $`D_1=100P_0`$，令 $`\mathcal I`$ 是与 $`|R|>L^{-D_1}`$ 的上述频率相交的整数单位区间。取 $`T'=8Z_0 S_0,\ j=\lfloor\log T'/\log(2P)\rfloor`$。有 $`1\le j\le3L/m_+`$。旧主弧稿第 3 节的 $`R^j`$ 比较给

```math
 |\mathcal I|\le 10^4T' L^4 L^{2D_1j} j!(2/P)^j .
```

由 $`\log T'-j\log P\le\log(2P)+j\log2`$ 得

```math
       \log|\mathcal I|
       \le 10m_++1000P_0 L t/m_+\le L/10^7 .                  \tag{10}
```

末式因 $`10m_+\le10 L^{.36}`$、$`P_0\le6600`$ 及
$`1000P_0 t/m_+\le6.6\cdot10^{-8}`$。

在每个闭单位区间内取 $`\mathcal B`$ 的最大值点，按区间左端模三分组。若频率差 $`\Delta\ne0`$，给定一组时 $`|\Delta|\ge1`$。直接用 [effective_primes (13)](effective_primes.md) 的 $`\delta=1/4`$，在完整的整数支撑段计算 Gram 元素，除以 $`N`$ 后至多

```math
          \frac{200}{|\Delta|}+
                        200\exp(-L/6400000).
```

这是使用实际 $`N\ge x^{1/4}`$ 的关键。第二项乘 (10) 的区间个数小于一，不需要原 $`H_{\rm det}^3`$ 的余量。第一项在每行按距离求调和和，加上对角元仍至多 $`10^4L`$。由第二长系数的平方和至多 $`2N L^{2C}`$，得

```math
          \sum_{I\in\mathcal I}\sup_{u\in I}
                         |\mathcal B(u)|^2\le L^{2C+3}.           \tag{11}
```

在 $`|R|\le L^{-D_1}`$ 处，(9) 由旧主弧稿 (4) 给出 $`6L^{-2D_1+4C+8+B_1}\le L^{-170P_0}`$。在大值处，取 (8) 的
$`A=110P_0,\ B=A_0,\ \delta=10^{-4}`$。第一种长系数在全部积分频率上满足
$`|\mathcal A(u)|\le L^{-100P_0}`$，因为 $`|u+v|<x^4`$。第二种长系数在 $`|u|\ge L^{B_2}`$ 也满足该界，由素数公式直接对一枚素数求和，频率已超过 $`L^{A+2}`$，另付 $`10^{20}`$ 的元组总量。代入 (11)，$`|R|\le2`$ 使该部分不超过 $`4L^{-200P_0+2C+3}`$。

第二种用途余下 $`|u|\le L^{B_2}`$，在每一个投影段与每一个普通剩余类上减去 $`n^{iu}`$ 的一个端点值，则

```math
             |\mathcal B(u)|\le20 L^{C+B_2-P_{\rm cut}}.
```

积分至多 $`2\cdot10^4 L^{4C+3B_2-2P_{\rm cut}}\le L^{-230P_0}`$。三项相加得 (9)。放回标记部分、两长系数的柯西、实频率积分及弧与模类，旧主弧稿 §2 给出的剩余损失至多 $`L^{22P_0+45P_0}`$。因此截断内部分至多 $`Z_0 T L^{-15P_0}`$。连同尾项，$`2\cdot 10^8L^{-15P_0}<L^{-E-2}`$，证得 (3)。

## 5　实际端点

由 (7) 取主特征可得 $`\sum_{m\sim M}\nu(m)\le2M`$。用 (6) 及 $`\pi(2M)\le18M/\log M`$，

```math
 \frac1M\|\alpha\|_2^2
        \le\frac{36}{\log M}+
                    \frac{16L^{.39}}{(\log M)^2}
        \le144L^{-1}+256L^{-1.61}.
```

由于 $`\|\beta\|_2^2\le2N`$，在 $`t\ge500`$ 时 $`288+512L^{-.61}\le L^{.02}`$，得到 (4)。上确界由 $`2L^{.39}/\log M<1`$。这里是否带第一长系数的虚幂无影响。若第二条长系数本身是 $`\log P`$ 乘素数指示，先除以 $`L`$ 后使用。此时还有 $`\|\beta\|_2^2\le 4N/L`$，因为带对数的素数总量至多 $`4N`$，而 $`\log(2N)\le L`$。因此双大素替换实际可取

```math
       \boxed{\quad\|\alpha\|_2\|\beta\|_2
                              \le\sqrt{Z_0} L^{-.99}.\quad}      \tag{12}
```

所有这些界同时允许第二长系数另乘任一模长至多一的因子。

**双大素不必先除以 $`L`$。** 允许

```math
 \beta_n=\mathbf1_{n\ {\rm prime}}\,b_n(\log n)/3,
                           \qquad |b_n|\le1 .                  \tag{13}
```

在此变体中直接使用 (3)，因为 [effective_major §1](effective_major.md) 第一种用途的第二长系数允许 $`L^C`$ 上界。(4) 的单大素用法不变，双大素在 (13) 下用

```math
       \|\alpha\|_2\|\beta\|_2\le\sqrt{Z_0},
            \qquad \|\alpha\|_\infty\|\beta\|_\infty \le L .
```

确实由 §2 的主特征公式，$`\sum_{p\in[M,2M]}\log p\le1.01M`$，在 $`N`$ 上也一样。因粗糙修正非负，

```math
 \|\alpha\|_2^2\le
  \frac{1.01M}{\log M}+
              \frac{8M L^{.39}}{(\log M)^2}
              \le 4.1M/L,\qquad
 \|\beta\|_2^2\le1.01 NL/9 .
```

两者乘积小于 $`Z_0`$。故另取分母 20 的版本更有余量。在仅允许 $`|\beta|\le1`$ 的**黑箱**二次矩入口，仍须先令分母为 $`L`$ 再使用。该小节是直接对允许计数二范数和上确界的物理长矩及主弧分别调用。

对六素数投影，按 [effective_11 §4.1](../absorb/effective_11.md) 的实际数值，$`Z_0\ge x/8192`$，第一系数上确界 $`\le3000^6`$，总和 $`\le1.3\cdot10^8\sqrt X/(\log X)^7`$。这里粗糙因子和六素数本身都大于 $`Z`$，只需
$`.00008\log X>L^{.38}`$。对 $`n\le X`$，把 $`n/\varphi(n)`$ 的素因子按 $`p\le L`$ 与其余分开。前者按 $`\sum_{p\le L}1/p\le e\log(1+\log L)`$，后者不同素数至多 $`L/t`$ 枚，故

```math
                 n/\varphi(n)\le e^2(1+t)^e\le L^{.04}.
```

正交残差 $`\beta`$ 的二范数至多 $`L^{.04}\sqrt{|S|}`$。所以 (5) 平方后只须

```math
       8192\cdot3000^6\cdot1.3\cdot10^8(3/2)^7\le L^{.32},
```

这在 $`t\ge500`$ 成立。投影频率数至多 $`2L^{2A_0}`$，各段长度至少 $`X/(1000L^{P_{\rm cut}})`$，Gram 行和余量 $`2000L^{4A_0+P_{\rm cut}}/X<1/2`$，故上确界乘积仍可取 $`L^{A_0+3}`$。第一枚素数的最低尺度与其余五素及粗糙因子的区间计数完全不因 $`Z`$ 改变。标记位的 $`A`$ 或 $`1/v_I`$ 均在共同商的外权里，不进入 (5)。

## 6　供放宽上沿后的后续计算核对

* $`\log A\le4L^{.36}`$ 给实际 $`\eta(A/T)`$ 非空的倍长尺度至多 $`8L^{.36}`$ 个。不能拿旧的 $`8L^{.19}`$ 计费。
* $`Z^{j+1}`$ 按 §3 的实际上界使用。若重做 [compact_degree (C5)](../analytic/compact_degree.md)，以 $`L^{.45}`$ 替换原来的 $`L^{.36}`$ 即可覆盖同一截断，仍有

```math
           L^{10^8}\exp(10L^{.45})<X^{1/(10^4H)}
                       \qquad(H\le L^{.19},\quad t\ge500).
```

  此处 $`H`$ 才表示外部指数端点精度。
* 在单次选中带的参数下只要 $`m_i\ge10^{10}t`$，所有标记均大于 $`L^{10^8}`$。若实际还需与某一更大周期比较，须另核。理论共同周期只用于有限模型和帕塞瓦尔，不须小于标记素数本身。
* 本稿没有重证小弧物理迹的阈值，也不要求 $`t=500`$ 时已能容纳其他模块或全部备用带。
