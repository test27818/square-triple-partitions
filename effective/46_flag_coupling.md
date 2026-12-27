# 46　把所有小素数方向合成一次条件平均

采用[一阶对偶](tensor/linear_dual.md)的列记号，沿用[定量对偶](tensor/quantitative_dual.md)中的 $`M,M_j,\mathcal P,\mathcal S`$。目标是对任意绝对值至多一的实函数 $`F,G`$ 估计 $`\mathcal S[F(c)G(p,P)]-M(F)M_1(G)`$。这里改换取绝对值的次序，先记录一个标签被哪些小奇素数整除，按这些信息决定一个共同的符号，在另一张表中使用同一符号。这样不需要原来控制所有方向的四次矩。

## 1　假设与结论

写 $`\ell=\log X,\ I=(.01X,X],\ \alpha=.01,\lambda=.99,\ n=|I|,\ K=\sqrt X`$。假设 $`\log\ell\ge500`$，$`H`$ 是整数，$`95\le h=\log H\le110.01`$，取奇素数校正上限 $`R=H`$。取 $`D\le H,\ D\ge10^{10}`$，标记区间 $`[r,1/4-r]`$，$`1/H\le r<10^{-6}`$。记 $`Q`$ 为不超过 $`D`$ 的所有奇素数的积。本文中 $`d`$ 都是 $`Q`$ 的约数，$`d\mid v`$ 的和也只在这些约数里取。令

```math
 \mathcal A(v)=\{l:l\text{ 为素数},\,l\mid Q,\,l\mid v\},\qquad
 \chi_d(c)=\prod_{l\mid d}({\bf1}_{l\mid c}-{\bf1}_{l\nmid c}/(l-1)).
```

$`\mu(d)`$ 表示莫比乌斯函数，$`\chi_1=1`$。奇素数的完整核有精确等式

```math
 C(c,v)=\sum_{d\mid v}\mu(d)\chi_d(c)
      ={\bf1}_{(c,v,Q)=1}\prod_{l\in\mathcal A(v)}\frac l{l-1}.
                                                               \tag{46.1}
```

设主族的全奇格 $`\mathcal P=\mathcal P_{OO}`$（$`q,P`$ 素，$`V=pP,\ J=qy,\ Py=pqc+2`$）。$`\mathcal S`$ 是双小素族（$`p,q`$ 素）。用 $`s=F(c)+F(V)+F(J)`$，$`|F|\le1`$。假设

* $`\mathcal P`$ 在 $`(c,V)`$ 上对两个绝对值至多一的实函数的乘积与 $`M\otimes M_2`$ 的误差至多 $`H^{-4}`$，且满足下节 (46.2)；
* 双小素的[公式 (10)](tensor/quantitative_dual.md)误差为 $`b`$。

那么对 $`|G|\le1`$，可取

```math
 \left|\mathcal S[F(c)G(p,P)]-M(F)M_1(G)\right|
    \le b+2400\,\mathcal P |s|
                   + 4\cdot10^6(2+\log D)/D+10H^{-1} .                \tag{46.0}
```

数字取松。这个估计关于 $`\mathcal P|s|`$ 是线性的。

## 2　需要多保留的一个指标

对任意有界实函数 $`|B|,|G_0|\le1`$ 与 $`1<d\le D`$，

```math
 \left|\mathcal P[{\bf1}_{d\mid V}\chi_d(c)G_0(J) B(p)]\right|
                                                    \le H^{-2}. \tag{46.2}
```

这一步见[固定余因子的输出消去](bulk/joint_degree.md) §5。这里要注意乘子 $`B`$ 只读 $`p`$。由于大素数 $`P>H`$，它能读出 $`V`$ 的全部 $`\mathcal A(V)`$。处理普通小分母时不把 $`p`$ 换成均匀类，不需求解整个 $`Q`$ 上的素数计数问题。

其算术原因可以直接看到。设 $`l\mid d,\ l^e`$ 是计数中使用的相应素数幂。给定 $`p,q`$，有 $`l\mid p`$，所以 $`2+pqc`$ 是单位且恒等于 $`2\bmod l`$。对 $`P\bmod l^e`$ 的单位类求平均时，$`P\mapsto (2+pqc)/P`$ 是置换。即使带上可能的本原实特征，该奇素数处的因子也只读 $`P\bmod l`$，因而对给定输出 $`y`$ 等于该因子在 $`2/y`$ 上的值。此处奇素局部权为一，最后 $`\chi_l(c)`$ 平均为零。其它素数处由中国剩余定理分开。大分母及含 $`q`$ 的分母只在固定 $`p`$ 后作大筛和三角不等式，故同样允许保留 $`B(p)`$。

## 3　两个使用大周期的初等估计

**读整除指示的标签。** 对任意只读 $`\mathcal A(v)`$ 的函数 $`U(v)`$，$`|U|\le D`$，有

```math
                           |M_1 U-M_2 U|\le H^{-3}.
```

两者均是以实际素数标记作正权平均。固定素数标记后，它超过 $`D`$，余因子在长至少 $`.4 X^{1/4}`$ 的区间上取奇数。整除指示与余因子的相同，模 $`Q`$ 的一整个周期枚举全部类。每个总平均相对同一周期均值误差至多 $`10 D Q X^{-1/4}`$。因为 $`Q\le e^{4D}`$，这已足够。

**全奇格的核尾。** 写 $`C_D(c,v)=\sum_{d\mid v,\, d\le D}\mu(d)\chi_d(c)`$。有

```math
                     \mathcal P|C-C_D|
                    \le 10^6(2+\log D)/D + H^{-3}.                \tag{46.3}
```

证明时只在自由的整数轴上使用大周期。固定 $`V=pP,q`$，$`P`$ 在此段为 $`V`$ 中唯一的大素数。$`V`$ 奇，$`p`$ 不小于 $`X^{1/4}`$ 的固定正常数倍，$`P\ge X^{1/2+r}/200>\max(p,q)`$。$`c`$ 沿模 $`P`$ 的一类取奇数。令 $`Q_H`$ 为至 $`H`$ 的全体奇素数之积。该级数每 $`Q_H`$ 个位置枚举一次所有类。设 $`W`$ 为主族的奇素局部权，则

```math
 \mathbb E_{c\bmod Q_H} W\!\!\sum_{\substack{d\mid p\\d>D}}|\chi_d(c)|
                         = B(p):=\sum_{\substack{d\mid p\\d>D}}\frac{\tau(d)}d .
```

$`l\mid p`$ 时对应权为一，$`|\chi_l|`$ 均值为 $`2/l`$。其它素数上给定 $`p,q,P`$ 对 $`c`$ 平均的权为一，见[短展开 §5.1](analytic/short_local.md)。

设 $`A=V/X,B'=J/X,C'=c/X`$。上述级数可换成 $`B(p)\,dc/(2P)`$，保留单调实权 $`4\sqrt{AB'C'}/\lambda^2`$。每个 $`q`$ 的取整误差至多 $`100 H Q_H 2^D`$，因 $`W\le H`$。由 $`q\le20K/p`$，乘 $`\log q`$ 求和除 $`K`$ 后，每个 $`V`$ 的误差至多 $`10^5 H Q_H 2^D/p<H^{-5}`$。全奇格二进权另取 $`3/2`$，标记权另乘 $`\log_X P`$。

直接放宽实权至 5，用 $`\sum_{q\le20K/p}\log q\le80K/p`$，每个 $`V`$ 的主量在全奇格归一以前至多

```math
        300\frac X{pP} B(p)\log_X P\le30000B(p)\log_X P.
```

固定大素数 $`P`$，放开 $`p`$ 的奇性，按倍数个数得

```math
 \sum_{p\le X/P}B(p)
       \le\frac XP\sum_{d>D}\frac{\tau(d)}{d^2}
       \le\frac XP\frac{2(2+\log D)}D .
```

再用 $`\sum_{P\le X}\log_X P/P\le1+5/\ell`$ 和全奇格分母 $`\ge.18X`$，即得 (46.3)。这里没有逐个 $`d\mid Q`$ 调用大模数素数定理。

## 4　只用一个符号

令 $`U(v)=\sum_{1<d\le D,\,d\mid v}\mu(d)M(F\chi_d)`$。取 $`\psi(v)=\operatorname{sgn} U(v)`$，它只读 $`\mathcal A(v)`$。由两张标记概率的比较，$`M_1|U|\le M_2(\psi U)+H^{-3}`$。在右侧展开并用假设的双线性估计，

```math
 \left|M_2(\psi U)-\mathcal P[\psi(V)(C_D(c,V)-1)F(c)]\right|
                                   \le D H^{-4}.
```

同样的测试乘 $`F(V)`$ 时每项主量含 $`M\chi_d`$，绝对值至多 $`3d/X`$。乘 $`F(J)`$ 时因全奇格中 $`\psi(V)=\psi(p)`$，每项由 (46.2) 控制。因此

```math
    M_1|U|\le\left|\mathcal P[\psi(V)(C_D(c,V)-1)s]\right|+4/H .
```

此时才换回完整互素核。按[普通计数 §1](tensor/explicit_small.md)的乘积上界，

```math
            |C(c,V)-1|\le\max\{1,61(1+\log D)/3\}<2400 .
```

由 $`|s|\le3`$，换核的费用至多三倍 (46.3)。最后在双小素 (10) 中把 $`d=1`$ 以外的项合并，所得恰为 $`M_1(G U)`$，绝对值至多 $`M_1|U|`$。得 (46.0)。

约数和中的莫比乌斯符号是这一步的要点。若对每个 $`d`$ 单付绝对值，就无法用 (46.1) 的乘积上界。能够传递共同符号，是因为在投影的低频消去之前始终保留了 $`p`$ 本身。
