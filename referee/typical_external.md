# 几乎所有二次以下的外加数，临界数量的互不相交搭档

本稿第一部分是不使用任何近期预印本的独立结论。第二部分与 [09 的同一解修复](local_repair.md) 对接，因而和 09 具有相同的附加条件。本文的例外集取决于尺度，可在看到外加集合前固定。即使只要求加入一个数，也不能直接忽略这批例外。

## 1. 结论

**定理 H。** 对充分大的 $`X`$，设 $`100\sqrt X\le Y\le X`$，记 $`D=\sqrt X,\ T=Y/D,\ L=\log X`$。在整数区间 $`[X,2X]`$ 内，除去至多

```math
 O\left(\frac X T L^4(\log L)^{O(1)}\right)+X^{1/2+o(1)}          \tag{1}
```

个整数 $`x`$，其余每个 $`x`$ 都有至少 $`cT`$ 对两两不交的整数搭档 $`a,b`$，其中 $`c>0`$ 为绝对常数，且

```math
 .07Y<a<.13Y,\qquad .24Y<b<.82Y,\qquad xab+1=\square.
```

所有误差界对 $`Y`$ 一致。这里有意允许把根 $`x`$ 的因子分到平方根的两侧，仍保证 $`b`$ 是一个整端。借助这项自由度，下界没有 $`x/\varphi(x)`$ 或约数函数损失。

**推论。** 固定任意 $`1<\lambda<2`$。存在集合

```math
 \mathcal E_N\subset(2N,N^\lambda],\qquad
 |\mathcal E_N|\ll_\lambda N^{3\lambda/2-1}(\log N)^4
                                     (\log\log N)^{O(1)} .        \tag{2}
```

对所有 $`x\in(2N,N^\lambda]\setminus\mathcal E_N`$ 均有 $`\gg N^{1-\lambda/2}`$ 对不交搭档在 $`[N]`$ 内。取绝对常数 $`c_*>0`$ 足够小，若

```math
 U\subseteq[\lfloor N^\lambda\rfloor]\setminus\mathcal E_N,\quad
 3\mid |U|,\qquad k=|U\triangle[N]|+3|\mathcal G|
                            \le c_* N^{1-\lambda/2},
```

其中 $`\mathcal G`$ 为 $`U`$ 中指定的两两不交合法组，则采用 09 的算术输入时，有 $`\mathcal N(U;\mathcal G)=N^{N/6+o(N)}`$ 份含指定组的分法。对 $`3\mid N`$，还有 $`N^{N/6-o(N)}`$ 份原分法，每一份同时适应上述所有修改，实际撤销至多 $`kN^{o(1)}`$ 组。

相应指数对密度为 $`1-O(N^{-\delta})`$ 的外加数集已最优，其中 $`\delta>0`$ 为任意固定常数。事实上，在 $`(N^\lambda/2,N^\lambda]`$ 的素数不可能全被这样的例外集覆盖。选一个允许的素数，按 [local_repair 第 7 节](local_repair.md) 删尽其候选搭档，费用至多 $`N^{1-\lambda/2+o(1)}`$。故若预算指数严格大于 $`1-\lambda/2`$，必有反例。这一论证不判定临界幂上可取的最大常数。

## 2. 把根的小素数部分移到分母

给 $`x\in[X,2X]`$，取

```math
 h=\prod_{2<p\le L}p^{v_p(x)},\qquad x=hn .
```

$`h`$ 是奇数，且 $`(h,n)=1`$。$`n`$ 的所有奇素因子都大于 $`L`$。先删去 $`h>D/L^2`$ 的根，它们至多 $`X^{1/2+o(1)}`$ 个。确实，对每个固定 $`\epsilon>0`$，不超过 $`2X`$ 的这些光滑数的总数至多

```math
 (2X)^\epsilon\prod_{p\le L}(1-p^{-\epsilon})^{-1}
     \le X^{\epsilon+o(1)}
```

（取 $`0<\epsilon<1`$，用 $`\sum_{j\le L}j^{-\epsilon}=O_\epsilon(L^{1-\epsilon})`$）。因 $`\epsilon`$ 可任意小，总数为 $`X^{o(1)}`$。每个被删的 $`h`$ 至多有 $`O(D L^2)`$ 个倍数。这证明了声称的损失。

固定一个 $`h\le D/L^2`$，暂允许 $`n`$ 在 $`[X/h,2X/h]`$ 内任取，先证明平均估计，最后只保留小素因子部分恰为 $`h`$ 的根。令

```math
 \mathcal D_h=\{d\in[D/2,.6D]:d\ \text{奇},\ h\mid d\},\qquad
 \mathcal T_h=[.15hT,.20hT]\cap\mathbb Z,\quad M=|\mathcal T_h|\asymp hT.
```

数满足

```math
       d\in\mathcal D_h,\quad t\in\mathcal T_h,\quad
                         nt\equiv-2\bmod d                       \tag{3}
```

的解。每个解给出

```math
 a=(d/h)t,\qquad b=(nt+2)/d,\qquad xab+1=(nt+1)^2 .
```

由所取区间，$`.075Y\le a\le.12Y,\ .25Y\le b\le.80Y+4/D`$。$`x\ge Y`$，三者互异。注意 $`t`$ 可超过 $`d`$，下文的估计没有要求 $`t\le d`$。

## 3. 含公共因子的分母和一致均方界

记 (3) 的解数为 $`R_h(n)`$。准确的比较主项是

```math
 R_h^0(n)=M\sum_{\substack{d\in\mathcal D_h\\(d,n)=1}}1/d.
```

我们证明

```math
 \sum_{X/h\le n\le2X/h}|R_h(n)-R_h^0(n)|^2
         \ll \frac Xh\,T\,L^4\tau(h)^2 .                         \tag{4}
```

重点是同时使用分母间距中的公共因子 $`h`$ 和主项中的实际互素条件。

对每个奇 $`d`$，(3) 强迫 $`(t,d)=1`$，且 $`n\equiv-2\bar t\bmod d`$。若在模 $`d`$ 的每个单位类上放 $`M/d`$ 的质量，逆元映射再乘 $`-2`$ 后还是同一分布，这正给出 $`R_h^0`$。按既约频率 $`j/q`$ 展开之差，其中 $`q\mid d,\ (j,q)=1`$，允许 $`q=1`$ 的零频率。来自 $`d`$ 的未除以 $`d`$ 的系数为

```math
 E_{d,q}(j)=
 \sum_{u\in(\mathbb Z/q)^\times}
     \left(N_{d,q}(u)-\frac{M\varphi(d)}{d\varphi(q)}\right)e_q(2j\bar u),
```

其中 $`N_{d,q}(u)=\#\{t\in\mathcal T_h:(t,d)=1,\ t\equiv u\bmod q\}`$，$`e_q(t)=\exp(2\pi it/q)`$。对 $`q=1`$ 按只有一类、相位为 1 解释。对固定单位 $`u`$，只需容斥 $`d`$ 中不整除 $`q`$ 的素因子，得到

```math
 |N_{d,q}(u)-M\varphi(d)/(d\varphi(q))|\le\tau(d).
```

两份质量之和至多 $`2M`$。由于 $`q`$ 奇，$`u\mapsto 2\bar u`$ 在单位上单射。由正交性

```math
 \sum_{j\bmod q}|E_{d,q}(j)|^2\le 2qM\tau(d).
```

把同一既约频率的系数相加为 $`E_q(j)=\sum_{d\in\mathcal D_h,\ q\mid d}E_{d,q}(j)/d`$。在每个 $`q`$ 上用柯西及 $`\sum_{d\in\mathcal D_h,q\mid d}1/d\ll1/q`$，得

```math
 \begin{aligned}
 \sum_q\sum_{j\bmod q}^{*}|E_q(j)|^2
 &\ll M\sum_{d\in\mathcal D_h}\tau(d)^2/d\\
 &\ll M\,\tau(h)^2 L^3/h\ll T\tau(h)^2 L^3.
 \end{aligned}
```

末步写 $`d=hv`$，用 $`\tau(hv)\le\tau(h)\tau(v)`$、$`\sum_{v\le Z}\tau(v)^2\ll Z(\log(2Z))^3`$ 及当前 $`v\asymp D/h`$ 的区间。

虽然既约分母 $`q`$ 未必含 $`h`$，但每个既约频率都有一份原表示，分母为某个 $`d\in\mathcal D_h`$。任意不同的两个频率的圆周间距至少

```math
               1/\operatorname{lcm}(d,d')\ge h/(dd')\gg h/X.
```

因此在 $`n`$ 的长度 $`O(X/h)`$ 区间上展开模方，固定频率与其他频率的几何级数内积绝对值之和至多 $`O((X/h)L)`$，由间距排序即得。应用 $`2|zw|\le|z|^2+|w|^2`$ 和上述系数平方和，就得到 (4)。

## 4. 主项下界和重合排除

现在只看小素因子部分恰为 $`h`$ 的根。写 $`d=hv`$。有 $`\gg D/h`$ 个奇数 $`v`$ 位于 $`[D/(2h),.6D/h]`$。其中与 $`n`$ 共享奇素因子的数目至多

```math
 \ll\frac Dh\sum_{p\mid n,\ p>2}\frac1p+\#\{p\mid n:p>2\}
 \ll\frac D{h\log L}+\frac L{\log L}=o(D/h),
```

因为这些素数都大于 $`L`$，且 $`D/h\ge L^2`$。$`(h,n)=1`$，所以 $`R_h^0(n)\gg M/h\gg T`$。按 (4)，令 $`R_h(n)`$ 小于主项一半的根数至多 $`O((X/(hT))L^4\tau(h)^2)`$。求和所需的界为

```math
 \sum_{h:\ P^+(h)\le L}\frac{\tau(h)^2}h
 \le\prod_{p\le L}(1-1/p)^{-4}\ll(\log L)^4.
```

这里 $`h=1`$ 也计入，用欧拉乘积初等上界即可。

**右成员不重复。** 若给定 $`b`$，则 $`db\equiv2\bmod n`$ 且 $`(b,n)\mid2`$。所以 $`d`$ 在模 $`n/(b,n)`$ 的一类里，而 $`n\ge D L^2`$，$`d`$ 唯一，从而 $`t`$ 唯一。即使 $`t>d`$，这条论证也没有改变。

**左成员的冲突总数。** 计给定 $`h`$ 的所有 $`n`$ 上，满足 (3) 的两个不同解且 $`dt=d't'`$ 的有序对总数。必有 $`d\ne d'`$，写

```math
 g=(d,d'),\quad d=g u,\quad d'=g v,\qquad
 (u,v)=1,\quad t=v w,\quad t'=u w .
```

有 $`h\mid g,\ g`$ 奇，且 $`u,v\asymp D/g`$。由 $`n v w\equiv-2\bmod g u,\ n u w\equiv-2\bmod g v`$，第一式乘 $`u`$、第二式乘 $`v`$ 再模 $`g`$ 得 $`g\mid u-v`$。因 $`u\ne v`$，给定 $`u`$ 时 $`v`$ 至多 $`O(D/g^2)`$ 种，这里没有 $`+1`$，因为差是**非零**的 $`g`$ 倍数。故有 $`O(D^2/g^3)`$ 对。每对至多 $`O(hTg/D)`$ 种正整数 $`w`$。有解时两个 $`t`$ 分别为模各自分母的单位，$`n`$ 被定在模 $`\operatorname{lcm}(d,d')`$ 的一类。区间内至多

```math
       O\left(1+\frac{Xg}{hdd'}\right)=O(g/h)
```

个 $`n`$，因 $`g\ge h`$。相乘并对 $`g`$ 求和，得

```math
 \sum_{h\mid g,\ g\le D}
       O\left(\frac{D^2}{g^3}\frac{hTg}{D}\frac gh\right)
                 \ll DT L/h .
```

因此冲突多到足以删掉固定正比例 $`T`$ 个候选的根，在全部 $`h`$ 上合计至多 $`O(D L\log L)`$，因为光滑数倒数和 $`O(\log L)`$。此项由 $`D\le X/T`$ 可被 (1) 吸收。左成员与右成员的区间严格分离。每个重复的左成员只保留一个，删掉的项数不超过有序冲突数。配合主项下界和三类例外即得定理 H。

## 5. 推论及尖锐性

用 $`Y=N`$，将 $`(2N,N^\lambda]`$ 切成二分尺度 $`X`$ 至 $`2X`$，最高端允许截断。因 $`\lambda<2`$，有 $`N/\sqrt X\to\infty`$ 一致成立。把 (1) 的第一项按几何级数相加得 (2)。第二项相加至多 $`N^{\lambda/2+o(1)}`$，由 $`\lambda>1`$ 也可吸收。所有非例外根至少有 $`cN^{1-\lambda/2}`$ 对搭档。该例外集可定义为这些区间中确实达不到该数量的点，或用证明中明确的坏事件。若另用 [命题 A](frequency.md)，还可把 $`\mathcal E_N`$ 限制在 $`N^{46/45-\epsilon}`$ 以上，其中 $`\epsilon>0`$ 固定，前提是 $`\lambda`$ 大于这个下界且留有幂次余量。

按 [local_repair.md 第 7 节](local_repair.md) 先扣指定组，对剩余大于 $`2N`$ 的外加数逐个取一对搭档。每步至多 $`3k`$ 个原标签不可用，取 $`c_*<c/4`$ 可保证总能选到。余下修改仍为 $`O(k)`$。指数 $`1-\lambda/2<1/2`$，故 09 及局部修复的全部结论都能使用，得到推论所述的计数和同时撤销量。上界例子只需 $`(N^\lambda/2,N^\lambda]`$ 的素数定理和约数界，详见该文。

注意当 $`Y`$ 只略大于 $`\sqrt X`$ 时，(1) 可能大于区间长度，不能据此声称任意慢增长的 $`T`$ 也有密度一。对这里每个固定 $`\lambda<2`$，$`T`$ 有固定幂次增长，则 (2) 确实是有幂次节省的例外集。
