# 单大素数族及双小素数族的拆端小集估计

沿用 [双大素数双线性稿](double_large_pair.md) 的记号，在一个固定比例矩形取

```math
   p\asymp S,\quad P\asymp M,\quad q\asymp U,\quad y\asymp Y,
   \qquad S U=K=\sqrt N,\quad M=KU,\quad Y=KS .
```

令 $`N^\delta\ll U,S\ll N^{1/2-\delta}`$，$`L=\log N`$，$`a=pP,b=qy,c=(Py-2)/(pq)`$。这次 $`q`$ 为素数，$`y`$ 为任意整数。分两族。

* 单大素数族中 $`P`$ 为素数，$`p`$ 为任意整数。
* 双小素数族中 $`p`$ 为素数，$`P`$ 为任意整数。此处要求 $`p\ne q`$，例如两素数的指数分别在 $`1/4`$ 两侧并留固定余量。

每个位置单独取概率测度。$`p,q`$ 分别带 $`1/p,1/q`$，$`P,y`$ 按计数，指定为素数的位置再乘该素数的对数，最后各位置各自归一化。以 $`\mathbb E`$ 表示其独立乘积均值。取

```math
      T(F,G)=\mathbb E F(p,P)G(q,y)\ p q\mathbf1_{p q\mid P y-2}.
```

小集估计只需非负上界，故可外乘任何有界局部权和比例截断，并把该上界乘以它们的上确界。

**结论。** 对任意测试 $`F,G`$，单大族满足

```math
 |T(F,G)|\ll_\delta J^2\|F\|_1\|G\|_1
       +(J^{-1/4}+L^{-3})\|F\|_2\|G\|_2,\quad 1\le J\le L^{40}. \tag{1}
```

双小族满足

```math
 |T(F,G)|\le\|F\|_1\|G\|_1+O_\delta(N^{-\delta/3})\|F\|_2\|G\|_2 .
                                                                    \tag{2}
```

常数允许依赖固定矩形相对宽度的正下界。特别地，对密度为 $`\sigma,\theta`$ 的集合 $`E,B`$，单大族在 $`z=\sigma\theta>0`$ 时取 $`J=\min(z^{-2/9},L^{40})`$，有

```math
 T(\mathbf1_E,\mathbf1_B)
           \ll_\delta \sqrt z\,(z^{1/18}+L^{-3}).
```

双小族则由 (2) 得到 $`\sqrt z(\sqrt z+O_\delta(N^{-\delta/3}))`$。若 $`p,q`$ 的矩形重叠但直接限制 $`p\ne q`$，双小族的证明仍然有效。

## 1　单大族的大分母

此时 $`P>p q`$，所以

```math
     p q\mathbf1_{p q\mid P y-2}
       = \sum_{d\mid p q}\sum_{j\bmod d}^{*}
                         e(j y/d)e(-2j\overline P/d).             \tag{3}
```

星号指既约分子，$`e(t)=\exp(2\pi i t)`$。写
$`A_{p,d,j}=\mathbb E_P F(p,P)e(-2j\overline P/d)`$，
$`B_{q,d,j}=\mathbb E_y G(q,y)e(jy/d)`$。
令 $`\mathcal D(p)`$ 为能整除某个 $`p q`$ 的所有不同的 $`d`$。有

```math
   \sum_{d\in\mathcal D(p)}\sum_j^*|A_{p,d,j}|^2
                   \ll_\delta L^2\,\mathbb E_P|F|^2 .
```

确实，去掉分子因子 2 后分母变为 $`d/(d,2)`$，每个既约频率重数有绝对常数上界。固定该新分母，展开平方，因拉马努金和 $`c_d(n)`$ 在 $`n`$ 乘单位时不变，$`\overline P`$ 可精确换成 $`P`$。各新分母两两最小公倍数 $`\ll S U^2=M`$，用 [间距估计 (7) 的对偶式](bulk.md) 即得。对 $`B`$ 同理，交换 $`U,S`$，此时无求逆也不损失素数支撑的一项对数。

令 $`H=L^{40}`$。在 $`d>H`$ 上，依 $`r=d/(d,p)`$ 分两类。当 $`r>H^{1/3}`$ 时，给定 $`p,d`$ 后须 $`r\mid q`$，事件概率 $`\ll L/H^{1/3}`$。当 $`r\le H^{1/3}`$ 时，给定 $`q,d`$ 后须 $`d\mid p v`$ 对某个 $`v\le H^{1/3}`$ 成立，事件概率 $`\ll\sum_{v\le H^{1/3}}v/d\ll H^{-1/3}`$。以两侧大筛界作柯西，所得双线性贡献

```math
    \ll_\delta L^{5/2}H^{-1/6}\|F\|_2\|G\|_2
               \ll_\delta L^{-3}\|F\|_2\|G\|_2 .
```

## 2　单大族的小分母

因 $`q>H`$ 是素数，$`d\le H`$ 时 $`d\mid p q`$ 等价于 $`d\mid p`$。对 $`J<d\le H`$，(3) 的双线性贡献按 $`d,j`$ 用柯西。$`G`$ 侧满足

```math
 \sum_{d\le H}\sum_j^*|\mathbb E_q B_{q,d,j}|^2\ll\|G\|_2^2,
```

因为 $`y`$ 是任意整数，分母至多 $`H`$ 的频率间距 $`\ge H^{-2}`$，而 $`H^2 L=o(Y)`$。$`F`$ 侧先用 $`d\mid p`$ 的概率 $`\ll1/d`$，得

```math
 \sum_{J<d\le H}\sum_j^*
      |\mathbb E_p \mathbf1_{d\mid p}A_{p,d,j}|^2
 \ll \mathbb E_p\sum_{J<d\le H}\frac1d\sum_j^* |A_{p,d,j}|^2.      \tag{4}
```

将分母改为 $`d'=d/(d,2)`$，并用求逆保持平方和，将右侧的内和改为
$`\sum_{i\bmod d'}^*|\mathbb E_P F(p,P)e(iP/d')|^2`$，至多损失常数。

这里可精确区分素数支撑上的各乘法导子。记 $`a_{p,\chi}=\mathbb E_P F(p,P)\chi(P)`$，则

```math
 \sum_{i\bmod d'}^*|\mathbb E_P F(p,P)e(iP/d')|^2
    =
 \sum_{\substack{f r=d'\\(f,r)=1}}
       \frac f{\varphi(f)}\frac{\mu^2(r)}{\varphi(r)}
                 \sum_{\chi\bmod f}^{*}|a_{p,\chi}|^2 .             \tag{5}
```

事实上，将左侧展开得 $`c_{d'}(P-P')`$。在 $`\ell^k\parallel d',k\ge2`$ 处，拉马努金和为

```math
    \ell^k\mathbf1_{P\equiv P'\bmod\ell^k}
     -\ell^{k-1}\mathbf1_{P\equiv P'\bmod\ell^{k-1}},
```

即本原乘法特征和乘 $`\ell/(\ell-1)`$。$`k=1`$ 时还多出 $`1/(\ell-1)`$ 的平凡项。逐素数相乘即得 (5)。

因 $`d'>J/2`$，可用 $`1/d'\ll J^{-1/2}/\sqrt{d'}`$。故 (4) 的右端至多为

```math
 O\left(
 J^{-1/2}\sup_f\frac{\sqrt f}{\varphi(f)}
 \sum_{r\ge1}\frac{\mu^2(r)}{\sqrt r\varphi(r)}\
 \mathbb E_p\sum_{f\le H}\sum_{\chi\bmod f}^*|a_{p,\chi}|^2
 \right).
```

上确界有限，级数按欧拉乘积收敛。最后的平方和至多 $`(1+o(1))\|F\|_2^2`$，由 [Siegel–Walfisz 定理](https://arxiv.org/pdf/2108.10878#page=3) 给出的本原特征近正交性可得，详见 [双大素数双线性稿第 4 节](double_large_pair.md)。开根号后便有 $`J^{-1/4}`$ 的节省。余下 $`d\le J`$ 直接按频率个数估计，得到 (1)。

## 3　双小族

这里 $`p,q`$ 是不同奇素数。先把 $`F`$ 在 $`p\mid P`$ 时取零，此举不改变左侧且不增大任何范数。有解时还必须 $`q\nmid P`$。在 (3) 中保留该限制，分母只能取 $`1,p,q,pq`$。分母 1 的贡献绝对值至多 $`\|F\|_1\|G\|_1`$。

对 $`d=p`$，在固定 $`p,q`$ 后有

```math
  \sum_j^*\left|\mathbb E_P F(p,P)\mathbf1_{q\nmid P}
                                 e(-2j\overline P/p)\right|^2
          \ll \mathbb E_P|F|^2 .
```

这由求逆保持本原平方和及全部加法频率的正交性可知，$`M\gg p`$。另一侧固定 $`q`$，对 $`p`$ 按其素数权平均，因 $`p`$ 各点概率 $`\ll L/S`$，不同分母间距 $`\gg S^{-2}`$，且 $`S^2 L=o(Y)`$，得到

```math
   \mathbb E_p\sum_j^*|B_{q,p,j}|^2
             \ll (L/S)\mathbb E_y|G|^2 .
```

此处及下文在平均中只保留 $`p\ne q`$ 的项。由柯西得到 $`O(\sqrt{L/S})\|F\|_2\|G\|_2`$。

对 $`d=q,pq`$，固定 $`q`$ 时，分母均整除某个 $`p q`$，两两最小公倍数 $`\ll U S^2=Y`$。当 $`d=q`$ 时，按 $`p`$ 平均保持这一组系数的平方和。当 $`d=p q`$ 时，可以直接把平均放大成 $`p`$ 的总和。故两者的 $`G`$ 侧合计平方均值为 $`O(L)\|G\|_2^2`$。

在 $`F`$ 侧固定 $`p`$，所有 $`d=q,pq`$ 的分母互异。每个分母的本原频率平方和先用求逆不变性，换回加法系数

```math
        \mathbb E_P F(p,P)\mathbf1_{q\nmid P}e(jP/d).
```

把指示写成 $`1-\mathbf1_{q\mid P}`$。第一项用间距估计，因分母两两最小公倍数 $`\ll S U^2=M`$，各 $`q`$ 及分子的平方**总和**至多 $`O(L)\mathbb E_P|F|^2`$。第二项对每个分母用全频率正交性，以 $`M\gg d`$ 得上界 $`O(1)\mathbb E_P|F|^2\mathbf1_{q\mid P}`$，这里指示在期望之内。对 $`q`$ 相加时，每个 $`P`$ 有至多 $`O_\delta(1)`$ 个所取范围内的素因子。故平方总和上界仍成立。再将 $`q`$ 的素数概率 $`\ll L/U`$ 乘回，得到 $`F`$ 侧合计平方均值 $`O_\delta(L^2/U)\|F\|_2^2`$。

最后用柯西，两项总计为

```math
       \ll_\delta(\sqrt{L/S}+L^{3/2}/\sqrt U)
                        \|F\|_2\|G\|_2,
```

这就证明了 (2)。若预先限定 $`p\nmid P,q\nmid y`$，则分母 1 的交叉限制 $`q\nmid P`$ 亦可去掉，代价 $`\ll_\delta\sqrt{L/U}\|F\|_2\|G\|_2`$，由每个 $`P`$ 只含常数个该尺度素因子及柯西即得。

**双小族的绝对误差。** 若两段素数区间分离，直接得到

```math
       |T(F,G)-(\mathbb EF)(\mathbb EG)|
           \ll_\delta N^{-\delta/3}\|F\|_2\|G\|_2 .               \tag{6}
```

事实上可先把 $`F`$ 在 $`p\mid P`$ 的位置、$`G`$ 在 $`q\mid y`$ 的位置取零，原来的带整除条件的项一律不变。两个独立主项的差，按这些事件的边缘概率和柯西不等式，至多为 $`O(S^{-1/2}+U^{-1/2})\|F\|_2\|G\|_2`$。再用上段分母 1 的估计及非主部分的双线性绝对值界即可。合并到 $`F`$ 或 $`G`$ 内的标签实区间、奇偶限制和只看本端的任意有界测试均允许，外层用固定比例包围矩形。特别地，在固定 $`p`$ 下，若第一项对 $`P`$ 的和为零，则独立主项为零。

## 4　如何使用

这些结论控制指定两拆端间的交叉质量。一个真实标签 $`v`$ 有至多 $`1/\delta+O(1)`$ 个 $`>N^\delta`$ 的素因子，因而在固定块内由拆端参数计数转成标签集大小至多损失固定常数。每个拆端参数的概率均与 $`L/N`$ 同阶。对任意 $`o(N/L)`$ 大小的两个真实集合，若一个集合不大于另一个，那么同块内同时经过它们的边权是较大集合基数的 $`o(1)`$ 倍，权重的实变量归一化与 [近满覆盖稿 (7)](../analytic/near-perfect.md) 相同。对大于该尺度的稀疏集，需要逐块研究其在素因子指数上的投影。以上估计没有控制指定整端和拆端的交叉质量。
