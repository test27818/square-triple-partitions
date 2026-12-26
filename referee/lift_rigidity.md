# 低于二次高度时，原升步的全部公共数对

这是对[重新分解升步](balanced_lift.md)的反证检查。会出现一个额外的减号族，所以仅分析原公式的一个乘积并不充分。加入这个族后，保留 $`r\ge2`$ 的重分解仍被完全限制。

## 定理 E

令 $`X\to\infty,\ X\le x\le2X,\ 1\le k=X^{o(1)}`$ 为整数，取

```math
 m=kx+1,\qquad z=k^2x+2k,\qquad m^2=xz+1 .
```

固定 $`\eta>0`$。假定正整数 $`P,Q`$ 满足

```math
 cX\le P,Q\le X^{2-\eta},\qquad
 1+xPQ=u^2,\qquad 1+zPQ=v^2                              \tag{1}
```

其中 $`c>0`$ 固定。则对充分大的 $`X`$，

1. 存在 $`\epsilon\in\{1,-1\}`$，使

```math
   \boxed{PQ=4m(m+\epsilon x)(z+\epsilon m).}             \tag{2}
```

   $`k=1`$ 时只有正号；$`k\ge2`$ 时两种乘积都满足平方条件。这里没有预设 $`x,z`$ 必须整除平方根的一侧。
2. 如果两组都至少有两个整端，即各自 $`r\ge2`$，则交换 $`P,Q`$ 的顺序后必有

```math
     \boxed{P=2d(m+\epsilon x),\quad Q=2e(z+\epsilon m),
                  \qquad de=m.}                           \tag{3}
```

   反过来 (3) 一定给两个平方及指定的两名整端，成为合法组还须各组三个数互异。
3. 所以这些端点的升步满足 $`\max(P,Q)\gg X^{3/2}`$，即使允许 $`r=1`$ 也成立。若要求 $`r\ge2`$ 且高度 $`X^{3/2+o(1)}`$，则 $`kx+1`$ 必有 $`X^{1/2+o(1)}`$ 大小的约数。允许上界 $`X^{2-\eta}`$ 时，两个分因子都要至少 $`X^{\eta-o(1)}`$。

## 证明

写 $`D=PQ`$，取 $`u,v>0`$。用 $`m^2-xz=1`$ 递降一次，令

```math
 u'=mu-xv,\qquad v'=mv-zu .
```

这里 $`D\ge c^2X^2\gg z`$，故二者均正。例如

```math
 m^2u^2-x^2v^2=xD+xz+1-x^2>0,\qquad
 m^2v^2-z^2u^2=zD+xz+1-z^2>0 .
```

直接展开

```math
 u'^2=1+xD',\qquad v'^2=1+zD',\qquad
 D'=(1+2xz)D+x+z-2muv\in\mathbb Z_{\ge0}.
```

用有理化式

```math
 u'=\frac{xD+xz+1-x^2}{mu+xv}\ll\sqrt{D/z}
 \quad\Longrightarrow\quad D'\ll D/(xz)\ll X^{2-2\eta}.       \tag{4}
```

逆变换为 $`u=mu'+xv',\ v=zu'+mv'`$。若 $`D'=0`$，则 $`u'=v'=1`$，给 $`D=x+z+2m=X^{1+o(1)}`$，与下界矛盾。

先排除 $`1\le D'\le x`$。记

```math
 v'^2-k^2u'^2=2kD'+1-k^2 .                                \tag{5}
```

右侧非零，因为若为零则 $`k\mid1`$，进而 $`D'=0`$。若为正，则由 $`D'\le x`$ 有 $`u'>D'`$，故右侧 $`\le2kD'<2ku'+1`$，小于下一平方的间距。若为负，模长小于 $`k^2`$，而 $`u'\ge\sqrt x`$，故 $`k^2<2ku'-1`$，也小于前一平方的间距。于是 $`D'>x`$。

此时 $`v'>ku'`$。置 $`r_0=v'-ku'\ge1`$，由 (5)

```math
 r_0\le D'/u'\le\sqrt{D'/x}\ll X^{1/2-\eta},
 \qquad D'=r_0u'+c_1,\qquad c_1=\frac{r_0^2+k^2-1}{2k}\in\mathbb Z_{>0}.
```

取 $`s=u'-r_0 x`$。由 $`u'^2=1+xD'`$，

```math
 s u'=1+x c_1,\qquad x(r_0s-c_1)+s^2=1 .               \tag{6}
```

第一式给

```math
 0<s\le (1+xc_1)/\sqrt{xD'}
     \ll 1+\sqrt{D'/x}+k=o(\sqrt x).
```

第二式给 $`s^2\equiv1\bmod x`$。现在只能 $`s=1`$，且 $`c_1=r_0`$。所以 $`(r_0-k)^2=1`$，即 $`r_0=k+\epsilon`$，减号必须 $`k\ge2`$。从而

```math
 u'=m+\epsilon x,\quad
 v'=ku'+r_0=z+\epsilon m,\quad D'=x+z+2\epsilon m .
```

反代得

```math
 u=2m(m+\epsilon x)-1,\qquad v=2m(z+\epsilon m)-\epsilon .
```

令 $`F=m+\epsilon x,\ G=z+\epsilon m`$。由

```math
 mF-1=xG,\qquad mG-\epsilon=zF
```

可知 $`D=4mFG`$，且两种符号都满足平方恒等式。这证明第一点。

现在两组原端点 $`x,z`$ 已自动是整端，因为 $`u-1=2xG,\ v-\epsilon=2zF`$。有

```math
 (x,mF)=1,\qquad (z,mG)=1,\qquad (F,G)=1 ,
```

最后一条由 $`mF-1=xG`$ 得出。任一辅助数 $`L\in\{P,Q\}`$ 若整除 $`u-1=2xG`$，则 $`L\mid(4mFG,2xG)=2G`$。若整除 $`v-\epsilon=2zF`$，同理 $`L\mid2F`$。但 $`F,G=X^{1+o(1)}`$，且 $`D\gg X^3`$ 给 $`P,Q\gg X^{1+\eta}`$，两种情况都不可能。所以两组的第二整端分别要整除

```math
 u+1=2mF,\qquad v+\epsilon=2mG.
```

同一数整除两者就会整除 $`2m`$，也不可能。不妨 $`P\mid2mF,\ Q\mid2mG`$。由 $`PQ=4mFG`$，直接有 $`2G\mid Q,\ 2F\mid P`$，不需要额外的奇偶性假设。写 $`P=2Fd,\ Q=2Ge`$ 即得 (3)。反向代入上述四个平方根加减一的式子即可。最后的高度结论由 $`F,G,m=X^{1+o(1)}`$、$`F,G,m\gg X`$ 和 (2)、(3) 直接得到。

## 无限障碍和适用范围

取 $`x=p-1,\ z=p+1`$，其中 $`p`$ 遍历趋于无穷的奇素数。这里 $`k=1,m=p`$，(3) 中必有一个分因子为 $`p`$，故至少一个辅助数 $`\gg x^2`$。因此**逐个修补每一次原地加二**不可能在保留 $`r\ge2`$ 时达到任意固定次二次高度 $`X^{2-\eta}`$。这不是小数值的偶然失效。也没有证明无限多个 $`x`$ 不能经其他邻居绕行。

若放松至 $`r\ge1`$，则 (3) 即使在 $`X^{3/2+o(1)}`$ 高度也会失效。令 $`t\ge3`$ 遍历奇数，取

```math
 k=1,\quad m=(t^2+1)/2,\quad x=m-1,\quad z=m+1,\quad
 F=t^2,\quad G=t^2+2,\quad P=2mt,\quad Q=2tG .
```

两辅助数互异，均为 $`\asymp x^{3/2}`$，且 $`PQ=4mFG`$。第一组的 $`P\mid2mF`$，第二组中 $`P,Q`$ 均不整除 $`2mG`$，因 $`t\nmid G,\ t\nmid m`$，也都不整除 $`2zF`$，因 $`(m,zF)=(G,zF)=1`$。所以第二组恰一个整端，不能按 (3) 分配。

定理 E 不限制分叉交换、不同端点公式、低于 $`cX`$ 的辅助标签，或横跨很多幂次的 $`k`$。它给出的 $`3/2`$ 是上述受限公共数对的下界，不是原题或通用交换的下界。
