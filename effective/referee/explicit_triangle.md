# 08 第 2 节的显式对称记录权

本文所有对数均为自然对数。给出两套可直接复核的常数。第 1 至 4 节用收窄到倍长单元的新权，保底条件为 $`\log X\ge10^{20}`$；第 5 节保持 [triangle_rows.md](../../referee/triangle_rows.md) 的原权、原区间、原反演，给出显式误差。只用 [explicit_inverse.md](explicit_inverse.md) 的初等矩形引理。这里不估算 07 与弱极限对偶检验的其他部分。

## 1. 倍长单元版本

设 $`V=(X/100,X]\cap\mathbb Z,\ L=\log X,\ \ell=\log L`$。仍记 $`O,L_2,H`$ 为奇数、恰有一个因子 2、4 的倍数三个状态（下标 $`L_2`$ 用以区别对数）。对每个 $`v`$ 取 $`\iota(v)`$ 为此状态，记

```math
 U=\begin{pmatrix}5/4&1/2&1\\1/2&1/2&1\\1&1&0\end{pmatrix},\quad
 K=\begin{pmatrix}5/8&1/8&1/4\\1/4&1/4&1/2\\1/2&1/2&0\end{pmatrix},
 \quad
 F(v)=\prod_{2<p\mid v}\frac{p-1}{p-2},\quad
 C=\prod_{p>2}\frac{p(p-2)}{(p-1)^2}.
```

这里乘积指标 $`p`$ 均指素数。将 $`(X/100,X]`$ 切为七段 $`J=(cX,c'X]`$，端点除以 $`X`$ 依次为

```math
                .01,\ .02,\ .04,\ .08,\ .16,\ .32,\ .64,\ 1 .
```

每段 $`c'\le2c,\ c'-c\ge 9c/16,\ x/|J|\le25/9`$ 对 $`x\in J`$ 成立。保留有序记录

```math
 x,b\in J,\quad d,t\in\mathbb Z_{>0},\quad bd-xt=2s,\quad s=\pm1,
 \qquad
 u=\frac{c\sqrt X\,d}{x},\quad v=\frac{c\sqrt X\,t}{b},
 \quad u,v\in[1/9,4/9].
```

令 $`\Delta=1/3`$。新权定义为

```math
             \boxed{\omega_*=\frac{c\sqrt X}{2\Delta |J|}
                          U_{\iota(x),\iota(b)}\,C F(x)F(b).}     \tag{1}
```

其余记录给零权。这里 $`|J|=(c'-c)X`$ 是实长度，不是整数个数。变换 $`(x,b,d,t,s)\mapsto(b,x,t,d,-s)`$ 完全对称。第三标号 $`a=dt=uvxb/(c^2X)`$ 落在 $`[X/81,64X/81]\subset V`$，且 $`d,t\ge\sqrt X/9>2`$。因此三标号自动互异，$`xab+1=(xt+s)^2`$。

**显式结论。** 对 $`L\ge10^{20}`$ 有

1. 每个 $`x`$ 的记录行和在 $`[1-.00034,1+.00034]`$ 内，且

```math
             \sum_{\text{行 }x}\omega_*F(b)\le2.107,\qquad
             \sum_{\text{行 }x}\omega_*\frac b{\varphi(b)}\le4.214 .
```

2. 每个 $`x`$ 至少有 .068 的行质量满足 $`b\equiv x\bmod2,\ F(b)\le4,\ u,v\in[.115,.22]`$。在这个子集令 $`w=(x+b)/2`$，两条新记录 $`(x,w,2d,t+d,s),(b,w,2t,t+d,-s)`$ 均符合 (1)。若 $`F(x)\le4`$，原权各不超过新权的 10 倍。
3. 每条记录 $`\omega_*\le 220\ell^2/\sqrt X\le L^3/\sqrt X`$，每个无序三元组对应至多 12 条记录。对全部实向量 $`h`$，

```math
      \mathcal R_*(h)=\sum_{\rm rec}\omega_* |h(x)+h(b)|
           \ge\frac{\|h\|_1}{410},\qquad
      \sum_V h\le -\frac1{1200}\|h\|_1+
                                    \sum_{\rm rec}\omega_*(h(x)+h(b))_+ .
                                                                    \tag{2}
```

   末式可直接代入 08 第 3 节。这里只需逐点行误差小于绝对值余量的一半，无须让它在具体门槛处恰为零。

## 2. 矩形的算术常数

以下先取 $`L\ge10^{12}`$。记 $`\Phi_o(x)=\prod_{p>2,p\mid x}(1-1/p)`$，则 $`1/2\le C\le1`$，因为奇素数的乘积下界可用全部整数 $`n\ge2`$ 的 $`\prod(1-1/n^2)=1/2`$。并有

```math
 C F(x)\Phi_o(x)\le1,\qquad
 b/\varphi(b)\le2F(b).
```

取截断 $`Z_1=L^2`$。在 $`F(b)^j`$ 中只保留 $`p\le Z_1`$ 记为 $`F_0(b)^j`$，这里 $`j=1,2`$。由 [显式逆元稿 (6)](explicit_inverse.md)，

```math
 \prod_{2<p\le Z_1}\frac{p-1}{p-2}
 \le \prod_{p\le Z_1}(1-1/p)^{-1}
 \le(1+2\ell)\exp(1+3/\ell)\le7\ell .
```

因 $`b\le X`$ 至多有 $`L/\log2`$ 个不同素因子，$`F(b)^j/F_0(b)^j\le\exp(jL/((L^2-2)\log2))\le1+4/L`$。同理 $`F(x)\le8\ell`$。将 $`F_0(b)^j`$ 展开为 $`r\mid b`$ 的奇无平方因子和。系数非负，总和至多 $`(7\ell)^j`$。

固定 $`x,s`$ 与状态集合 $`\mathcal J\subseteq\{O,L_2,H\}`$。给 $`d`$ 区间 $`I\subset[1,20\sqrt X]`$、$`b`$ 区间 $`J'\subset(X/100,X]`$，先不限制 $`a`$。记

```math
 S_j(I,J')=\sum_{\substack{d\in I,\ b\in J'\\bd\equiv2s\bmod x\\
                 \iota(b)\in\mathcal J}}U_{i,\iota(b)}\,C F(x) F(b)^j,
               \qquad i=\iota(x).
```

主项中令

```math
  H_{i,\mathcal J}=\sum_{v\in\mathcal J} K_{iv},\qquad
  M_1(x)=1,\quad
  M_2(x)=\prod_{\substack{p>2\\p\nmid x}}
             \left(1+\frac1{(p-1)(p-2)}\right)\le 2 .
```

最后一个界来自
$`\sum_{m\ge1}1/((2m)(2m-1))=\log2`$。则

```math
 \begin{split}
 \left|S_j(I,J')-\frac{|I||J'|}{x}H_{i,\mathcal J}M_j(x)\right|
 &\le (1+4/L)(7\ell)^j\!
  \left[180\,D_i |I|\sqrt{\ell/L}
                +1000\,E_i\,8\ell\sqrt X/L^2\right]\\
 &\quad+\frac{10}{L}\frac{|I||J'|}{x}H_{i,\mathcal J} M_j(x).
 \end{split}                                                       \tag{3}
```

通用可取 $`D_i=4,\ E_i=6`$。若取全部状态或取与根同奇偶两种检验，则可同时用 $`D_i=5/2,\ E_i=4`$。

**局部计数和常数核验。** 固定 $`r`$ 后，若 $`(r,x)>1`$ 则无解。写 $`q=2^\sigma r,\ G=(q,x),\ \sigma=0,1,2`$。若 $`G\nmid2`$ 也无解。对 $`h\mid(2/G,x/G)`$，取 $`d=hu,\ b=qv,\ M=x/(Gh)`$，恰有

```math
             (u,M)=1,\quad v\equiv(2s/(Gh))\overline{q/G}\bar u\bmod M .
```

$`M\ge X/200`$。用 [显式逆元稿 (4)](explicit_inverse.md)；若 $`I/h`$ 的左端低于 1，按正整数前缀取整，误差可并入该稿最后一步的 $`X^{.11}`$ 余量，本稿实际应用的两个端点均大于 1。三列分别对应不限制、要求偶、要求 4 的倍数。主项系数（抽去 $`|I||J'|\Phi_o(x)/(xr)`$）为

```math
 \begin{pmatrix}1&1/2&1/4\\3/2&1&1/2\\1&1/2&0\end{pmatrix}.
```

相邻列相减再乘 $`U`$ 就是 $`K`$。对每列的首项误差，$`\sum_h \Phi(x/(Gh))/h\le\Phi_o(x)`$。例如 $`\sigma=0,\ 2\parallel x`$ 时是 $`1/2+1/2=1`$ 倍，$`4\mid x`$ 时是 $`1/2+1/4=3/4`$ 倍。第二项误差中 $`h`$ 个数至多依次为 $`2,1,1`$。对给定 $`\mathcal J`$，写 $`c_j=U_{ij}\mathbf1_{j\in\mathcal J}`$，在此小段以 $`j`$ 表示三个状态。合并三列的绝对系数为

```math
 |c_O|,\quad |c_{L_2}-c_O|,\quad |c_H-c_{L_2}|.
```

$`D_i`$ 取三者之和，$`E_i`$ 在此基础上再加第一项即可。直接代入矩阵得到上述各通用界。截断主项的奇素乘积逐项恢复：对 $`p\mid x`$，$`C F(x)\Phi_o(x)`$ 在此位等于一；对 $`p\nmid x`$，局部因子为

```math
 \frac{p(p-2)}{(p-1)^2}
       \left[1+\frac{((p-1)/(p-2))^j-1}p\right].
```

$`j=1,2`$ 恰得上列两个 $`M_j`$。截断剩余的主项相对差至多 $`5/L^2`$，因 $`p>Z_1`$ 时括号与 1 相差至多 $`3/p^2`$，且 $`\sum_{n>Z_1}1/n^2\le 1/(Z_1-1)`$。这和 $`F(b)^j`$ 的相对误差给出 (3)。

## 3. 新权的矩形误差与三角

对 $`I_0\subset[1/9,4/9]`$ 为一个闭区间，长 $`\Delta_0`$，先仅要求 $`u\in I_0`$，即 $`d\in x I_0/(c\sqrt X)`$，再要求 $`v\in I_0`$。二者相差

```math
                |u-v|=\frac{2c\sqrt X}{xb}\le200 X^{-3/2}.
```

第二项要求只在第一个区间两端共至多四个整数 $`d`$ 上产生差异。每个固定 $`d`$，$`b`$ 在模 $`x/(d,x)`$ 的一类中，其中 $`(d,x)\mid2`$，故在 $`J`$ 中至多三个。相应代价至多 $`24\cdot 220\ell^2 (8\ell)^{j-1}/\sqrt X`$，包括两符号。

对全类和同奇偶两种 $`\mathcal J`$，将 (3) 乘 $`c\sqrt X/(2\Delta|J|)`$，对两符号求和。由 $`x/|J|\le25/9,\ cX/|J|\le16/9,\ \Delta_0\le\Delta=1/3`$，可得

```math
 \left|\sum_{\substack{\text{行 }x,\ u,v\in I_0\\ \iota(b)\in\mathcal J}}
           \omega_* F(b)^{j-1}
       -\frac{\Delta_0}{\Delta} H_{i,\mathcal J}M_j(x)\right|
 \le E_j^*(L),                                                    \tag{4}
```

其中可取

```math
 E_j^*(L)=1500(7\ell)^j\sqrt{\ell/L}
             +50000(8\ell)^{j+1}/L^2+1000/L .
```

例如首项根据 (3) 只需 $`180\cdot(5/2)\cdot(25/9)(1+4/L)<1500`$。逐项记录上界由 $`cX/|J|\le16/9,\ U\le5/4,\ F\le8\ell`$ 得到。代 $`L=10^{20}`$，

```math
 E_1^*<.000329<.00034,\qquad E_2^*<.106<.107 .
```

其后各项均递减。取整个 $`I_0`$ 与全类即得行和及矩。取 $`I_0=[.115,.22]`$ 与同奇偶状态，预测质量 $`p=(.105/\Delta)H_{i,\mathcal J}\ge.1575`$。限制到 $`F(b)\le4`$ 后，因 $`F\ge1`$ 且超标时 $`F-1>3`$，剩余质量至少

```math
               p-.00034-\frac{p+.107+.00034}{3}>.068 .
```

用全类和整个区间同理，行上 $`F(b)\le4`$ 的总质量至少 .62。

当 $`b\equiv x\bmod2`$，$`w=(x+b)/2`$ 是 $`J`$ 中整数。两条新记录的相应两个归一化参数为

```math
 (2u,\ (xu+bv)/w),\qquad (2v,\ (xu+bv)/w).
```

都在 $`[.23,.44]^2\subset[1/9,4/9]^2`$。各自的行列式分别为 $`2s,-2s`$，故原权和新权的非零二进因子之比至多 $`5/2`$。因 $`F(w)\ge1`$，原 $`x,b`$ 都满足 $`F\le4`$ 时，两次权比均至多 10。这一步使用同一单元，两个新权的实位因子与原权完全相等。

## 4. 与 08 严格负余量的接口

称 $`F(x)\le4`$ 为普通。由三角不等式
$`2|h(x)|\le |h(x)+h(b)|+|h(x)+h(w)|+|h(b)+h(w)|`$，两种新记录分别单射，故

```math
         \sum_{\rm 普通}|h|\le\frac{1+10+10}{2\cdot.068}
                                    \mathcal R_*(h).
```

其他点每行至少 .62 权重通向普通点，列和上界 $`1+.00034`$。相加给

```math
 \|h\|_1\le
 \left(\frac1{.62}+\left(1+\frac{1+.00034}{.62}\right)
                             \frac{21}{.136}\right)\mathcal R_*(h)
                   <410\mathcal R_*(h).
```

由 $`2z_+=|z|+z`$ 和对称性，

```math
 \sum_V h\le\sum_{\rm rec}\omega_*(h(x)+h(b))_+
       -\left(\frac1{820}-.00034\right)\|h\|_1,
```

括号大于 $`1/1200`$。因此 (2) 成立。对任意固定端点顺序和符号，$`d`$ 在模 $`x/(x,b)`$ 的一个类内且长度 $`<x/2`$，至多一解。三名标号的六种排列与两符号合计至多 12 个原像。于是 08 所用的三角附加点交数与真实边的正部测试均可接入新权。

## 5. 保持原权时的全显式误差

若必须保持 [triangle_rows.md](../../referee/triangle_rows.md) 的全区间原权、并检验任意实子区间 $`I,J\subset (X/100,X]`$，固定任一状态集 $`\mathcal J`$ 并对两符号求和，仍有

```math
 \left|\sum_{\substack{\text{原行 }x,\ a\in I,\ b\in J\\
                         \iota(b)\in\mathcal J}}\omega F(b)^{j-1}
       -\frac{|I||J|}{(.99X)^2}H_{i,\mathcal J}M_j(x)\right|
 \le E_j^{\rm old}(L),
```

```math
 E_j^{\rm old}(L)=5000(7\ell)^j\sqrt{\ell/L}
                     +10^6(7\ell)^j\ell/L+200/L
                       \qquad (j=1,2).                            \tag{5}
```

单独固定一个符号时主项和误差各减半。在固定 $`b`$ 状态内，若要求原稿对 $`b/\varphi(b)`$ 的条件均值上界，直接用 $`b/\varphi(b)\le2F(b)`$。以下推导不需要对任意细小区间假设相对误差。

**单向分片。** 真实 $`a=(d^2b-2sd)/x`$ 的条件使 $`.09\sqrt x\le d\le10.01\sqrt x`$，因 $`db\ge.01X`$ 且 $`a`$ 在原区间。用比例 $`1+1/L`$ 把此段切成至多 $`6L`$ 片。每片上 $`b\in J,\ a\in I`$ 可用在所有 $`d`$ 上允许的 $`b`$ 区间之交及并作内外矩形，端点可用开闭区间。对外矩形取必要的闭包。并确为一个区间或空集，因为两个未截到 $`J`$ 前的边界是连续的且逐点有序。片内 $`d`$ 变成 $`d'`$ 时

```math
 a(d',b)= (d'/d)^2 a(d,b)
               + (2sd/x)\big((d'/d)^2-d'/d\big).
```

因此内外差只在离 $`I`$ 两端不超过 $`3X/L`$ 的条带中，实位主量损失至多 $`12X|J|/L`$ 乘常规密度。即使区间退化成单点也可用空内矩形。这种分片只付一层网格。

实际权的实因子为 $`\sqrt{db(db-2s)}/n^2`$，$`n=|V|`$。它与 $`db/n^2`$ 的比相差不超过 $`10^5 X^{-3/2}`$，因有关 $`d\ge.09\sqrt x,\ b\ge X/100`$。对外矩形中全部 $`d,b`$ 先用权 $`db/n^2`$。用 $`d=\int_0^\infty\mathbf1_{d>u}du`$ 和 $`b`$ 的相同表示式，(3) 仍适用。带 $`|I_d|`$ 的第一误差项在某片 $`I_d`$ 上变为

```math
          n^{-2}\int_{I_d}d\,dd\ \sup b .
```

它在全部片相加时不需乘 $`6L`$。事实上外矩形上
$`b\le\min(X,(1+4/L)xX/d^2)`$，积分到 $`10.01\sqrt x`$ 得总和至多

```math
 \frac{xX}{n^2}\big(1/2+(1+4/L)\log(10.01)\big)<3 .
```

(3) 的第二误差项只需乘 $`\sup db/n^2\le 1.1/\sqrt X`$，此项付 $`6L`$ 片。两符号合计第一项系数不超过 $`2\cdot3\cdot180\cdot4(1+4/L)<5000`$，第二项系数不超过 $`2\cdot1.1\cdot6\cdot1000\cdot6\cdot8(1+4/L)<10^6`$。原权与 $`db/n^2`$ 的相对差仍在这两个系数的余量内。

最后实变换 $`\partial a/\partial d=2(db-s)/x`$，所以主积分与理想的 $`da\,db/(2n^2)`$ 相差相对量至多 $`10^5 X^{-3/2}`$。两符号相加，连同 (3) 主项的 $`10/L`$、边界条带、用 $`.99X`$ 代 $`n`$ 的误差，合计不超过 $`200/L`$。这证明 (5)。

**原区间数值例。** 取 $`L\ge10^{29}`$ 时，(5) 给 $`E_1^{\rm old}<6.1\cdot10^{-8},\ E_2^{\rm old}<2.9\cdot10^{-5}`$。[原行稿 (14)](../../referee/triangle_rows.md) 的三角区域预测质量至少 $`1/9801`$。沿用 $`F\le4`$ 的筛选，留下质量至少

```math
  \frac2{3\cdot9801}-\frac43\cdot 6.1\cdot10^{-8}
                              -\frac{2.9\cdot10^{-5}}3
             >.000058 .
```

原权的两项实因子比为 $`\sqrt{ba/(wa_1)}`$ 和 $`\sqrt{xa/(wa_2)}`$，由 $`w\ge b/2,x/2,\ a_i\ge2a`$ 都至多 1。故仍可取权比 10。用原行稿三角而不改区间时，第 4 节计算给 $`\|h\|_1\le480000\mathcal R(h)`$，因为 $`1/.62+(1+1.00034/.62)\cdot21/(2\cdot.000058)<480000`$。扣除行误差后可取 $`1/1100000`$ 的负余量。原权方案完全保留对每个 $`x`$ 在任意固定 $`a,b`$ 子区间的结论；倍长单元方案只用于 08 所需的余量，不声称 $`b`$ 能跨越所选单元。
