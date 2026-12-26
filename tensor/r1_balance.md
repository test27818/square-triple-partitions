# 恰有一名成员整除一侧的加强版，大区间的带余量配平

## 1. 结论与新困难

令 $`I=(X/100,X]\cap\mathbb Z,\ n=|I|`$，$`\mathcal H_1(I)`$ 只取三个互异标签 $`x,y,z`$ 满足 $`xyz+1=m^2`$，且其中**恰有一个**能整除 $`m-1`$ 或 $`m+1`$ 的无序组。记 $`s_e(f)=\sum_{x\in e}f(x)`$，$`t_+=\max(t,0)`$。

**定理。** 在 [统一配平稿](../08_uniform_balance.md) 所列解析输入成立的前提下，对每个固定 $`\epsilon>0`$，存在常数 $`\eta>0`$，使所有充分大的 $`X`$ 和所有实函数 $`f`$ 都有

```math
 X^{-1/2+\epsilon}\sum_{e\in\mathcal H_1(I)}s_e(f)_+
     \ \ge\ \sum_{x\in I} f(x)+\eta\sum_{x\in I}|f(x)|.            \tag{1}
```

[弱极限对偶稿](unbounded_dual.md) 的全部边已经是这一类型。[六个素数的三种重组](../07_three_choices.md) 也如此。事实上 $`kn+2=de,\ B_i=p_id,\ C_i=(k/p_i)e`$，平方根为 $`kn+1`$。$`n\mid kn`$，而 $`p_i,k/p_i,d,e`$ 均大于 $`2`$，前二者整除 $`kn`$，后二者整除 $`kn+2`$，两侧公因数至多 $`2`$。所以 $`B_i,C_i`$ 均不能整除任何一侧。给出的六个标记的各次解释不需删边。

真正要改的是极稀疏对偶方向。原 [对称记录](../referee/triangle_rows.md) 使用至少两名成员整除一侧的组。以下重新分配一个固定奇素因子，得到有方向的记录。它们不再对称，必须同时解决两件事：原点流出与目标点流入的权重比较，以及阻止所有正点只通往负点的等号情形。

## 2. 定向记录与有限素数处的归一化

沿用 [对称记录稿式 (2)、(3)](../referee/triangle_rows.md)。对整数 $`m`$ 的二进状态，以 $`O,L,H`$ 依次表示奇数、$`2\bmod4`$、$`0\bmod4`$。写

```math
 U=\begin{pmatrix}5/4&1/2&1\\1/2&1/2&1\\1&1&0\end{pmatrix},
 \qquad \mathfrak C=\prod_{\ell>2}\frac{\ell(\ell-2)}{(\ell-1)^2},
 \qquad F(m)=\prod_{\ell\mid m,\ \ell>2}\frac{\ell-1}{\ell-2}.
```

本稿素数乘积只取素数。取一个固定奇素数 $`h`$，定向记录 $`x\to B`$ 指

```math
 B=hY,\qquad Yd-hxt=2s,\quad s\in\{1,-1\},\quad A=dt,
                         \quad x,B,A\in I .                       \tag{2}
```

每种完整参数的基础权是

```math
 W_h=\frac{\sqrt{x B A}}{n^2}\,
        U_{\iota(x),\iota(B)}\mathfrak C\, F(hx)F(Y).
```

其中 $`\iota`$ 是二进状态。固定 $`h`$ 时 $`d,t\asymp_h\sqrt X`$。$`xBA+1=(hxt+s)^2`$。其中 $`x\mid hxt`$，另两项 $`A,B`$ 都含有大于 $`2`$ 的因子分别来自 $`Yd,hxt`$，故这两项不能整除任何一侧；这里 $`h\ge3`$。若 $`x=B`$ 则 $`Y\mid2`$，若 $`x=A`$ 则 $`d\mid2`$，若 $`B=A`$ 则 $`t\mid hY`$，而 $`(t,Y)\mid2`$，故 $`t\le2h`$。三种均不可能。还必有 $`h\nmid Y`$，即 $`h\parallel B`$。

### 2.1 缩放后沿用的记录公式

用 $`r,b`$ 表示普通记录的两个主坐标，$`bd-rt=2s`$，$`a=dt`$。权按 $`\sqrt{rab}\,U_{\iota(r),\iota(b)}\mathfrak C F(r)F(b)/n^2`$ 取。允许 $`r`$ 在任一固定正比例尺度，$`b,a`$ 在任意固定正比例区间，所有尺度均为 $`X`$ 的固定正常数倍，分母 $`n^2`$ 不变。固定 $`r`$，合并两个 $`s`$，主量为

```math
                  \frac{|I_b|\,|I_a|}{n^2}.                       \tag{3}
```

这里 $`|I_b|,|I_a|`$ 是实区间长度。若再限制 $`b`$ 的二进状态，则乘对应的转移概率

```math
       K=\begin{pmatrix}5/8&1/8&1/4\\1/4&1/4&1/2\\1/2&1/2&0\end{pmatrix}.
```

若再指定有限个奇素数 $`\ell`$ 在 $`b`$ 中的赋值类别，则乘下列相互独立的局部概率。

```math
 \begin{array}{c|cc}
        &\Pr(\ell\mid b)&\Pr(\ell\parallel b)\\\hline
  \ell\mid r&0&0\\
  \ell\nmid r&1/(\ell-1)&1/\ell
 \end{array}                                                       \tag{4}
```

以上均允许对根一致的加性 $`o(1)`$ 误差，固定区间、固定有限素数集可进入阈值。

为核实这个有限扩充，回到对称记录稿式 (8)。在 $`b`$ 上另要求固定奇数 $`w\mid b`$，与该稿展开 $`F(b)`$ 的平方自由约数 $`j`$ 合并成 $`\operatorname{lcm}(w,j)\mid b`$。原计数对任意奇模数成立，且单项绝对误差与该模数无关。对整除 $`\ell^a`$、不整除 $`\ell^{a+1}`$ 作差即可。若 $`\ell\nmid r`$，这恰将一般整数的局部概率在所有 $`\ell`$ 倍数上乘 $`(\ell-1)/(\ell-2)`$，再除以 $`1+1/(\ell(\ell-2))`$。因此 $`\ell`$ 的倍数概率成为 $`1/(\ell-1)`$，恰一次的概率为 $`1/\ell`$。若 $`\ell\mid r`$，则直接不能整除 $`b`$。对称记录稿 §5 的实位微分要求 $`r,b,a`$ 皆在 $`X`$ 的固定正比例范围，常数随该范围改变不会影响 (3)。同样的乘积展开对 $`b/\varphi(b)`$ 的一阶矩仍适用。特别地，若固定 $`\ell\nmid r`$ 再条件于 $`\ell\parallel b`$，该条件下 $`b/\varphi(b)`$ 的主项上界是绝对常数。因为这一位至多给 $`\ell/(\ell-1)\le3/2`$，其余奇素位的期望乘积至多 $`\prod_{p>2}(1+1/(p-1)^2)`$，二进至多给 $`2`$。也可直接以同一方法估计加权和，再除以 (3)、(4) 的条件主量。这允许上界常数和 $`\ell`$ 无关，误差阈值仍随 $`\ell`$ 改变。

用 (3) 时，正向固定 $`r=h x`$，取 $`b=Y\in I/h,\ a=A\in I`$，行主量 $`1/h`$。反向固定 $`r=Y`$，取 $`b=h x\in hI,\ a=A\in I`$，行主量 $`h`$，只须将 $`s`$ 反号、$`d,t`$ 对调。两式均是 (2) 的同一基础权。注意反向仍须施加 $`h\mid b`$ 或 $`h\parallel b`$，这一限制尚未计入 $`h`$ 的主量。

### 2.2 主记录与补充记录

取固定大数 $`P_0\ge5`$，$`\mathcal P=\{3\le p\le P_0:p\text{ 素}\}`$，令

```math
 e_0(x)=\prod_{\substack{p\in\mathcal P\\p\nmid x}}(1-1/p),
 \quad \rho_0=\prod_{p\in\mathcal P}(1-1/p),\quad
 \mathcal D=\{B\in I:\exists h\in\mathcal P,\ h\parallel B\}.
```

若 $`B\in\mathcal D`$，令 $`h(B)`$ 是最小的这样的素数。采用两批记录，后面求和计入重数。

- 主记录取 $`h=h(B),\ h\nmid x`$，每份权为 $`W_h`$。
- 补充记录取 $`h=3`$，不限制 $`3\mid x`$ 与否，另乘 $`3 e_0(x)`$，每份权为 $`3e_0(x)W_3`$。

记两批合计权为 $`\omega`$。正向固定 $`x`$ 时，主记录中给定 $`h\nmid x`$ 的权主量是

```math
                \frac1h\prod_{\substack{p\in\mathcal P\\p<h,\,p\nmid x}}
                                          (1-1/p).
```

这是因为 $`h\parallel B`$ 已自动成立，对更小素数要排除恰一次整除。对 $`h`$ 相加恰为 $`1-e_0(x)`$。补充行的权主量为 $`e_0(x)`$。反向固定 $`B`$ 时，若无标记则两批皆为零。若有标记 $`h=h(B)`$，则 $`h\nmid Y`$，主记录恰要求 $`h\parallel hx`$，列主量为 $`h\cdot1/h=1`$。在补充记录中 $`3\parallel B`$，反向要求 $`3\mid3x`$。注意

```math
 e_0(x)\le \rho_0\, x/\varphi(x)\le \rho_0\, (3x)/\varphi(3x).
```

由 (3) 的一阶矩界，补充记录的列权至多 $`C_0\rho_0+o(1)`$，其中 $`C_0`$ 绝对。故

```math
 \sum_{\text{自 }x\text{ 发出}}\omega=1+o(1),\qquad
 \sum_{\text{抵达 }B}\omega
       \le (1+C_0\rho_0+o(1))\mathbf1_{B\in\mathcal D}.             \tag{5}
```

误差对标签一致。固定 $`P_0`$ 后才令 $`X`$ 增大。

取

```math
  \mathcal A=\{x\in[.025X,.026X]\cap\mathbb Z:
             (x,30)=1,\quad x/\varphi(x)\le C_1\}.
```

取 $`C_1`$ 为充分大的绝对常数。对每个 $`B\in\mathcal D`$ 有**与 $`P_0`$ 无关**的正常数 $`c_0`$，使

```math
                 \sum_{x\in\mathcal A,\ x\to B\text{ 主记录}}\omega
                                  \ \ge\ c_0 .                    \tag{6}
```

事实上在上面的反向主记录计数中，实位置比例为 $`.001/.99`$，奇数状态概率至少 $`1/4`$。$`3,5`$ 若是 $`h`$，已由 $`h\parallel hx`$ 知不整除 $`x`$；若不是，二处不整除的概率乘积至少 $`(1-1/2)(1-1/4)`$。最后由第 2.1 节关于 $`h\parallel hx`$ 的一阶矩界，把 $`x/\varphi(x)>C_1`$ 的部分丢掉至多花 $`O(1/C_1)+o(1)`$。这说明 $`C_1,c_0`$ 都能在增大 $`P_0`$ 之前固定。

## 3. 三条有共同方向的真边

每个 $`x\in\mathcal A`$ 都有 $`\gg_{C_1}\sqrt X`$ 种下述记录三角形，三条记录都是主记录：

```math
                         x\longrightarrow B,\quad
                         x\longrightarrow C,\quad
                         B\longrightarrow C.                      \tag{7}
```

直接取

```math
 X_0=3x,\quad .060X\le Y\le.070X,\quad Z=X_0+Y,\quad
 B=3Y,\quad C=5Z,\quad
 .43\sqrt X\le v\le.46\sqrt X,
```

要求

```math
        Z v\equiv-2\pmod{15X_0},\qquad
        (v,15X_0)=1,\qquad 5\nmid Y .                             \tag{8}
```

置 $`u=(Yv+2)/X_0`$。于是 $`X_0u-Yv=2,\ 15\mid u+v`$，且
$`.33\sqrt X\le u\le .43\sqrt X`$ 对充分大的 $`X`$ 成立。因 $`3\mid X_0`$，有 $`3\nmid Y`$。又 $`3,5`$ 都不整除 $`Z`$，所以 $`h(B)=3,\ h(C)=5`$。原点 $`x`$ 与 $`15`$ 互素，且 $`5\nmid B`$。

完整参数如下，其中 $`d,t`$ 与 (2) 同义。

| 记录 | $`h`$ | $`d`$ | $`t`$ | $`s`$ | 第三标号 |
|---|---:|---|---|---:|---|
| $`x\to B`$ | 3 | $`v`$ | $`u`$ | $`-1`$ | $`uv`$ |
| $`x\to C`$ | 5 | $`v`$ | $`3(u+v)/5`$ | $`-1`$ | $`3v(u+v)/5`$ |
| $`B\to C`$ | 5 | $`u`$ | $`(u+v)/15`$ | $`1`$ | $`u(u+v)/15`$ |

三式由
$`Yv-3xu=-2,\ Zv-3x(u+v)=-2,\ Zu-Y(u+v)=2`$
核对。第三标号除以 $`X`$ 分别在 $`[.14,.20],[.19,.25],[.016,.026]`$，$`B/X\in[.18,.21]`$，$`C/X\in[.675,.74]`$。每条边内部互异由 (2) 的通用证明保证。不要求三条边的第三标号彼此不同。三行作为完整参数记录各自单射，例如从第三行还原 $`Y=B/3,\ Z=C/5,\ x=(Z-Y)/3,\ v=15t-u`$。各记录的权至少 $`c_2/\sqrt X`$，其中 $`c_2>0`$ 绝对。因为两个主标签不可能同时被 $`4`$ 整除，所用 $`U`$ 条目都至少 $`1/2`$。

### 3.1 计数中的模 5 限制

令 $`M=15X_0=45x`$。不用最后的 $`5\nmid Y`$ 时，(8) 就是 [对称记录稿式 (7)](../referee/triangle_rows.md) 的逆元计数。最后的限制只排除 $`v\bmod5`$ 四个单位类之一，因为 $`Z\equiv-2\bar v\bmod5`$ 且 $`5\nmid X_0`$。因此计数为

```math
 \left(\frac34+o(1)\right)
       (.03\sqrt X)\frac{\varphi(M)}{M}\frac{.010X}{M}
                     \gg_{C_1}\sqrt X .                           \tag{9}
```

补充证明此处的短区间和单位类可同时指定。把 $`Z`$ 的区间除以模数 $`M`$，按对称记录稿 §2 用 Fejér 核夹逼，另乘
$`\mathbf1_{-2\bar v\not\equiv X_0\ (5)}`$。零频直接按 $`v`$ 的四个单位类计数，每类由容斥给
$`|I_v|\varphi(M)/(4M)+O(\tau(M))`$。对非零谐波 $`j`$，将附加模 $`5`$ 指示作有限傅里叶展开，新的逆元指数的分子形如
$`-2(j+kM/5)`$。其与 $`M`$ 的最大公因数至多 $`10|j|`$，因为 $`M`$ 被 $`5`$ 整除。故对 $`|j|\le(\log X)^2`$ 仍适用该稿的降模论证，或用 [逆元和自包含稿](../referee/triangle_inverse.md) 的多对数公因数版本。全部非零频率误差为 $`o(\sqrt X)`$。最后 $`x/\varphi(x)\le C_1`$ 使 (9) 的主项有统一正常数下界。

## 4. 定向正部不等式

对任意实函数 $`f`$，置 $`P(x)=f(x)_+`$，$`D(x)=(-f(x))_+`$，

```math
                    \mathcal R=\sum_{x\to B}\omega |P(x)-D(B)|.
```

每个三角形 (7) 满足

```math
 P(x)\le |P(x)-D(B)|+|P(x)-D(C)|+|P(B)-D(C)|.
```

若 $`P(B)>0`$，第一项已经等于 $`P(x)`$；否则末项等于 $`D(C)`$，与第二项合用即可。利用 (9)、三条单射和逐记录权的统一下界求和，得到
$`\sum_{x\in\mathcal A}P(x)\le C_2\mathcal R`$，$`C_2`$ 不依赖 $`P_0`$。
另一方面，(6) 与 (5) 给出

```math
 c_0\sum_{B\in\mathcal D}D(B)
 \le \mathcal R+\sum_{x\in\mathcal A}P(x)(1+o(1)).
```

因此 $`\mathcal R\ge c_3\sum_{B\in\mathcal D}D(B)`$，$`c_3>0`$ 可取得小于 $`1/2`$ 且与 $`P_0`$ 无关。

现在才选固定 $`P_0`$ 足够大，使 $`C_0\rho_0<c_3/4`$。欧拉乘积或调和级数发散都能保证这一点。由 $`2t_+=|t|+t`$ 及逐项
$`(P(x)-D(B))_+\le(f(x)+f(B))_+`$，

```math
 \begin{aligned}
 2\sum_{x\to B}\omega(f(x)+f(B))_+
  &\ge \mathcal R+\sum_{x\to B}\omega(P(x)-D(B))\\
  &\ge (1-o(1))\|P\|_1
       -(1-3c_3/4+o(1))\sum_{\mathcal D}D(B) .
 \end{aligned}
```

所以存在正常数 $`c_4,C_4`$，使充分大的 $`X`$ 上

```math
              \sum_x f(x)\le -c_4\|f\|_1
                      +C_4\sum_{x\to B}\omega(f(x)+f(B))_+.      \tag{10}
```

例如先把右侧前式的正系数减到 $`1-c_3/8`$，把负系数的绝对值增到 $`1-c_3/2`$，再按 $`\sum f,\|f\|_1`$ 展开即可。这里不要求负质量都落在 $`\mathcal D`$ 中，放大到全部负质量只会削弱不等式。记录方向不可随意反过来，因为使用的是从原点的正部到目标的负部。

## 5. 接回全部对偶

为避免与 (2) 的参数混淆，以下用 $`t_0`$ 表示测试截断高度。假定 (1) 不成立，按 [统一配平稿](../08_uniform_balance.md) §1.1 取得反例列，满足

```math
 \|f\|_1=X,\qquad \sum f\ge-o(X),\qquad
 X^{-1/2+\epsilon}\sum_{\mathcal H_1}s_e(f)_+\le2X .
```

所以任何每个无序组合计权 $`\le X^{-1/2+o(1)}`$ 的非负试验，只用 $`\mathcal H_1`$ 时都有带权正部总和 $`o(X)`$。当前记录满足这一上界。实际上固定 $`x,B,h,s`$ 后，$`Yd\equiv 2s\bmod hx`$，$`(Y,hx)\mid2`$，$`d=O_{P_0}(\sqrt X)`$，至多有一个 $`d`$。$`h`$ 来自固定集合，权重由第 2 节及 $`F(j)\ll(\log\log X)^{O(1)}`$ 控制。

**极小集合。** 若 $`S,T\subseteq I,\ |S|,|T|\le X/(\log X)^{100}`$，则

```math
   \sum_{x\to B,\ x\in S,\ A\in T}\omega+
   \sum_{x\to B,\ B\in S,\ A\in T}\omega=o(1)(|S|+|T|),           \tag{11}
```

误差一致。对每个固定 $`h`$，两端分别用 $`hx,Y`$ 代入 [三角附加点估计](../bulk/triangle_sparse.md) 即得。该稿只用了两主端及附加点在固定比例的 $`X`$ 范围，参数 $`d,t\asymp\sqrt X`$，单参数权 $`O((\log X)^3/\sqrt X)`$，以及固定模类的参数重数有界。这里范围放宽到 $`[X/(100P_0),P_0 X]`$，各条件依旧，$`x\mapsto hx`$ 及 $`B\mapsto B/h`$ 在相应标签上单射，所以该估计的常数只依赖 $`P_0`$。若不直接引用，原稿计数的两个关键量仍是
$`\#\{d,t:dt\in T\}\ll X\lambda^{2/3}(\log X)^{7/3}`$ 与
$`\sum_{u\asymp\sqrt X}\sum_{j\bmod u}S_u(j)^2 \ll_{P_0} X^{3/2}\lambda+X^2\lambda^{5/3}(\log X)^{7/3}`$，

其中 $`\lambda=(|S|+|T|)/X`$，$`S_u`$ 是相应单射像的剩余类计数。两式由 $`\sum_{v\ll X}\tau(v)^3\ll X(\log X)^7`$ 与 Hölder 得到，乘积开方再乘参数权即得 (11)。

取 $`L=\log(X^{3/2})`$，在 $`[L^{150},L^{250}]`$ 中取 $`t_0`$ 使 $`t_0\#\{f>t_0\}=o(X)`$，存在性由对数平均。记
$`g_u=\min(u,\max(-2u,f))`$，$`f^*=f-g_{t_0}`$。
则 $`f^*`$ 的支撑至多 $`X/L^{150}`$。在至少一端 $`f^*>0`$ 的记录上有

```math
 (f^*(x)+f^*(B))_+
 \le s_e(f)_++6t_0+
    \sum_{z=x,B}\min(f^*(z)_+,(-f^*(A))_+).
```

第一项已知加权和 $`o(X)`$，常数项由 (5) 的行、列上界及 $`t_0`$ 的选择计费。最后两项按水平集积分，用 (11) 即为 $`o(X)`$。代入 (10) 得

```math
                         \sum f^*\le-c_4\|f^*\|_1+o(X).           \tag{12}
```

**中间部分与弱极限。** 此后可直接接 [统一配平稿 §4–7](../08_uniform_balance.md)。为完整起见，记 $`P_X(v)=\#\{f>v\},\ D_X(v)=\#\{f<-v\}`$。第 1 节已核实六素数的每条解释都属于 $`\mathcal H_1`$。因此对每个固定 $`A_0\ge1`$，在所有充分大的固定 $`v`$ 以上可同时使用同一六素数试验，得

```math
 P_X(v)\le A_0^{-1}D_X(v/3)+X/L^{400}
                        +C\sum_e w_e\mathbf1_{s_e(f)>v/3}.
```

在 $`[u,t_0]`$ 积分，先令 $`X\to\infty`$，再令 $`u\to\infty`$，最后使 $`A_0`$ 任意大，得到 $`\int_u^{t_0}P_X(v)\,dv=o(X)`$ 的二重极限结论。

取全区间均匀分布下 $`f`$ 的弱极限 $`Y`$。由一范数归一化，$`\mathbb E|Y|\le100/99`$。利用

```math
 \sum f=\sum g_u+\int_u^{t_0}P_X(v)\,dv
                -\int_{2u}^{2t_0}D_X(v)\,dv+\sum f^*
```

及 (12)，按上述极限次序得到 $`\mathbb E Y\ge0`$。于是 [弱极限对偶稿 §8](unbounded_dual.md) 的有限一阶矩版本推出 $`Y=0`$ 几乎处处。将它代回上式，$`\sum g_u/X`$ 对每个固定 $`u`$ 都趋零，故被减去的负尾积分及 $`c_4\|f^*\|_1`$ 合计除 $`X`$ 也在上述二重极限下为零。再对绝对值使用同一个分解，得到 $`\|f\|_1/X\to0`$，与归一化矛盾。定理证毕。
