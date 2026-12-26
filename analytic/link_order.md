# 每个点的不交搭档数及允许外加大标号时的尖锐量级

## 1　结论

固定 $`0\le \rho<1/46`$，设 $`X^{1-\rho}\le Y\le X`$。另固定 $`(0,1)`$ 内两个非空开区间 $`I_1,I_2`$，可以重合。给定 $`1\le x\le X`$，称一对整数 $`A,C`$ 为搭档，如果 $`A\in Y I_1,\ C\in Y I_2`$，三个数 $`x,A,C`$ 互异，且 $`xAC+1`$ 为平方。记 $`\nu_x`$ 为两两不交搭档对的最大个数，$`d_x`$ 为所有搭档对个数。两两不交只比较搭档，不计公共根 $`x`$。

**定理 A。** 当 $`X`$ 充分大时

```math
             \min_{1\le x\le X}\nu_x
                 \asymp \min_{1\le x\le X} d_x
                 \asymp \frac{Y\log X}{\sqrt X}.                    \tag{1}
```

下界对每个 $`x`$ 一致。上界甚至对 $`X/2<x\le X`$ 素数的平均搭档总数成立，且上界允许两名搭档在整个 $`[Y]`$ 内任取。隐常数可依赖 $`\rho,I_1,I_2`$。区间重合时先取两段闭包分离的子区间即可。对 $`X=Y=N`$，最少要删去 $`\Theta(\sqrt N\log N)`$ 个点才能孤立一个保留点。这里允许再删至多两个点凑总数被 3 整除。

**指定点同时覆盖。** 设 $`D=Y\log X/\sqrt X`$。有常数 $`c>0`$，使任意 $`|S|+|F|\le cD`$ 的 $`S\subseteq[X],F\subseteq[Y]`$，都可给 $`S`$ 中每个点选一个搭档对，所有搭档全局互异，避开 $`S\cup F`$。只须逐个选，先前使用的搭档和禁用数共至多 $`3|S|+|F|`$，在该点的不交表中每个数至多阻断一对。

**定理 B，依赖已有完整分组定理。** 固定 $`1<\gamma<46/45`$，令
$`D_\gamma(N)=N^{1-\gamma/2}\log N`$。采用 [09_partition.md 定理 9](../09_partition.md) 的输入，存在 $`c_\gamma>0`$，使充分大的 $`N`$ 和

```math
 U\subseteq [\lfloor N^\gamma\rfloor],\qquad
 |U\triangle[N]|\le c_\gamma D_\gamma(N),\qquad 3\mid |U|
```

都可分完，分法数为 $`N^{N/6+o(N)}`$。还可要求保留位于 $`U`$ 内预先指定的 $`c_\gamma D_\gamma(N)`$ 个以内的不交合法组。另一方面，存在 $`C_\gamma>0`$，对每个充分大的 $`N`$ 都有这样的 $`U`$ 在 $`|U\triangle[N]|\le C_\gamma D_\gamma(N)`$ 时无法分完，且仅需外加一个素数和删除若干点。这确定了此类外加范围内的扰动容许量级。**没有**由此证明 $`\gamma=1`$ 时任删 $`c\sqrt N\log N`$ 个数仍能分完。

定理 A 独立于主覆盖、行列式矩与吸收。其解析输入仅为素数定理和上界部分的[布伦–蒂奇马什不等式](https://arxiv.org/pdf/2404.01003#page=1)。下界沿用 [联合平均频率稿](../referee/frequency.md) 的指数与整数命中方法，另加三个自由度。第一，保留两枚素数各自的整段指数宽度，加入一个自由小因子抵消两次素数密度。第二，给一名搭档额外乘一个小整数，求和得到调和对数。第三，对根的少量互素分解求和，补回它含小素因子造成的损失。不同分解的碰撞会在第 5 节一起处理。

## 2　可直接复算的倒数和估计

以下先假设 $`X^{2/5}\le x\le X`$，因而 $`Y\ge x^{1-\rho}`$ 且 $`Y\le X\le x^{5/2}`$。取

```math
 a_0=14/46,\qquad b_0=9/46,\qquad
                 \rho<\sigma<1/46.
```

取足够小的固定 $`\xi>0`$，使

```math
 \begin{gathered}
  \rho+2\xi<\sigma,\qquad
  3a_0<1-\xi,\quad 5b_0+\sigma<1-\xi,\\
  9\sigma+11\xi<b_0,\qquad
  5\xi<b_0-2\xi,\qquad
  1/2+2\xi<2(a_0-2\xi),\qquad
  1/2+4\xi<1 .
 \end{gathered}                                                       \tag{2}
```

这些条件在 $`\xi=0`$ 全有严格余量。记

```math
     a_0-2\xi\le a\le a_0-\xi,\qquad
     b_0-2\xi\le b\le b_0-\xi.
```

令 $`x^{1-\xi}\le w\le x^{1+\xi}`$ 为整数，$`L_0`$ 为模 $`w`$ 单位。独立均匀抽素数 $`\ell`$ 和 $`q`$，各在固定比例的 $`\asymp x^a,\asymp x^b`$ 区间内，去掉 $`w`$ 的素因子及 $`x`$ 的素因子。每侧分别有 $`x^{a+o(1)},x^{b+o(1)}`$ 个选择。对 $`H=\lfloor x^\sigma\rfloor`$ 有

```math
 S_h=\mathbb E e_w(2h L_0\overline{\ell}\,\overline q),\qquad
        \sum_{h=1}^H|S_h|
            \ll x^{-(b_0-11\xi-9\sigma)/12+o(1)}=o(1),              \tag{3}
```

其中 $`e_w(t)=\exp(2\pi i t/w)`$，横线表示模 $`w`$ 求逆。误差一致于上述全部参数，包括合数 $`w`$。

给出证明以核查小因子对指数的影响。取 $`|c_h|=1`$ 使 $`c_h S_h=|S_h|`$，令 $`U=\overline\ell,\ V=h\overline q`$，$`h`$ 在 $`[H]`$ 上独立均匀，$`S=H^{-1}\sum_h|S_h|`$。对固定 $`U`$ 的内平均先取绝对值再用三次凸性，把模立方写成三份独立 $`V`$ 和一个依赖 $`U`$ 的单位相位 $`\alpha_U`$。对外面的三份 $`V`$ 用柯西去掉 $`c_h`$，可得

```math
 S^6\le\left|\sum_{u,v\bmod w}
          \mu(u)\nu(v)e_w(2L_0uv)\right|
          \le\sqrt{w(2,w)}\,\|\mu\|_2\|\nu\|_2 .
```

$`\mu`$ 是 $`U_1-U_2`$ 的质量带权 $`\alpha_{U_1}\overline{\alpha_{U_2}}`$，$`\nu`$ 是 $`V_1+V_2+V_3`$ 的无权质量。最后一步为有限正交性，二范数取计数测度。

$`U`$ 两重和碰撞清分母后的绝对值 $`O(x^{3a})=o(w)`$，故为有理等式，逐素数比较重数得 $`\|\mu\|_2^2\ll x^{-2a+o(1)}`$。$`V`$ 的碰撞清分母后绝对值 $`O(Hx^{5b})=o(w)`$，同样为有理等式。再乘上不同素分母的乘积，按每个素分母取模，由 $`3H<q`$ 推出该分母左右的分子总和相等。所以每个出现的分母两侧都出现，至多有三个不同分母。若有 $`j`$ 个不同分母，记可选素数 $`q`$ 的个数为 $`Q`$，则有至多 $`O(Q^j H^{6-j})`$ 种碰撞。因为 $`Q\gg H`$，得到 $`\|\nu\|_2^2\ll (QH)^{-3}`$。所以

```math
 (HS)^{12}\ll x^{1+\xi-2a-3b+9\sigma+o(1)}
             \le x^{-b_0+11\xi+9\sigma+o(1)}.
```

这就得到 (3)。

**整数命中。** 对长度 $`l`$ 满足 $`l/w\gg x^{-\rho-2\xi}`$ 的任意实区间，满足
$`v\equiv2L_0\overline\ell\,\overline q\bmod w`$
的整数 $`v`$ 的平均个数 $`\gg l/w`$。若 $`l\ge2w`$，直接数完整周期。否则取非负光滑函数 $`\psi\le1`$，支撑在 $`(-1,1)`$，积分为正。以区间中点除以 $`w`$ 为中心，把宽参数 $`\lambda=l/(4w)`$ 的缩放函数作周期一的周期化，其值不超过命中数。傅里叶系数为 $`O_j(\lambda(1+\lambda |h|)^{-j})`$，常数项为 $`\lambda\int\psi`$。低频 $`1\le|h|\le H`$ 由 (3) 合计 $`o(\lambda)`$。高频尾为 $`O_j((\lambda H)^{1-j})=o(\lambda)`$，只须取 $`j>1+(\rho+2\xi)/(\sigma-\rho-2\xi)`$。此估计也允许 $`l/w`$ 在固定比例范围内变化。

## 3　构造及每一层的选择数

在 $`I_1,I_2`$ 内分别取不同的内点 $`u_0,v_0`$。取 $`\lambda_0=\sqrt{u_0/v_0}`$。选固定小区间 $`J_D,J_C`$，各自以 $`\lambda_0,v_0`$ 为内点，满足

```math
             J_C\subset I_2,\quad J_D^2J_C\subset I_1
```

且均与相应端点有固定正距离，两输出区间也有固定正间距。下文所需的 $`D`$ 为整数，区别于第 1 节中的量级记号。设

```math
 \mathcal R_x=\{1\}\cup
 \{\ell^j:\ \ell\text{ 是奇素数},\ \ell^j\parallel x,\ \ell^j\le x^\xi\}.
```

取 $`r\in\mathcal R_x`$，写 $`x=r z`$，于是 $`(r,z)=1`$。取任意 $`1\le e\le x^\xi,\ (e,r)=1`$。我们将选择

```math
 D=r\ell q m,\qquad D/(\sqrt x\,e)\in J_D,\qquad
               (D,z e)=1,\quad D\ \text{奇}.                         \tag{4}
```

这里 $`\ell,q`$ 是第 2 节的两枚大素数。$`m`$ 是比它们小得多的自由整数。对每个满足

```math
          v\in(Y/e)J_C,\qquad Dv\equiv2\pmod{z e}
```

的整数 $`v`$，取

```math
   t=\frac{Dv-2}{z e},\qquad A=(D/r)t,\qquad C=e v.                   \tag{5}
```

于是

```math
       xAC+1=(Dv-1)^2,\qquad
       A=\frac{D^2}{x e^2}C-\frac{2D}{x e}.
```

因 $`\sqrt x\,e\asymp D`$，第二项 $`O(1/\sqrt x)`$，故两个搭档都在所需范围且互异。$`A`$ 含不整除 $`x`$ 的素因子 $`\ell`$，故不等于 $`x`$。若 $`C=x`$，从 $`rDC\equiv 2re\bmod x`$ 得 $`x\mid2re`$，与 $`2re\le2x^{2\xi}<x`$ 矛盾。

选择足够小的固定 $`\Delta>0`$，在 $`[x^{a_0-2\xi},x^{a_0-\xi}]`$ 与 $`[x^{b_0-2\xi},x^{b_0-\xi}]`$ 中分别切出公比 $`1+\Delta`$ 的不交半开区间，舍去最后不完整的区间。每侧有 $`\gg_\xi\log x`$ 个区间。取一对区间，左端点分别为 $`P_0,Q_0`$。在其中选 $`\ell,q`$，去掉 $`x`$ 的素因子。因为 $`e`$ 更小，它们也都不整除 $`e`$。

置 $`M_0=\sqrt x\, e/(r P_0 Q_0)`$，则

```math
                       x^\xi\le M_0\le x^{5\xi}.
```

取固定区间 $`J_m`$ 包含 $`\lambda_0`$ 为内点，选取时让 $`[1,1+\Delta]^2 J_m\subset J_D`$。在 $`M_0 J_m`$ 内选 $`m`$ 满足 $`(m,2z e)=1`$。容斥计数给出

```math
          |J_m| M_0\frac{\varphi(2z e)}{2z e}+O(\tau(2z e))
                \gg M_0\frac{\varphi(2z e)}{2z e}                   \tag{6}
```

种选择，因 $`\tau(2z e)=x^{o(1)}`$ 且 $`n/\varphi(n)\le \tau(n)`$。这同时保证 (4)。一旦 $`r,e,D`$ 给定，$`\ell,q,m`$ 唯一，因为 $`r,m`$ 都小于两段素数的下限，且两段分离。

现在固定 $`m`$，在两段素数上应用第 2 节的整数命中，取

```math
     w=z e,\qquad L_0=\overline{r m}\pmod{w},\qquad
     l=|J_C|Y/e,\qquad l/w=|J_C|\frac{Yr}{x e^2}\gg x^{-\rho-2\xi}.
```

这一步在 $`e`$ 与 $`z`$ 有公因子时仍有效。两侧素数定理和 (6) 给出在这一对区间内的候选总数至少是正常数乘

```math
 \frac{P_0Q_0}{(\log x)^2}\, M_0\frac{\varphi(2z e)}{2z e}
                  \frac{Yr}{x e^2}
  =\frac{Y}{\sqrt x\,e\,(\log x)^2}\frac{\varphi(2z e)}{2z e}.
```

不同区间对的候选不重复，故区间求和恰好补回 $`(\log x)^2`$。再用
$`\varphi(2z e)/(2z e)\ge\tfrac12(\varphi(x)/x)(\varphi(e)/e)`$，得到每个 $`r,e`$ 下至少

```math
                    \gg\frac{Y}{\sqrt x}\frac{\varphi(x)}x
                                      \frac{\varphi(e)}{e^2}       \tag{7}
```

个候选。

## 4　两个调和因子

对 $`E=\lfloor x^\xi\rfloor`$，$`H_E=\sum_{j\le E}1/j`$，由
$`\varphi(e)/e\ge1-\sum_{\ell\mid e}1/\ell`$ 可得

```math
 \sum_{e\le E}\frac{\varphi(e)}{e^2}
     \ge H_E\left(1-\sum_{\ell\ \mathrm{prime}}\ell^{-2}\right)
     \ge (2-\pi^2/6)H_E .
```

若 $`r>1`$，它只是一个奇素数的幂，去掉与它不互素的 $`e`$ 最多损失 $`H_E/3`$。因 $`2-\pi^2/6-1/3>0`$，对每个 $`r`$ 都有

```math
                    \sum_{\substack{e\le E\\(e,r)=1}}
                                 \frac{\varphi(e)}{e^2}\gg_\xi\log x .
```

最后，超过 $`x^\xi`$ 的不同完整素数幂 $`\ell^j\parallel x`$ 不超过 $`1/\xi`$ 个，故
$`\omega(x)\le |\mathcal R_x|+1/\xi`$。把不同素因子按升序列为 $`\ell_i`$，则

```math
             x/\varphi(x)=\prod_i(1+1/(\ell_i-1))
                                     \le\omega(x)+1\ll_\xi|\mathcal R_x|.
```

因此 (7) 求和后总共有 $`\gg Y\log x/\sqrt x`$ 个候选。这一估计不要求 $`x`$ 的小素因子个数有界，也不把多个小素数的幂强行捆成一个与 $`e`$ 互素的模数。

## 5　不同参数组的搭档碰撞

要从候选计数得到不交选择，关键是保留 $`D,e`$ 的既约比值。由 (4)

```math
           (D,e)=1,\qquad (D,x)=r .
```

故一旦 $`D/e`$ 确定，$`D,e,r,\ell,q,m`$ 及两段素数区间都确定。

**固定 $`C`$。** 若两次选择得到相同的 $`C`$，用 (5) 得
$`rDC\equiv2re\bmod x`$ 和相应的带撇同余。交叉相乘得

```math
                        x\mid2rr'(eD'-e'D).
```

右边绝对值 $`O(x^{1/2+4\xi})=o(x)`$，所以 $`D/e=D'/e'`$。余下 $`v=C/e`$ 也确定。因此所有候选的 $`C`$ 互不相同。

**固定 $`A`$ 与其一个标记 $`\ell`$。** 由 $`x e A=D(Dv-2)`$，有

```math
                 x e (A/\ell)\equiv-2(D/\ell)\pmod\ell .
```

两次选择给出相同的 $`A,\ell`$ 时，有
$`e'D/\ell\equiv eD'/\ell\bmod\ell`$。因 $`e'D,eD'\ll x^{1/2+2\xi}=o(\ell^2)`$，两者必相等。于是 $`D/e`$ 确定，再由 $`D^2 v=xe A+2D`$ 确定 $`v`$。实际只给 $`A`$ 时，可选 $`\ell`$ 的数量至多

```math
       \frac{\log Y}{(a_0-2\xi)\log x}
                      \le\frac{5/2}{a_0-2\xi},
```

为绝对有界数。故每个 $`A`$ 只保留一个候选仍有 $`\gg Y\log x/\sqrt x`$ 对。两类搭档区间互不相交，所保留的全部数对两两不交。对 $`x\ge X^{2/5}`$ 这已经证明 (1) 的统一下界。

**较小的 $`x`$。** 当 $`x<X^{2/5}`$ 但大于某个固定常数时，取与 $`x`$ 互素的素数 $`D\in\sqrt x J_D`$，由素数定理可选。此处直接取 $`r=e=1`$，由 $`Dv\equiv2\bmod x,\ v\in YJ_C`$ 得 $`\gg Y/x`$ 个解。两个输出位置分别严格递增，且 $`A,C\gg Y>x`$ 对充分大 $`X`$ 成立，故已经足够。对剩余有限个 $`x`$，各取一对固定正整数 $`D,e`$，使 $`(D,xe)=1`$ 且 $`D/(\sqrt x e)\in J_D`$。例如让 $`D=1+jx\to\infty`$，取与 $`D`$ 互素且位于 $`D/(\sqrt x J_D)`$ 内的 $`e`$，用同 (6) 的计数即可。仍取 $`r=1`$，在 (5) 中 $`v`$ 有 $`\gg_x Y`$ 个解，实位误差是固定常数，故对充分大 $`Y`$ 也得到结论。

## 6　按大素数根平均的上界

为方便同外加标号衔接，把根记为 $`p\in(X/2,X]`$ 素数。允许搭档 $`a,b\in[Y]`$ 任意。若 $`pab+1=m^2`$，有 $`m=t p+s,\ s=\pm1`$，$`1\le t\ll T=Y/\sqrt X`$。于是

```math
                          ab=t(tp+2s).
```

将 $`t`$ 的全部素因子按重数分给两名搭档，交换其顺序后可写

```math
         a=d u,\qquad b=e v,\qquad d e=t,\quad d\ge e,\quad u v=t p+2s .
```

不要求这类分解唯一。由 $`a,b\le Y`$ 得

```math
             \frac{tXe}{3Y}\le u\le Y/d\le Y/\sqrt t .              \tag{8}
```

固定 $`s,t,d,e,u`$，则 $`t p\equiv-2s\bmod u`$。若 $`g=(t,u)\nmid2`$ 则无解，其余情形 $`p`$ 在模 $`u/g`$ 的一个类中。此类非可逆时只可能是 $`g=1,\ u`$ 偶，此时 $`p`$ 必偶，不可能。$`u/g=1`$ 按无条件处理。

当 $`t\ge X^{1/5}`$ 时有 $`u/g\le X^{9/10}`$，布伦–蒂奇马什不等式给出素数个数

```math
            \ll\frac{X}{\varphi(u/g)\log X}
            \ll\frac{X}{\varphi(u)\log X}.
```

由 $`\sum_{n\le Z}n/\varphi(n)\ll Z`$ 及分块，(8) 中 $`\sum 1/\varphi(u)\ll1+\log(1+3T^2/t^2)`$。于是大 $`t`$ 部分的总候选数至多

```math
      \ll\frac X{\log X}\sum_{t\ll T}\tau(t)(1+\log(1+3T^2/t^2))
             \ll XT .
```

最后一步将 $`t`$ 按 $`2^{-j}T`$ 分块，用
$`\sum_{t\le t_0}\tau(t)\ll t_0\log(2t_0)`$，且 $`\sum (1+j)2^{-j}<\infty`$。当 $`t<X^{1/5}`$，对 $`p`$ 用整数级数上界 $`O(X/u+1)`$，合计至多 $`O(X^{6/5}\log^2 X)=o(XT)`$。区间中有 $`\asymp X/\log X`$ 个素数，于是某个 $`p`$ 的全部搭档对数至多 $`O(T\log X)`$。这证明定理 A 的另一方向。

## 7　外加标号与保留指定组

取 $`X=\lfloor N^\gamma\rfloor,\ Y=N`$，可选
$`1-1/\gamma<\rho<1/46`$。定理 A 中的 $`D\asymp_\gamma D_\gamma(N)`$。先从 $`U`$ 拿走预先指定的不交合法组，余集 $`U'`$ 与 $`[N]`$ 的对称差仍至多 $`4c_\gamma D_\gamma(N)`$，且基数被 3 整除。以 $`S=U'\setminus[N]`$ 为根，$`F=[N]\setminus U'`$ 为禁用数。由定理 A 的同时选择，取 $`c_\gamma`$ 充分小，可在 $`U'\cap[N]`$ 给全部根分配不交搭档。固定这些组后剩余

```math
          U''\subseteq[N],\quad 3\mid |U''|,\qquad
                       |[N]\setminus U''|=O_\gamma(D_\gamma(N)).
```

这里 $`1-\gamma/2<1/2`$，故可取固定 $`1-\gamma/2<\theta<1/2`$，有 $`D_\gamma(N)=o(N^\theta)`$。[定理 9](../09_partition.md) 对 $`U''`$ 给出 $`N^{N/6+o(N)}`$ 份分法，加入固定组即得下界。

上界不必放宽到整个 $`[X]`$ 的所有边。每条碰到外加标号的组至少占用一个这样的标号，所以至多 $`O_\gamma(D_\gamma(N))`$ 条。逐项记录这部分至多 $`X^{O_\gamma(D_\gamma(N))}=N^{o(N)}`$ 种。余下的组全在 $`[N]`$，大小为 $`N/3+o(N)`$ 的边集数由 $`\sum_{m\le\sqrt{N^3+1},\,m>1}\tau_3(m^2-1)\le N^{3/2+o(1)}`$ 及二项式估计得 $`N^{N/6+o(N)}`$ 的上界。

对反向取第 6 节给出的素数 $`p\in(X/2,X]`$，最终有 $`p>N`$。从其每个搭档对中删去一名成员，再从 $`[N]`$ 补删至多两点使保留数连同外加的 $`p`$ 共被 3 整除。这样 $`p`$ 已孤立，总改动为 $`O_\gamma(D_\gamma(N))`$。此反向结论仅用第 6 节，不依赖定理 9。

还可沿用定理 9 的同一份解性质。对任意固定 $`\varepsilon>0`$，选 $`\theta\in(1-\gamma/2,\min(1/2,1-\gamma/2+\varepsilon/3))`$，把定理 9 的撤销量误差指数取为 $`\varepsilon/3`$。对 $`3\mid N`$ 的同一份原解先按上面的选择确定 $`U''`$，再对 $`U''`$ 执行修改，最后补回外加组和预先指定组，撤销的原组数不超过 $`N^{1-\gamma/2+\varepsilon}`$。一一固定新组不会增加复原 $`U''`$ 时的撤销数。

上述完整分组和计数始终以定理 9 的输入为前提。对 $`\gamma=1`$，用 $`X=Y=N`$ 仍可得定理 A 和孤立单点的临界量级，但 $`D_1(N)`$ 已超出该定理 9 能处理的改动范围。要把局部下界真正提升为根号量级的全局容错，必须另外处理余集的相互影响。
