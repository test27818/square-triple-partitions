# 行列式矩的根平均、投影与辅助表核查

**结论。** 对下列部分重新推导后，未发现使固定移位 $`+2`$ 或 $`-2`$ 失效的缺口。两处容易误用的量词是，独立的是不同素数的核直线，同一素数在不同访问中必须用同一条直线。另外，去掉好位置的代价只有超对数小，必须放在取过高次根之后。对第二个系数没有筛除条件的版本，还须另扣共享素数碰到该系数自变量的概率，见第 6 节。

**审读范围。** 本文重证下面的根计数、实坐标与剩余条件的联合替换、从长矩到端点配对，以及去掉两端好位置和辅助素数的步骤。中间的带记忆算子在独立直线模型中的长矩界仍是输入，尤其没有在本文重证其有符号抵消和重复素数历史计数。主弧估计也是另一项输入。本文不能单独作为整篇预印本、整道分组题或全部长矩步骤的验证。

原文记为 O，即 [OpenAI, *The Poisson–Dirichlet law for prime predecessors*，2026-09-24 版](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/paper.pdf)。行号以同一提交的 [03-determinant.tex](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/03-determinant.tex) 和 [04-memory.tex](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/04-memory.tex) 为准。固定移位来源 H 为 [Hu、Lü、Wang、Wu, *On the higher-order Titchmarsh divisor problem*，第 4.1 节](https://arxiv.org/pdf/2611.12756v1#page=11)。本项目使用的第二系数无支撑限制版本见 [小弧稿](../analytic/unrestricted_minor.md)。

## 1　统一符号和需要验证的接口

写 $`L=\log x`$，$`X=H_m H_n\asymp x`$，$`H_m,H_n\ge x^\delta`$，$`W=\exp(L^{.24})`$。固定 $`K`$ 个不交素数带，带指数 $`0.1<a_1<\cdots<a_K<0.2`$，带内素数满足 $`L^{a_i}\le\log p\le2L^{a_i}`$。令 $`V_i=\sum_{p\text{ 在带 }i}1/p\sim\log 2`$，$`\mu_i(p)=1/(pV_i)`$。以下 $`K`$ 和所有带指数均在 $`x\to\infty`$ 前固定。

把 O 使用的两个未共享素数积写为 $`A,B\in[Y,4Y]`$，每带各选一枚，$`cL^{.1}\le\log Y\le C_KL^{.2}`$。取 $`J=\lfloor L^{.01}\rfloor,\ M=J+1,\ R=\lceil L^{.5}/2\rceil,\ N=2R`$。每带另有 $`J`$ 枚有序共享素数，总积为 $`D\in[d_0,2d_0)`$。令

```math
 H=d_0Y,\qquad U=H H_m,\qquad V=H_n .
```

于是 $`\log H=O_K(L^{.21})`$，$`UV=d_0YX`$。这里 $`N`$ 是长矩中的边数，与分组区间上端点无关。

用 $`\lambda`$ 表示在乘积中减去的整数。两条原始等式为

```math
 mn-\lambda=A h,\qquad rs-\lambda=B h .
```

故 $`T=Bmn-Ars=\lambda(B-A)`$。反向须先有 $`(A,B)=1`$，才能分别模 $`A,B`$ 约分。O 中 $`\lambda=1`$，H 的记号是 $`a=\lambda=-h_{\rm shift}`$。本项目 $`mn+2`$ 对应 $`\lambda=-2`$，$`mn-2`$ 对应 $`\lambda=2`$。以下核的判据与相位分别为

```math
 {\bf1}_{T=\lambda(B-A)},\qquad e\bigl(\theta(T-\lambda B+\lambda A)\bigr),
 \qquad e(u)=\exp(2\pi i u).
```

固定偶光滑截断 $`\psi_\lambda`$ 在 $`[-4|\lambda|,4|\lambda|]`$ 恒为一，支持于固定有界区间。主弧总长 $`\ll L^{3A_0}/Y`$，来自 $`\ll L^{2A_0}`$ 个有理点和每弧长度 $`O(L^{A_0}/Y)`$。[H 式 (4.2)–(4.3)](https://arxiv.org/pdf/2611.12756v1#page=12)

## 2　本原根的三个实变量和完整同余矩阵

对本原整数列 $`(u,v)\in[U,16U]\times[V,2V]`$，取唯一的

```math
 g=\begin{pmatrix}u&c\\v&d\end{pmatrix},\qquad
 ud-vc=1,\ 0\le c<u,\ r=c/u.
```

设 $`S`$ 无平方因子，$`\log S\le C_K L^{.98}`$，固定 $`g_0\in{\rm SL}_2(\mathbb Z/S)`$，并给三个区间 $`I_1,I_2,I_3`$，分别限制 $`u/U,v/V,r`$。我们得到

```math
 \#\{g\equiv g_0\bmod S\}
 =\frac{UV|I_1||I_2||I_3|}{\zeta(2)|{\rm SL}_2(\mathbb Z/S)|}
       +O(UV x^{-c_\delta}),\qquad c_\delta=\delta/1000 .
\tag{1}
```

误差为绝对误差，对指定区间和指定矩阵一致。下面把 O 第 15–16 页的论证展开，尤其核实 $`u`$ 和 $`S`$ 不互素时的处理。[O，第 03 节源文件 413–591 行](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/03-determinant.tex#L413-L591)

### 2.1　所用的弱 Kloosterman 界

记 $`K_m(h,k)=\sum_{y\bmod m}^{*}e((hy+k\bar y)/m)`$。按两个频率求四次矩，正交性给出 $`m^2`$ 乘四个单位 $`y_1,y_2,z_1,z_2`$ 的两条等式的解数。两等式为普通和及逆元和分别相等。第一式决定 $`z_2`$，第二式清分母得到

```math
 m\mid(y_1+y_2)(z_1-y_1)(z_1-y_2).
```

三线性式组成的映射的核由 $`y_1=y_2=z_1`$ 和 $`2y_1=0`$ 给出，故模偶数也至多两个原像。按每个素数分派 $`m`$ 的赋值，至多 $`\tau_3(m)`$ 种 $`d_1d_2d_3=m`$。给每个式子指定被 $`d_i`$ 整除后，三元输出至多 $`m^2`$ 种。故总四次矩不超过 $`2m^4\tau_3(m)`$。

$`K_m`$ 在 $`(h,k)\mapsto(th,\bar t k)`$ 的单位轨道上恒值。若 $`g_*=(h,k,m)`$，稳定子恰为 $`t\equiv1\bmod m/g_*`$ 的单位，单位群到约数模数的约化满射，所以轨道大小是 $`\varphi(m/g_*)`$。从四次矩除掉这项再开四次根，得

```math
 |K_m(h,k)|\le m^{3/4+o(1)} (h,k,m)^{1/4}.
\tag{2}
```

这里保留了三者公因子，后面要容许某一个频率为零。

### 2.2　固定较小尺度上的坐标

先设 $`U\le V`$。把 $`g_0`$ 写成 $`(u_0,c_0;v_0,d_*)`$ 的两行。固定 $`u\equiv u_0\bmod S`$。对 $`(c,v)`$ 模 $`uS`$ 的条件为

```math
 c\equiv c_0,\quad v\equiv v_0\pmod S,\quad cv\equiv ud_*-1\pmod{uS}.
\tag{3}
```

最后一式同时保留整除 $`u`$ 和商 $`d`$ 的剩余类，没有把它拆成两个可能不相容的独立条件。设 $`\ell\mid(u,S)`$，则 $`c_0v_0\equiv-1\pmod\ell`$，故 $`c`$ 自动是单位。对 $`\ell\mid u,\ell\nmid S`$，必须另排除 $`\ell\mid c`$。于是有

```math
 M(u)=u\prod_{\ell\mid u,\ \ell\nmid S}(1-1/\ell)
\tag{4}
```

种 $`c`$，这里以及下文欧拉乘积只取素数。每个 $`c`$ 使 $`v=v_0+Sj`$ 中的 $`j\bmod u`$ 由唯一线性同余决定。

设 $`S_1=(S,u)`$，$`S_2=S/S_1`$，$`m_1=uS_1`$。无平方因子条件保证 $`(S_2,m_1)=1`$。模 $`S_2`$ 两坐标已固定，模 $`m_1`$ 是 $`cv=a'=ud_*-1`$ 的逆元图，$`a'`$ 为单位。此时 $`c\equiv c_0\pmod{S_1}`$ 自动蕴含 $`v\equiv v_0\pmod{S_1}`$。令 $`\gamma\equiv S_2^{-1}\pmod{m_1}`$，则频率 $`(h,k)`$ 对 (3) 的完整和去掉一个模为一的常因子后等于

```math
 \frac1{S_1}\sum_{j\bmod S_1} e(-jc_0/S_1)
 K_{m_1}(\gamma h+ju,\gamma k a').
\tag{5}
```

这是先按 $`m_1,S_2`$ 分离加法字符，再以正交性施加 $`c`$ 的条件。注意频率平移是 $`ju`$。对 $`0<\max(|h|,|k|)\le u^{.02}`$，

```math
 (\gamma h+ju,\gamma k a',m_1)\le S_1(h,k,u)\le S_1 u^{.02}.
```

在 (2) 取 $`3/4+.005`$，得 (5) 的模 $`\ll u^{.76} S^2`$。

分别把两个圆周区间以 $`\Delta=u^{-.01}`$ 光滑化并作上下夹逼。零频误差 $`\ll u^{.99}`$。保留截止 $`T_1=u^{.02}`$ 的 $`O(u^{.04})`$ 对频率，误差 $`\ll u^{.80}S^2`$。十次分部积分给单变量系数上界 $`O(\min(1,(\Delta |j|)^{-10}))`$，其绝对和 $`O(\Delta^{-1})`$，尾和 $`O(\Delta^{-10}T_1^{-9})`$，故双变量尾部为 $`O(\Delta^{-11}T_1^{-9})=O(u^{-.07})`$。以 (4) 的平凡上界乘回只损失 $`O(u^{.93})`$。因此任意矩形的计数误差至多 $`O(u^{.99}S^2)`$。

$`c`$ 的区间长 $`u|I_3|`$，$`v`$ 的长 $`V|I_2|`$，后者至多分成 $`O(1+V/u)`$ 个周期片。固定 $`u`$ 的主项是 $`M(u)u|I_3|V|I_2|/(uS)^2`$。所有误差相加 $`\ll UV U^{-.01}S^2`$。对主项的剩余乘积按 $`u\equiv u_0\bmod S`$ 平均，用

```math
 \sum_{\substack{u/U\in I_1\\ u\equiv u_0(S)}}
 \prod_{\ell\mid u,\ell\nmid S}(1-1/\ell)
 =\frac{U|I_1|}{S}\sum_{(l,S)=1}\frac{\mu(l)}{l^2}
   +O(\log(2U)).
```

因为 $`(l,S)=1`$，所用同余相容，取整误差按 $`\sum_{l\le16U}1/l`$ 计。主项的无限和是 $`\zeta(2)^{-1}\prod_{\ell\mid S}(1-\ell^{-2})^{-1}`$。模素数时非零第一行可任取，第二行有恰好 $`\ell`$ 种补法，故 $`|{\rm SL}_2(\mathbb Z/S)|=S^3\prod_{\ell\mid S}(1-\ell^{-2})`$。这给出 (1)。

若 $`V<U`$，先固定 $`v`$，以 $`ud\equiv1+vc_0\pmod{vS}`$ 重作以上计数。此时先用 $`d/v`$ 作第三坐标。对 $`u,v>1`$，由 $`0\le c\le u-1`$ 得 $`0<d<v`$，且 $`d/v-c/u=1/(uv)`$。把区间两端各扩缩 $`O((UV)^{-1})`$ 作夹逼，只使主项多 $`O(1)`$，对应误差由同一矩形上界覆盖。因 $`\min(U,V)\ge x^\delta`$ 且 $`S=x^{o(1)}`$，(1) 的幂次在两种次序下都成立。

## 3　增长阶矩下的根替换

以下直接核算 [O，第 03 节源文件 593–737 行](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/03-determinant.tex#L593-L737) 的替换。令根为前节的 $`(u,v)`$。位置都写为 $`g z_j`$，其中 $`z_j`$ 是本原整数列。长矩的两个端点要求位置相同，即 $`z_0=z_N=(1,0)`$，不要求两端的表相同。每份表每带有 $`M`$ 个不同的有序素数，且都整除对应位置第一坐标。相邻表共享每带 $`J`$ 枚，未共享部分和共享部分在同一条边上不得碰撞。每一条边可有自己的共享积 $`D`$。

### 3.1　离散选择的上界

每条边上 $`|\det(gz_j,gz_{j+1})|\ll_\lambda H`$，因为截断要求 $`|T|\ll_\lambda Y`$。两位置第一坐标均在 $`[U,16U]`$，斜率变化 $`\ll_\lambda H/U^2`$。从根相加给

```math
 |(z_j)_2|=|\det((u,v),gz_j)|\ll_\lambda NH.
```

令 $`\tau(z)=z_1+rz_2`$。由 $`(gz)_1=u\tau(z)`$，有 $`1/16\le\tau(z)\le16`$，所以 $`|z_1|\ll_\lambda NH`$。每列的整数选择数 $`O((NH)^2)`$。以下各行给出总选择数或绝对系数上界的自然对数。

| 对象 | 上界 |
|---|---|
| $`N+1`$ 个位置 | $`O(N\log(NH))=O_K(L^{.71})`$ |
| 全部访问的表标签 | $`O_K(NM L^{.2})=O_K(L^{.71})`$ |
| 每步常数次组内排列 | $`O_K(NM\log M)`$ |
| 初始表权、每条边的新位权、光滑截断及标量 | $`O_K(N+M+N\log L)`$ |
| 访问过的不同素数的积 | $`O_K(NM L^{.2})`$ |

表权用 $`V_i\asymp1`$，边上的 $`d_0/D\le1`$，阻尼因子不超过一。故全路径及系数的绝对预算至多 $`\exp(O_K(L^{.73}))`$。即使按每步整表重计归一化，也只增加 $`O_K(NM)`$ 的对数。至此还没有加入闲置素数的容斥项。

### 3.2　同一素数被访问多次时的概率

本原 $`z_j`$ 在每个素数模下都非零。条件 $`p\mid(gz_j)_1`$ 等价于 $`[z_j]_p`$ 落在 $`g`$ 第一行的核直线上。对固定平方自由模数，(1) 的主项在特殊线性群中均匀，由中国剩余定理分解为各素数处的独立均匀矩阵。每个非零第一行有一样多的补法，同一核有 $`p-1`$ 个非零行，所以各个 $`p`$ 的核直线独立，各自均匀于 $`p+1`$ 条直线。

对每条给定路径，所有曾在任一表中列出的素数都精确保留其完整局部因子。例如在两个访问中都要求该素数整除第一坐标，若两个 $`[z_j]_p`$ 不同，因子为零，相同则概率为 $`1/(p+1)`$，不能分别付两次。对其未列入表的访问中的阻尼，也仍使用这一条直线。

对从未列入表的素数 $`p`$，写

```math
 1-X_p=\prod_{j=0}^N q_j^{{\bf1}_{[z_j]_p=\ell_p}},\qquad
 q_0=q_N=\sqrt q,\quad q_j=q\ (0<j<N)
```

其中 $`0<q<1`$ 固定。归一化的阻尼在每次访问扣掉表中已命中的 $`KM`$ 个素数，恰好给出以上规则。$`0\le X_p\le1`$，在独立直线模型中有

```math
 \sum_p\mathbb E X_p
 \le \sum_{p,j}\frac{1-q_j}{p+1}\ll_K N+1 .
```

对 $`\prod_p(1-X_p)`$ 用相邻阶 $`T_0-1,T_0`$ 的容斥上下界，$`T_0=\lceil L^{.76}\rceil`$。对实际根也逐点夹住，因为 $`X_p`$ 是 $`[0,1]`$ 中的数。独立模型中两个多项式的期望之差至多

```math
 \frac{(C_K(N+1))^{T_0}}{T_0!}
 \le \exp\bigl(-(.26+o(1))L^{.76}\log L\bigr).
\tag{6}
```

即使一条路径的边乘积带符号或为复数，也可把只依赖固定路径的标量提到外面，先夹逼非负的根因子，再按标量绝对值计费。

这笔差额只乘第 3.1 节的全路径预算，已经胜过 $`L^{-A N}`$ 对任一固定 $`A`$。不能在 (6) 之外再乘全部容斥单项的数目。后者另由矩形计数的固定幂次节省支付。

### 3.3　剩余条件和实坐标条件一起取平均

每个截断单项只用到访问过的素数，外加至多 $`T_0`$ 个素数。其平方自由模数 $`S`$ 的对数最多

```math
 O_K(L^{.71})+O(T_0 L^{.2})=O_K(L^{.96}) .
```

即使按每个单项枚举 $`S^3`$ 个矩阵，再乘全部选素方式、表和路径，仍是 $`\exp(O_K(L^{.96}))=x^{o(1)}`$。这解释了为什么可以对每一单项单独用 (1)，也解释了为什么不应对所有带内素数一次取模。

在实模型中用

```math
 g=\begin{pmatrix}u&ur\\v&vr+1/u\end{pmatrix}.
```

对每个本原 $`z`$ 取 $`\det(z,w)=1`$ 的整数补列，$`|w|\ll1+|z|`$。可用贝祖解沿 $`z`$ 平移使其落入一个基本区间。对物理根，$`gw`$ 正是 $`gz`$ 的一个补列，所以在实模型中延拓的比值、位置为

```math
 r_{gz}=\tau(w)/\tau(z)\pmod1,\qquad
 (gz)_1=u\tau(z),\quad (gz)_2=v\tau(z)+z_2/u .
\tag{7}
```

未取模的比值对 $`r`$ 的导数为 $`1/\tau(z)^2>0`$。在物理盒条件可能成立的部分，$`\tau(z)`$ 一致远离零。可以先切掉 $`\tau(z)<1/32`$，增加的平面只提供又一项边界。

好位置的两个条件来自 [O，第 03 节 232–293 行](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/03-determinant.tex#L232-L293)。第一个枚举全部遗漏积和 $`1\le l\le Y^{.2}`$。第二个枚举转移带、遗漏积、其它转移素数及外部新抽取素数的所有可能，再对不同数值的乘积做两两比较。每个相位是非零整数倍的 (7)，第二项在 H 的版本另乘 $`\lambda`$。全部选择数和整数乘子的大小都至多 $`\exp(o(L))`$。把圆周条件展开成整数平移，每个平移只有有限个边界点，由单调性可知边界总数仍为 $`\exp(o(L))`$。第二个条件中的例外概率是这些指示量的固定有限加权和，故其阈值判断不会再产生新的边界。

把 $`a=u/U,\ b=v/V`$，则标准化盒面为

```math
 a\tau(z)=1\text{ 或 }16,\qquad b\tau(z)+z_2/(aUV)=1\text{ 或 }2 .
```

各偏导数至多 $`x^{o(1)}`$，第一类对 $`a`$、第二类对 $`b`$ 的偏导在所用范围至少 $`1/32`$。固定另两个坐标作切片，即知宽 $`h_0`$ 网格上碰到盒面的立方体总体积至多 $`h_0 x^{o(1)}`$。好位置条件边界同理。两个端点恰等于界值的情况也放进这些边界立方体，计数时用半开格避免重复。

取 $`h_0=x^{-c_\delta/8}`$。网格数是 $`O(x^{3c_\delta/8})`$，这里不能记成次幂小量。用 (1) 后，除以 $`UV`$ 的总误差分别为

```math
 \begin{array}{ll}
 \text{所有格的离散误差}&x^{-5c_\delta/8+o(1)},\\
 \text{边界格的主项质量}&x^{-c_\delta/8+o(1)} .
 \end{array}
```

内格中所有盒与好位置条件固定。因 $`\det g=1`$，边上的行列式就是 $`\det(z_j,z_{j+1})`$，核与其截断不会再随实根移动。结合 (6)，得到用

```math
 \zeta(2)^{-1}\int_{[1,16]\times[1,2]\times[0,1]} da\,db\,dr
```

和独立直线模型作替换的总误差 $`O_A(L^{-AN})`$，任意固定 $`A>0`$ 均可。这里的实测度质量为固定常数，不要求等于一。

**使用范围。** 一边的同类结论允许乘固定的对数幂上界。没有从矩形分布推出任意依赖根坐标的算术系数都能原样搬到连续空间。第 5 节会先对这些系数取上确界，才应用此替换。

## 4　从长矩到端点配对

这一节说明从第 4 节其余部分究竟需要什么。令 $`\mathcal A`$ 是保留好位置并在两端对表内排列取平均的算子，$`\mathbf u_P`$ 是在位置 $`P`$ 的全部有序表上等于 1 的向量。输入为独立直线模型中的带记忆长矩估计。经第 3 节替换并给输入预留固定余量后，其物理形式为

```math
 \sum_P\langle\mathbf u_P,(\mathcal A\mathcal A^*)^{R}\mathbf u_P\rangle
              \le UV L^{-E_0 N}.
\tag{8}
```

该式没有出现端点系数。$`E_0`$ 给定后先选主弧指数 $`A_0`$，再选带数 $`K`$，最后固定带指数。本文不把 (8) 用作已经独立重建的结论。[O，命题 4.1 及其使用方式](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/04-memory.tex#L11-L47)

设 $`\alpha`$ 支撑于无 $`\le W`$ 素因子的数，$`\beta`$ 的支撑只要求落在对应区间。设

```math
 \|\alpha\|_2\|\beta\|_2\le X^{1/2}L^{C_2},\qquad
 \|\alpha\|_\infty\|\beta\|_\infty\le L^{C_\infty}.
```

端点位置 $`P`$ 的第一坐标中应含每带恰好 $`M`$ 个素数，各一次，带内部分积记 $`G`$。取

```math
 \overline{f(P)}=\alpha_{P_1/G}\overline{\beta_{P_2}},\qquad
 g_1(P)=\overline{\alpha_{P_1/G}}\beta_{P_2},
```

其余位置为零。端点在同一位置全部排列上为常数。固定一张有序表后，平方和至多 $`\|\alpha\|_2^2\|\beta\|_2^2`$。非零时 $`G\le16H`$，而表的计数权是 $`\prod_i V_i^{-M}`$。先去掉各带内部的互异约束作上界，

```math
 \sum_{\rm 表,\ G\le16H}\prod_i V_i^{-M}
 \le16H\sum_{\rm 表}\frac1G\prod_iV_i^{-M}\le16H.
```

所以 $`\|f\|_2,\|g_1\|_2\le4(UV)^{1/2}L^{C_2}`$，而上确界才需要 $`L^{C_\infty}`$。这一步使 $`C_\infty`$ 可以在选定 $`A_0,K`$ 后指定。

斜率按 $`H/U^2`$ 分格。一个格只与固定多个邻格相互作用。若格内有本原位置，用它作基点，其他位置对它的行列式是 $`O(H)`$ 个可能整数之一。行列式固定时整数解沿基点整倍平移，在第一坐标范围内只有 $`O(1)`$ 种。故每格至多 $`O(H)`$ 个位置。

令 $`B_0=\mathcal A\mathcal A^*`$，$`d_j`$ 是 (8) 左边第 $`j`$ 格的和。用 $`f_j`$ 表示 $`f`$ 的该格限制，$`g_j`$ 表示 $`g_1`$ 的邻格限制。压缩矩阵 $`(\langle\mathbf u_P,B_0^R\mathbf u_Q\rangle)_{P,Q\text{ 在格内}}`$ 半正定，最大特征值至多为迹 $`d_j`$。因此

```math
 \langle f_j,B_0^R f_j\rangle\le d_j\sum_{P\text{ 在格内}}|f(P)|^2
 \ll H d_j \|f\|_\infty^2.
```

测试向量 $`\mathbf u_P`$ 不需要归一化。对正算子用谱 Hölder，再用柯西及对 $`j`$ 的三因子 Hölder，指数为 $`2,2R/(R-1),2R`$，得到

```math
\begin{split}
 |\langle f,\mathcal A g_1\rangle|
 &\ll \|g_1\|_2\|f\|_2^{1-1/R}
     (H\|f\|_\infty^2)^{1/(2R)}\left(\sum_j d_j\right)^{1/(2R)}\\
 &\ll UV\, L^{-E_0+2C_2} H^{1/(2R)} L^{C_\infty/R}
 \ll UV\, L^{-E_0+2C_2}.
\end{split}
\tag{9}
```

因为 $`R\asymp L^{.5}`$，而 $`\log H=O_K(L^{.21})`$，最后两个修正因子均趋于一。这个计算与 [O，03 节 343–411 行](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/03-determinant.tex#L343-L411) 的形状一致，另显式区分了二范数和上确界的对数幂。

## 5　去掉好位置投影

### 5.1　移位修改

第一项好位置检验不变。对固定表最多 $`M^K`$ 个遗漏积，$`1\le l\le Y^{.2}`$ 时 $`\|lDr\|\le Y^{-.7}`$ 的并集测度至多 $`2M^K Y^{-.5}`$。第二项固定非空带集合 $`I`$，$`i_*=\max I`$。给定外部新抽取乘积 $`T_f`$，用 $`Z'`$ 表示除最大转移带以外的转移素数积。按 H 的修改，要比较 $`\lambda D Z' T_f r`$。候选整数 $`D Z'`$ 的数目至多

```math
 M^K\prod_{i\in I\setminus\{i_*\}}|\mathcal P_i|
   =\exp(o(L^{a_{i_*}})).
```

两个不同整数的相位差乘子为非零整数，正负号及绝对值 2 都不改变圆周均匀测度。因此对固定间距常数 $`C`$，距离小于 $`C\exp(-L^{a_{i_*}})`$ 的并集测度是 $`\exp(-L^{a_{i_*}}+o(L^{a_{i_*}}))`$。先对新抽取取平均，再在阈值 $`\exp(-L^{a_{i_*}}/4)`$ 上用马尔可夫不等式，得到坏集测度 $`\le\exp(-cL^{.1})`$。此处没有把所有较高素数带的新抽取再取并。

H 的转移素数判据为 $`j_1=\lambda(P_{\rm full}-Dp_* Z'T_f)`$，故 $`j_1\equiv\lambda P_{\rm full}\ne0\bmod p_*`$。这正是要在第二项相位乘 $`\lambda`$ 的原因。第一项是几何宽度条件，不作此乘法。无转移素数的格点核用整数坐标映射 $`b\mapsto\lambda b`$，在计数测度下这是等距嵌入，再取压缩即可。两个改动均允许 $`\lambda<0`$。[H，第 12–14 页，式 (4.3)–(4.5)](https://arxiv.org/pdf/2611.12756v1#page=12)

### 5.2　单边估计

按 [O，第 04 节 968–1008 行](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/04-memory.tex#L968-L1008)，先在两端的坏位置事件分别作绝对上界，端点系数以 $`L^{2C_\infty}`$ 代替。用第 3 节的一边版本。固定两端的表，某个共享素数若两端直线不同就无贡献，否则只付一次 $`1/(p+1)`$。两端的未共享素数禁止相等，故每带恰好有 $`M+1`$ 个不同素数。总权上界为

```math
 \prod_{i=1}^K\left(\sum_{p\in\mathcal P_i}\frac{1}{V_i(p+1)}\right)^{M+1}
 \le1.
\tag{10}
```

在估算候选位置时仍要保留 $`D\mid\det(P,Q)`$。这由共享素数的共同直线条件保证。以源端为根，目标位置写为 $`g z`$，则 $`z_2=DT`$。固定整数 $`T`$ 后由 $`1/16\le z_1+r z_2\le16`$ 得 $`z_1`$ 只有 $`O(1)`$ 种。原始项固定 $`T=\lambda(B-A)`$，比较项允许 $`O(Y)`$ 个整数 $`T`$，后一项乘核的 $`O(L^{3A_0}/Y)`$ 后仅余对数损失。这些界逐个实根成立，可以在坏比值集合上积分。目标端坏时把同一条边反读，$`T`$ 和 $`B-A`$ 同时变号。因此去两端投影损失至多

```math
 O_K(UV L^{2C_\infty+3A_0}e^{-cL^{.1}})+O_F(UV L^{-F})
\tag{11}
```

对每个固定 $`F`$ 成立。第一项并不能一般地被 $`UV L^{-F N}`$ 吸收，这正是 (11) 在 (9) 之后使用的原因。

## 6　去辅助表及无筛除第二系数

### 6.1　互素性要分开检查

从

```math
 P=(DBm,s),\qquad Q_1=(DAr,n)
```

恢复 $`\det(P,Q_1)/D=Bmn-Ars`$。先固定不相交的 $`A,B`$，并要求

```math
 (A,n)=(B,s)=1,\qquad (D,ABns)=1,
\tag{12}
```

共享表内部也无重复。这里 $`m,r`$ 仍无 $`\le W`$ 素因子。若一个素数同时整除 $`DBm`$ 和 $`s`$，它由 (12) 必整除 $`m`$，故大于 $`W`$。它又整除 $`T`$，而 $`|T|\ll_\lambda Y<W`$，只能有 $`T=0`$。但 $`B`$ 的任一素数不整除 $`Ars`$，矛盾。另一端同理。反向如果共享素数整除 $`n`$ 或 $`s`$，至少一个物理位置不本原，不能直接把该项加回。

在 O 和 H 的原始支撑下 $`n,s`$ 也无小素因子，(12) 涉及二者的部分自动成立。在本项目第二系数任意时，需核对两个不同来源。

1. 原始共同商方程使 $`(A,n)=(B,s)=1`$，因为 $`A,B`$ 奇且与 $`\lambda=\pm2`$ 互素。比较项没有这个保证。若 $`\ell\mid A,\ell\mid n`$，写 $`v=mn,\ w=rs`$，则 $`\ell\mid v`$。固定 $`A,B`$ 后，$`|Bv-Aw|\ll Y`$ 使每个 $`v`$ 只对应 $`O(1)`$ 个 $`w`$，反向也一样。由 $`\tau(\ell v')\le2\tau(v')`$ 及柯西，

```math
 \sum_{|Bv-Aw|\ll Y,\ \ell\mid v}\tau(v)\tau(w)
 \ll X L^3/\sqrt\ell .
```

再乘主弧总长、端点上界和所有 $`A,B`$ 的数目，误差为 $`O_K(XY L^{O(1)}/\sqrt{p_{\min}})`$，$`p_{\min}\ge\exp(L^{.1})`$。对 $`(B,s)>1`$ 对称。比较项中 $`T=0`$ 必有 $`B\mid rs`$，且 $`(B,r)=1`$，故也在这一损失内。
2. 即使上述两条件已满足，$`D`$ 与 $`ns`$ 的交仍需按辅助表的概率另外扣除。下一段给出这一项。

这与 [本项目小弧稿第 2.2、3.1、3.4 节](../analytic/unrestricted_minor.md) 的条件相合。例子是 $`\lambda=2,A=3,B=5,m=11,r=13,D=7`$ 时，取 $`h=36,n=10,s=14`$，则 $`mn=3h+2,\ rs=5h+2`$，但 $`7\mid s`$，物理升维后源端不本原。即使没有要求 $`n,s`$ 粗糙，也不能把全部标记素数一起从 $`n,s`$ 里删掉。

### 6.2　有序表和误差归一化

去掉投影后，两端向量对表的排列不变，故自伴的两个排列平均可以同时去掉。每带原始状态测度付 $`V_i^{-M}`$，新增一个标签付 $`V_i^{-1}`$，边上另有 $`d_0/D`$。对本辅助块的配对除以 $`d_0`$，精确得到

```math
 \frac1D\prod_i V_i^{-(J+2)}
 =\prod_{i=1}^K\prod_{j=1}^J\mu_i(p_{ij})\cdot \prod_i V_i^{-2}.
\tag{13}
```

各个共享位是有序的，最后一个未共享位也已指定。对相异取值的不同排列分别求和的次数，在右边同样存在，无须另乘 $`J!`$ 或 $`M`$。每个 $`D`$ 的半开倍长块唯一。端点上的阻尼为一，因为第一坐标的带内部分恰好是全表积。

固定 $`A,B,n,s`$，在 (13) 的乘积概率中，表内重复的概率 $`\ll_K J^2/p_{\min}`$。命中 $`ABns`$ 任一素因子的概率 $`\ll_K J L/p_{\min}`$，因为该数为 $`x^{O(1)}`$，不同素因子只有 $`O(L)`$ 个。总概率损失至多

```math
 C_K(J^2+J L)e^{-L^{.1}}.
\tag{14}
```

原始支撑不需要第二项中的 $`n,s`$，无筛除版本则不能省去。

对有符号和移除这项概率权，先对两个部分分别求绝对上界。固定 $`A,B`$ 后，原始共同商表示的个数按

```math
 \sum_{h\ll X/Y}\tau(Ah+\lambda)\tau(Bh+\lambda)
 \ll (X/Y)L^3
```

计费。事实上用柯西和 $`\tau^2\le\tau_4`$，删掉四重分解的一个最大因子后，其余积 $`d\ll X^{3/4}`$。因 $`(A,\lambda)=1`$，$`d\mid Ah+\lambda`$ 时 $`(d,A)=1`$，$`h`$ 只有一个模 $`d`$ 的类。按 $`\tau_3(d)(X/(Yd)+1)`$ 求和即得结论。比较项在 $`|Bv-Aw|\ll Y`$ 的有界双向重数关系上用普通约数二次矩，得到 $`O(X L^3)`$，还需乘 $`O(L^{3A_0}/Y)`$。在两种绝对和中，$`A,B`$ 的数值对各至多 $`O(Y^2)`$ 个，每个数值唯一确定各带的未共享素数。故总上界

```math
 O_K\bigl(XY L^{3+2C_\infty+3A_0}\bigr)
```

足以乘 (14)。$`A,B`$ 共有一枚素数的数值对至多 $`O_K(Y^2/p_{\min})`$，按同样绝对界即可先删去原始项、最后恢复比较项。[O，第 04 节 1010–1115 行](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/04-memory.tex#L1010-L1115) 与 [H，第 14 页](https://arxiv.org/pdf/2611.12756v1#page=14)

### 6.3　参数次序

由 $`UV/d_0=XY`$ 和 $`O_K(L)`$ 个辅助块，(9)、(11) 合计给出

```math
 O_K(XY L^{-E_0+2C_2+1})+O_F(XY L^{-F+1}).
```

要任意固定对数精度 $`L^{-E}`$，先定 $`E_0>E+2C_2+3`$，再为 (8) 定主弧参数 $`A_0`$ 和带数 $`K`$。之后可以固定带指数及任意有限的 $`C_\infty`$，并取 $`F>E+3`$。所有超对数小量由增大 $`x`$ 的阈值吸收。没有要求 $`A_0`$ 或 $`K`$ 的下限反过来依赖 $`C_\infty`$。这尤其适用于把第二个系数减去一个依赖 $`A_0`$ 的有限维投影时。

## 7　有限复算与识别版本

[verify_roots.py](verify_roots.py) 使用 Python 标准库，命令为 `python verify_roots.py`。已运行通过以下精确检查。

| 复算项 | 检查量 |
|---|---:|
| 四次矩上界的模数 | 110 |
| 单位轨道稳定子 | 462,055 |
| 固定坐标同余图的基数，包含正负两个行列式号 | 19,566 |
| CRT 后的傅里叶相位剩余类多重集 | 4,560 |
| 具有联合均匀核直线的特殊线性群矩阵 | 21,174 |
| 补列与位置比值的精确分数恒等式 | 68,265 |
| 移位升维的本原例、因共享撞素数而排除的例 | 50、20 |
| 两带有序共享表的全部选择、合格选择 | 625、36 |

这些枚举检验变量转置、符号、同余和归一化，没有用有限样本代替渐近界。核对的 O 论文 PDF 的 SHA-256 为 `4B54D35506A1928022AC21E6D270D30F6533423DDC5990975270A1E39A87BCE7`。源文件第 03 节与第 04 节的 Git 对象摘要依次为 `56a5d97f409b6fd8285db37314d077be65d8a558`、`18af50ff897e699e5b7359bbc2e2db3186e9440a`。
