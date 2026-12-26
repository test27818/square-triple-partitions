# 六素数参数族的逐点下界和大端去集中

## 1　参数与结论

记 $`Q=\sqrt X,\ L=\log X,\ I=(X/100,X]\cap\mathbb Z`$。先固定正整数 $`J`$、$`0.1<a_1<\cdots<a_J<0.2`$，取

```math
 \mathcal P_j=\{\ell\text{ 素数}:\exp(L^{a_j})\le\ell\le\exp(2L^{a_j})\},
\quad V_j=\sum_{\ell\in\mathcal P_j}\ell^{-1},\quad
 W(e)=\prod_{j=1}^J\frac{\#\{\ell\in\mathcal P_j:\ell\mid e\}}{V_j}.
```

允许把 $`L`$ 在标记带的定义内换为 $`\log(XQ)`$。固定参数下各带终于互不相交，$`V_j\to\log 2`$。写 $`\mathscr A`$ 为从每带各取一个素数的乘积，$`v=\prod_j V_j^{-1}`$，则

```math
 W(e)=v\sum_{\mathscr A\mid e}1,\qquad
 \mathscr A=X^{o(1)},\qquad v\sum_{\mathscr A}\mathscr A^{-1}=1.
\tag{1}
```

在此之后取充分大 $`X`$。以下所有 $`o(1)`$ 对各个网格和所列标签一致，允许依赖先固定的带参数。记 $`\chi(n)=n/\varphi(n)`$。

**四维乘法网格。** 固定 $`r=1.001`$，各尺度 $`H_j=r^{n_j}`$，$`j\in\{1,2,3,12,13,23\}`$，其中 $`n_j`$ 为整数。独立选 $`n_1,n_{12},n_{13},n_{23}`$，使 $`(\log_X H_1,\log_X H_{12},\log_X H_{13},\log_X H_{23})`$ 的四个坐标分别落在

```math
 10^{-6}\big((409,394,400,406)+[-.1,.1]^4\big).
```

再置

```math
 n_2=n_1+n_{13}-n_{23},\qquad n_3=n_1+n_{12}-n_{23}.
```

于是 $`H_2,H_3`$ 的指数中心分别为 $`(403,397)10^{-6}`$，半宽至多 $`.3\cdot10^{-6}`$。总格数 $`\asymp L^4`$。每格内独立取六个素数 $`h_j\in[H_j,rH_j)`$，六个素数所用的整个指数带互不重叠。对 $`\{i,j,k\}=\{1,2,3\}`$，下标 $`ij`$ 与 $`ji`$ 等同。写

```math
 H=H_iH_{ij}H_{ik},\quad p_i=h_ih_{ij}h_{ik},\quad
 \mathcal H=\prod_sH_s,\quad h=\prod_s h_s.
```

这里 $`H`$ 的值与 $`i`$ 无关，$`H\le p_i<r^3H`$，$`\mathcal H\le h<r^6\mathcal H`$。粗略有

```math
 X^{.0011}<H<X^{.0013},\quad X^{.0023}<\mathcal H<X^{.00255},
 \quad X^{.00038}< H_j< X^{.00042}.
\tag{2}
```

将 $`I`$ 用固定多个互不重叠的 $`(uX,u'X]`$ 剖分，$`u'/u\le1.02`$。给定 $`x`$ 所在的这一段及六素数格，取正整数 $`d,e,m`$ 满足

```math
\begin{gathered}
 .20X/H\le d\le.21X/H,\qquad .90\sqrt u\,QH\le e\le.91\sqrt u\,QH,\\
 de=xhm+2,\qquad P^-(m)\ge X^\eta,\qquad \eta=.00001,
\end{gathered}
\tag{3}
```

其中 $`P^-`$ 为最小素因子。自动有 $`.1Q/\mathcal H\le m\le3 Q/\mathcal H`$。一行指一组 $`(x,(h_s)_s,d,e,m)`$，定义其三个解释

```math
 B_i=p_id,\qquad C_i=(h/p_i)m e,\qquad
 x B_i C_i+1=(de-1)^2.
\tag{4}
```

沿用“小端”表示 $`B_i`$，因为它的标记为三个小素数，“大端”表示 $`C_i`$，这些名称不指标签大小。$`B_i/X\in[.20,.211]`$，且由 $`C_i=(de-2)e/(xp_i)`$ 得 $`C_i/X\in[.15,.18]`$。若 $`x=B_i`$ 则 $`d\mid2`$，若 $`x=C_i`$ 则 $`e\mid2`$，均不可能。因此每个解释都给出 $`I`$ 内的真实组。$`p_i`$ 互异，故同一行的六个搭档也互异。

每行取归一权

```math
       q=Q^{-1} L^3\chi(x) W(e).
\tag{5}
```

在三个解释各放一份同样的权重，同一条边所得权重相加。以下陈述也可全部乘以 $`Q`$ 还原到未归一化的行权。

**定理。**

1. 对每个 $`x\in I`$，以它为根的行权总和 $`\gg1`$。这个下界常数可以独立于先固定的 $`J,a_j`$，充分大起点允许依赖它们。
2. 对每个 $`B\in I`$ 和每个 $`i`$，满足 $`B_i=B`$ 的行权总和 $`\ll1`$。常数同样可与标记带无关。
3. 全部真实组的最大加权度至多 $`X^{o(1)}`$，两个不同点的共度至多 $`X^{-1/2+o(1)}`$。
4. 对 $`S,T\subseteq I`$，$`\rho=(|S|+|T|)/X\le1`$，每个 $`i`$ 均有

```math
 \sum_{\text{行}} q\,{\bf1}_{x\in S}{\bf1}_{C_i\in T}
 \ll (|S|+|T|)(\rho^{.03}+X^{-c})
\tag{6}
```

其中 $`c>0`$ 为绝对常数，隐含常数允许依赖已固定的标记带。特别地，若 $`|S|,|T|=o(X)`$ 且 $`|T|=O(|S|)`$，则左边是 $`o(|S|)`$。此处没有把大端均匀性假定为小端的均匀性。

本稿只用[固定比例区间的素数定理](https://arxiv.org/abs/2108.10878)、[布伦–蒂奇马什不等式](https://arxiv.org/abs/2404.01003)、约数函数上界和初等傅里叶分析。下界所需的筛估计在第 2 节直接给出。

## 2　任意根的逐点下界

固定 $`x`$、一格及其中的六素数。写 $`n=x h`$，所以 $`n\asymp X\mathcal H`$。以下只数满足额外要求的 $`e`$，在最后恢复原来的非负权。固定一组 $`(\mathscr A,2n)=1`$ 的标记，令

```math
 e=\mathscr A p w,\qquad p\text{ 素数},\quad
 X^{.190}\le p\le X^{.192},\quad w\ \text{为奇数}.
```

将 $`p`$ 范围分成公比 $`r`$ 的完整段 $`[P,rP)`$，舍去最后的不足一段。每段取

```math
 .900\sqrt u\,QH/(\mathscr A P)\le w\le
 .905\sqrt u\,QH/(\mathscr A P).
```

这样必有 (3) 的 $`e`$ 位置要求。记 $`D`$ 为 (3) 的 $`d`$ 区间中的整数个数，$`W_P`$ 为上列 $`w`$ 区间包含的全部整数个数（还未筛奇数），$`\pi_P`$ 是该段中不整除 $`n`$ 的素数个数。

### 2.1　筛前对每个小模数的计数

取平方自由 $`s\le X^{.001}`$，素因子均小于 $`X^\eta`$。记 $`S_s`$ 为以上所限 $`(p,w,d)`$ 使 $`de\equiv2\pmod{ns}`$ 的个数（含所有完整段）。若 $`(s,\mathscr A)>1`$，则 $`S_s=0`$。其余情况若同余式有解，则 $`(pw,2ns)=1`$，因为 $`pw`$ 为奇数且 $`(pw,ns)`$ 整除 $`2`$。令

```math
 Y_{\mathscr A}=\frac Dn\frac{\varphi(2n)}{2n}\sum_P\pi_P W_P.
```

我们证明

```math
 S_s=Y_{\mathscr A} g(s)+
       O\!\left(\frac{Q}{\mathcal H\mathscr A}\,X^{-.009}\right),
\tag{7}
```

其中 $`g`$ 为平方自由数上的乘性函数，

```math
 g(\ell)=
 \begin{cases}
 0,&\ell\mid\mathscr A,\\
 1/\ell,&\ell\mid2n,\\
 (1-1/\ell)/\ell,&\text{其余素数}.
 \end{cases}
```

此外

```math
 Y_{\mathscr A}\asymp \frac{Q}{\mathcal H\mathscr A}\frac{\varphi(x)}x .
\tag{8}
```

这是因为 $`\pi_P\asymp P/L`$、有 $`\asymp L`$ 个完整段，且六个额外大素数与因子 2 对欧拉乘积只改动常数。

**逆元估计。** 固定一段，令 $`M=ns`$，$`p,w`$ 在各自的合格集上独立均匀选取。用 $`w`$ 倒数的二重和与 $`p`$ 倒数的三重和。$`w`$ 尺度是 $`X^{b}`$，其中 $`b=\log_X(QH/(\mathscr A P))`$，故 $`.3090<b<.312`$ 对充分大 $`X`$ 成立。设 $`a=\log_X P`$。清分母时有

```math
 3b<1,\quad 5a<1,\quad M\gg X,\qquad M\ll X^{1.00355}.
```

因此两种和在模 $`M`$ 下的相等必为有理数相等。给定 $`1/w_1+1/w_2`$ 写为既约 $`a_0/b_0`$，则

```math
 (a_0w_3-b_0)(a_0w_4-b_0)=b_0^2
```

使其余有序对至多有 $`X^{o(1)}`$ 种。三素数倒数和的相等用清分母后逐素数取模，必为同一多重集。可取的 $`w`$ 数是 $`W_P\varphi(2M)/(2M)+O(\tau(2M))=X^{b+o(1)}`$，可取的 $`p`$ 数是 $`X^{a+o(1)}`$。两次凸性与柯西不等式见 [辅助估计](mixing.md) 第 1.1 节，这里给出的碰撞概率分别为 $`X^{-2b+o(1)}`$、$`X^{-3a+o(1)}`$，故

```math
 \big|\mathbb E e_M(2j\overline{\mathscr A}\,\overline p\,\overline w)\big|
 \le X^{-(2b+3a-1.00355)/12+o(1)} (2j,M)^{1/12}.
```

横线为模逆，$`e_M(v)=\exp(2\pi i v/M)`$。这里 $`(2b+3a-1.00355)/12>.015`$。用区间指示的傅里叶展开和
$`\sum_{1\le j\le M}(2j,M)^{1/12}/j\ll \tau(M)\log(2M)`$，
命中 $`d`$ 区间的概率等于 $`D/M+O(X^{-.014})`$。

逐段乘回合格 $`p,w`$ 的数目。替换 $`w`$ 的互素计数所产生的误差至多 $`X^{.192+o(1)}`$。上述傅里叶误差合计为 $`O((QH/\mathscr A)X^{-.014})`$，由 $`\mathcal H H\le X^{.00385}`$，满足 (7) 的余项。主项中

```math
 \frac1s\frac{\varphi(2ns)/(2ns)}{\varphi(2n)/(2n)}=g(s)
```

对 $`(s,\mathscr A)=1`$ 成立，从而证毕。

### 2.2　筛去 $`m`$ 的小素因子

取 $`z_0=X^\eta`$，把 $`<z_0`$ 的素数按

```math
 z_0^{2^{-j-1}}\le\ell<z_0^{2^{-j}},\qquad j=0,1,\ldots
```

分块，只取非空块。任一块 $`\sum g(\ell)\le 4`$。事实上 $`\sum_{\ell\le T}\log\ell/\ell\le2\log T`$ 可由 $`\lfloor T\rfloor!`$ 中每个素数的倍数个数下界 $`T/(2\ell)`$ 得出。故每块 $`\prod (1-g(\ell))\ge e^{-8}`$。

在第 $`j`$ 块设 $`l_j=32+2j`$，$`n_j(m)`$ 为该块整除 $`m`$ 的素数个数。置

```math
 U_j=\sum_{i=0}^{l_j}(-1)^i\binom{n_j(m)}i,\qquad
 E_j=\binom{n_j(m)}{l_j}.
```

由容斥，$`U_j-E_j\le {\bf1}_{n_j=0}\le U_j`$ 且 $`U_j\ge0`$。分块相乘并望远镜展开，

```math
 {\bf1}_{P^-(m)\ge X^\eta}
 \ge\prod_j U_j-\sum_j E_j\prod_{i\ne j}U_i.
\tag{9}
```

每个展开项只涉及 $`s\le X^{\eta\sum_j l_j2^{-j}}=X^{68\eta}<X^{.001}`$，每个 $`s`$ 的系数绝对值至多为块数加一。代入 (7) 后总余项为 $`o(Y_{\mathscr A}/L)`$。对主项的计算，视各个素数的整除事件为独立概率 $`g(\ell)`$，这只是利用 $`g`$ 的乘性。每个 $`U_j`$ 的期望至少为该块的 $`\prod(1-g(\ell))`$，$`E_j`$ 的期望至多 $`4^{l_j}/l_j!`$，且 $`\sum_j e^8\,4^{l_j}/l_j!<1/2`$。故筛后计数至少是

```math
 \tfrac12 Y_{\mathscr A}\prod_{\ell<X^\eta}(1-g(\ell))-o(Y_{\mathscr A}/L)
 \gg Y_{\mathscr A}/L.
```

最后一步用 $`g(\ell)\le 1/\ell`$ 和梅滕斯乘积下界。这个下界也可由 $`s_0=1+1/\log z_0`$ 的 $`\zeta(s_0)\ll\log z_0`$ 得出，因为两欧拉乘积的对数之差至多
$`O(1+\sum_{\ell\le z_0}\log\ell/(\ell\log z_0))=O(1)`$。

### 2.3　乘回标记与全部网格

对同一 $`\mathscr A,e`$，辅助素数 $`p`$ 的选择数有绝对上界，由 $`p\mid e,\ p\ge X^{.190}`$ 即知。由 (1)，$`(\mathscr A,2n)=1`$ 约束下的标记倒数权仍为 $`1-o(1)`$，因为每带中整除 $`2n`$ 的素数倒数和至多 $`O(L\exp(-L^{a_j}))`$。固定 $`x`$ 和六素数后，乘回标记的 $`W(e)`$ 权至少为

```math
 \gg \frac{Q}{\mathcal H L}\frac{\varphi(x)}x .
```

每格有 $`\gg\mathcal H/L^6`$ 种六素数取法，网格共有 $`\asymp L^4`$ 个。再乘 (5) 的其余部分，得到逐点行权下界 $`\gg1`$，常数与已固定的 $`J,a_j`$ 无关。

## 3　小端入度和总度上界

固定 $`B_i`$ 后，$`p_i\mid B_i`$ 给出有界多个 $`h_i,h_{ij},h_{ik}`$，因为它们都是大于 $`X^{.00038}`$ 的素数。固定其中一组，则 $`d,H`$ 已知。补全网格至多还有 $`O(L)`$ 种选择，只需给定 $`H_{jk}`$，另外两尺度由

```math
 H_j=H/(H_{ij}H_{jk}),\quad H_k=H/(H_{ik}H_{jk})
```

确定。每个补全网格中余下三个素数至多 $`O(\mathcal H/(H L^3))`$ 种。$`m\asymp Q/\mathcal H`$ 且粗糙，因此至多 $`O_\eta(Q/(\mathcal H L))`$ 种。后一估计只需从 $`m`$ 中取一个素因子再对剩下的粗糙数求倒数和。素因子至少 $`X^\eta`$，素数计数享有 $`L`$ 的除数，剩下的倒数和由 $`\prod_{X^\eta\le p\le X}(1-1/p)^{-1}=O_\eta(1)`$ 控制。

此时固定的 $`k_0=hm`$ 为奇数且 $`\asymp Q`$。由 $`de-xk_0=2`$，$`d`$ 与 $`k_0`$ 必互素。固定 $`\mathscr A\mid e`$ 后也必有 $`(\mathscr A,k_0)=1`$。故 $`e/\mathscr A`$ 在模 $`k_0`$ 的一个剩余类，候选的 $`x`$ 在步长 $`d\mathscr A`$ 的等差数列上，长度 $`O(H/\mathscr A)`$。这里 $`\mathscr A=X^{o(1)}`$，即使忽略 $`x`$ 的分段限制，所有 $`e`$ 仍处于长度 $`O(QH)`$ 的区间。

有 $`(x,d\mathscr A)\mid2`$。利用 $`\chi(x)=\sum_{a\mid x}\mu^2(a)/\varphi(a)`$ 并对奇数 $`a`$ 计数，偶数部分至多多付因子 2，得

```math
 \sum_{x\text{ 在该数列}}\chi(x)
 \ll \sum_{a\le X}\frac1{\varphi(a)}
                \left(\frac{H}{\mathscr A a}+1\right)
 \ll H/\mathscr A .
\tag{10}
```

末步由 $`\sum_{a\le X}1/\varphi(a)\ll\log X`$ 和 $`\sum_a1/(a\varphi(a))<\infty`$ 得到。前式代入 $`\chi(a)/a`$ 后交换约数和即可，后式由 $`\varphi(a)\gg\sqrt a`$ 得到。再由 (1)，对 $`e,x`$ 的 $`\chi(x)W(e)`$ 加权计数至多 $`O(H)`$。故固定 $`B_i`$ 的行权总和至多

```math
 O\left(L\,\frac{\mathcal H}{H L^3}
       \frac{Q}{\mathcal H L}\,H\,\frac{L^3}{Q}\right)=O(1).
```

这里各补全格的 $`\mathcal H`$ 可不同，上界在格内已消去这一参数。

**共度与最大度。** 每个给定的真实三元组，在 (4) 中至多有 $`X^{o(1)}`$ 个原像。指定其位置后，平方根固定，从而 $`de`$ 固定，$`h m=(de-2)/x`$ 也固定。各因子都只能有约数函数量级的选择，网格由素数确定。式 (5) 的单行权至多 $`X^{-1/2+o(1)}`$。固定 $`a,b\in I`$ 后，平方根 $`u`$ 满足 $`u^2\equiv1\bmod ab`$、$`u=O(X^{3/2})`$，模数 $`ab\asymp X^2`$。模奇素数幂至多两个根、二的幂至多四个，故中国剩余定理给出 $`X^{o(1)}`$ 个可能，证明共度上界。固定 $`a`$ 改用模 $`a`$ 的根，至多有 $`X^{1/2+o(1)}`$ 个 $`u`$，对 $`(u^2-1)/a`$ 再作约数分解，得到最大度上界。

## 4　大端的小集估计

下面只写 $`C_i`$ 为大端时的估计。固定 $`C=C_i`$。由

```math
 C=h_j h_k h_{jk}m e
```

和 $`m`$ 的粗糙性，$`h_j,h_k,h_{jk},m,e`$ 只有 $`O_\eta(1)`$ 种选择。原因是大于等于 $`X^\eta`$ 的素因子计重至多 $`1/\eta`$ 个。对每种选择，先知三个网格坐标 $`n_j,n_k,n_{jk}`$。其余三个坐标满足

```math
 n_i+n_{ik}=n_j+n_{jk},\qquad
 n_i+n_{ij}=n_k+n_{jk},\qquad
 n_i+n_{ij}+n_{ik}=\log_r(Q/m)-n_j-n_k-n_{jk}+O(1).
\tag{11}
```

末式由 $`m\asymp Q/\mathcal H`$ 而来。故只余有界多个网格。与小端所用的 $`O(L)`$ 个格不同，此处不能额外放宽一维。

### 4.1　投影到模 $`e`$ 的剩余类

固定 (11) 前的分解和一个允许的网格。令 $`\lambda=h_j h_k h_{jk}m`$，$`p=p_i=h_i h_{ij} h_{ik}`$。必要条件是

```math
 \lambda p\asymp Q,\qquad (\lambda p,e)=1,\qquad
                       x\equiv-2\overline{\lambda p}\pmod e,
\tag{12}
```

第二项用 $`\lambda p`$ 为奇数。并有 $`e\asymp Q H`$。对 $`x`$ 取非负权 $`f(x)=\chi(x){\bf1}_S(x)`$，大端取 $`w(C)=W(C){\bf1}_T(C)`$，用 $`W(e)\le W(C)`$。放宽 $`d,e`$ 区间和 $`x`$ 的相互限制，仅保留 (11)、(12) 及 $`e\asymp QH`$，就有以下上界

```math
 \frac1Q\sum_{C\in T}w(C)
   \sum_{\text{分解和格}}\ 
   \sum_{p} L^3 f_e(-2\overline{\lambda p}),\qquad
         f_e(a)=\sum_{x\equiv a\ (e)} f(x).
\tag{13}
```

这里 $`p`$ 按三个素数的规定计，排除不互素情形，$`\sum_p L^3\ll H`$。若 $`\rho=0`$ 无需证明。下面假设 $`0<\rho\le1`$。

对任意固定整数 $`v\ge1`$，

```math
 \sum_{x\le X}\chi(x)^v+\sum_{C\le X}W(C)^v\ll_v X .
\tag{14}
```

标记带参数可进入隐含常数。第一项展开乘积，用
$`\prod_{\ell}(1+((1-1/\ell)^{-v}-1)/\ell)<\infty`$。第二项展开后按相同素数的重合方式计数，各带倒数和有界。又若 $`\tau_R(C)=\#\{s\mid C:R\le s<2R\}`$，则

```math
 \sum_{C\le X}\tau_R(C)^v\ll_v X(\log(2R))^{O_v(1)}.
\tag{15}
```

事实上可用只含 $`<2R`$ 素数的全部约数数目作上界。展开 $`v`$ 次幂，给每组约数以其最小公倍数的倒数作权，欧拉乘积每个局部因子是
$`1+\sum_{a\ge1}((a+1)^v-a^v)\ell^{-a}=1+O_v(1/\ell)`$。
由 (14)、(15) 和 Hölder，对每个固定 $`\epsilon>0`$ 均有

```math
 \|f\|_1+\|f\|_2^2+\sum_C w(C)\ll_\epsilon X\rho^{1-\epsilon},\qquad
 \sum_C w(C)^2\tau_R(C)\ll_\epsilon X\rho^{1-\epsilon}R^\epsilon .
\tag{16}
```

### 4.2　大分母

将 $`f_e`$ 做傅里叶反演，按既约分母 $`s\mid e`$ 归并。记 $`P_0=X^{.002}`$，先估 $`s>P_0`$ 的部分。由辅助估计式 (8)，在所有 $`e\ll Q X^{.0013}`$、所有模 $`e`$ 的剩余类上，该部分的平方和至多

```math
 X^{o(1)}(X/P_0+QX^{.0013})|S|.
```

这里按 $`e`$ 的倍长段相加，用了 $`\chi(x)=X^{o(1)}`$。另一侧，在每个 $`e`$ 上把 $`L^3 w(C)`$ 放到 (12) 的类。每个类的重数至多 $`X^{o(1)}`$。若类相同，$`\lambda p`$ 模 $`e/(2,e)`$ 相等，而 $`\lambda p=O(Q)=o(e)`$，所以这个整数完全确定。再对它作约数分解便恢复六素数和 $`m`$，连同 $`e`$ 确定 $`C`$。故全部平方和至多

```math
 X^{o(1)} X^{.0013}|T|.
```

柯西不等式并除以 $`Q`$，得到大分母贡献至多

```math
 X^{-.00035+o(1)}\sqrt{|S||T|}.
\tag{17}
```

### 4.3　中、小分母

记

```math
 E_s=\sum_{a\bmod s}^{*}|\widehat f(a/s)|^2,\qquad
 U_s=\sum_{\substack{C\in T\\s\mid C}}w(C),\qquad
 \widehat f(t)=\sum_x f(x)\exp(2\pi i tx).
```

在 $`R\le s<2R,\ s\le P_0`$ 内，用辅助估计式 (6)、(16) 得

```math
 \sum_s E_s\ll_\epsilon X^2\rho^{1-\epsilon},\qquad
 \sum_s U_s^2\ll_\epsilon X^2\rho^{1-\epsilon} R^{-1+\epsilon}.
\tag{18}
```

第二式在每个 $`s`$ 先用柯西不等式，倍数个数至多 $`X/s`$，再用 (16)。需要保留单个分母的幂次时也有

```math
 \sum_s E_s\ll X^{1+o(1)}|S|,\qquad
 \sum_s U_s^2\ll X^{1+o(1)} |T|/R.
\tag{19}
```

对固定的 (11) 数据和 $`s\mid e`$，正交性给出

```math
 \sum_{a\bmod s}\left|\sum_p L^3 e_s(2a\overline{\lambda p})\right|^2
 \le s L^6 \#\{p,p':p\equiv p'\pmod{s/(s,2)}\}.
```

当 $`s\le X^{.00015}`$，固定另两个素数，只对第三个素数用布伦–蒂奇马什不等式。该素数区间尺度大于 $`X^{.00038}`$，三个素数均大于 $`s`$，故任一相应类的 $`p'`$ 的 $`L^3`$ 加权个数至多 $`O(H/\varphi(s))`$。因此上界为 $`O(H^2 s/\varphi(s))`$。当 $`s>X^{.00015}`$，因三个素数的分解重数有界，直接计数给出上界 $`X^{o(1)}H^2(1+s/H)`$。

对每个 $`s`$ 在 $`a`$ 上用柯西不等式。由 (13) 的 $`1/Q`$ 和反演的 $`1/e\asymp 1/(QH)`$，上述频率平方和开根后消去 $`H`$。又 $`s\mid e`$ 必有 $`s\mid C`$。因此当 $`s\le X^{.00015}`$，由 (18)，本块对 (13) 的贡献至多

```math
 \ll_\epsilon \frac{R^\epsilon}X\sum_s U_s E_s^{1/2}
 \ll_\epsilon X\rho^{1-\epsilon} R^{-1/2+2\epsilon}.
\tag{20}
```

当 $`X^{.00015}<s\le P_0`$，由 (19) 得本块贡献至多

```math
 X^{o(1)}
 \left(R^{-1/2}+X^{-.0011/2}\right)\sqrt{|S||T|}.
\tag{21}
```

于是 (21) 各块合计有幂次节省。跨分界的倍长段按分界截开即可。

最后对 $`s\le \min(\rho^{-1/10},X^{.00015})`$ 不用 (20)，直接以 $`\|f\|_1`$ 控制每个傅里叶和，以 $`O(H)`$ 控制 $`p`$ 的总权，并以 $`\rho^{-1/5}`$ 控制频率个数。由 (16)，贡献至多

```math
 \ll_\epsilon X^{-1}\rho^{-1/5}\|f\|_1\sum_C w(C)
 \ll_\epsilon X\rho^{2-2\epsilon-1/5}.
\tag{22}
```

取 $`\epsilon=.005`$，(20) 只在 $`R\gg\rho^{-1/10}`$ 相加，合计至多 $`O(X\rho^{1.044})`$。结合 (17)、(21)、(22) 得到 (6)，例如可用 $`c=.00004`$。定理证毕。

## 5　范围说明

六素数的作用在 (11) 中是可核验的秩条件。若只用两个同一倍长区间的素数 $`h_1,h_2`$，另令 $`m`$ 粗糙，$`x h_1 h_2m+2=de`$，则单个大端 $`C=h_2 m e`$ 的全部可能标签数在一个 $`H`$ 块至多为

```math
 O\left(\frac H{\log X}\cdot\frac{Q}{H^2\log X}\cdot QH\right)
    =O(X/\log^2 X).
```

即使遍历 $`O(\log X)`$ 个块，总支撑仍是零密度。六素数方案保留了重叠的标签选择，并让固定大端后剩余的网格参数有界。本文不从大端估计推断小端的任意小集扩张；小端的三个解释需合用。
