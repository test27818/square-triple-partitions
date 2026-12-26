# 双大素数族的整端度数

## 1　结论与记号

取 $`0<\alpha<\beta\le1`$，$`I_N=(\alpha N,\beta N]`$，$`\lambda=\beta-\alpha`$。取固定 $`0<\delta<1/8`$ 和有限个区间的并 $`\mathcal T\subset[\delta,1/4-\delta]`$。记

```math
 K=N^{1/2},\quad x=NK,\quad L=\log x,\quad L_N=\log N,\quad
 Z=\exp(L^{0.24}),\qquad V(Z)=\prod_{\ell\le Z}(1-1/\ell).
```

$`\ell`$ 仅表示素数。取 $`P,y`$ 素，$`p,q`$ 为自由正整数，满足

```math
 Py=pqc+2,\qquad a=pP,\quad b=qy,\qquad a,b,c\in I_N,\qquad
       \log_N q\in\mathcal T .
```

写 $`A=a/N,\ B=b/N,\ C=c/N`$。固定 $`R\ge3`$，置

```math
 D=2\prod_{3\le\ell\le R}\ell,\quad
 W_R(h)=\frac85\mathbf1_{2\nmid h}\prod_{3\le\ell\le R}w_\ell(h),\quad
 w_\ell(h)=
 \begin{cases}
 (\ell-1)/\ell,&\ell\mid h,\\
 (\ell-1)^2/(\ell(\ell-2)),&\ell\nmid h.
 \end{cases}
```

取带参数边权

```math
        \frac{4\sqrt{ABC}}{\lambda^2}
        \frac{(\log P)(\log y)}{K L_N}\ W_R(pqc).                       \tag{1}
```

令 $`d_{c,R}(v)`$ 是仅计 $`c=v`$ 的边权和。这里 $`P,y`$ 都是大奇素数，$`pqc`$ 必奇，所以三端都奇。两个大素数互异，因为 $`y/P\gg N^{2\delta}`$。$`(Py,pqc)=1`$ 且 $`p,q>1`$，保证只有 $`c`$ 整除 $`Py`$ 或 $`Py-2`$ 中的一数，且 $`a\ne b`$，后者也由 $`P\nmid qy`$ 得到。

定义

```math
 h_\ell(v)=
 \begin{cases}
 \ell/(\ell-1),&\ell\mid v,\\
 1+1/(\ell(\ell-1)),&\ell\nmid v,
 \end{cases}\qquad
 G_R(v)=\frac45\mathbf1_{2\nmid v}\prod_{\ell>R} h_\ell(v).
```

乘积收敛，因为 $`v`$ 只有有限个素因子。我们证明对每个固定 $`R`$

```math
 \frac1N\sum_{v\in I_N}|d_{c,R}(v)-2|\mathcal T|G_R(v)|=o(1),             \tag{2}
```

从而

```math
 \limsup_{N\to\infty}\frac1N\sum_{v\in I_N}
  \left|d_{c,R}(v)-2|\mathcal T|\frac45\mathbf1_{2\nmid v}\right|
                  \ll_{\alpha,\beta} |\mathcal T|/R.                   \tag{3}
```

主项中的 $`|\mathcal T|`$ 为区间总长度。这样在 [近满稿 (8)](near-perfect.md) 的约定下，整端的局部因子是 $`(4/5)\mathbf1_{\rm 奇}`$，可在 $`N`$ 之后令 $`R\to\infty`$。若固定 $`R`$，未校正素数处确有正偏差，不能删去乘积后仍声称 $`o(1)`$。

**解析依赖。** 只需要 [替换稿第 1.1 节的式 (2)](replacement.md) 在第二因子为素数时的情形。此时两个因子均无 $`\le Z`$ 的素因子，无需该稿中对第二因子支撑的推广。所引用的是 [Hu、Lü、Wang、Wu 第 4.1 节第 12 至 15 页](https://arxiv.org/pdf/2611.12756v1#page=12) 证明中 $`a=2`$ 的二次矩估计及其所用的 [OpenAI 第 3 至 5 节](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/paper.pdf)。不对任意 $`b_c`$ 假设乘法不变性。去标记另外用到[布伦–蒂奇马什不等式](https://arxiv.org/pdf/2404.01003#page=1)。

## 2　先以 $`q`$ 为标记来源，替换 $`y`$

将 $`q`$ 切为倍长块，允许端点截短。令

```math
 q\asymp U,\quad p\asymp S=K/U,\quad P\asymp M=KU,\quad y\asymp Y=N/U,
 \qquad N^\delta\le U\le N^{1/4-\delta}.
```

这些尺度由 $`AB=(pq/K)^2 C+2(pq/K)/N^{3/2}`$ 得到。特别是 $`M\le N^{3/4-\delta}`$，$`Y/K=S\gg N^{1/4+\delta}`$，$`MY=x`$。固定尺度的紧范围上下常数，误差一致于 $`U`$。记

```math
       \pi_*(m)=(\log m)\mathbf1_{m\ {\rm prime}},\qquad
       \nu(m)=\mathbf1_{P^-(m)>Z}/V(Z).
```

先在 $`p,P,y,c`$ 的任意矩形上证明

```math
 \sup_{|b_c|\le1}\left|
 \sum_{Py-2=pqc} (\log P)(\pi_*(y)-\nu(y))W_R(pqc)b_c
                    \right|=o(x).                                    \tag{4}
```

这里和下文的 $`P`$ 始终取素数。特别地，(4) 暂不限制 $`q`$，由方程仍自动有 $`q\asymp U`$。

### 2.1　插入标记

取 [替换稿第 1.1 节](replacement.md) 的 $`k`$ 个不交素数带 $`\mathcal P_i`$，即 $`\exp(L^{a_i})\le\ell\le\exp(2L^{a_i})`$，其中 $`0.1<a_1<\cdots<a_k<0.2`$。记 $`V_i=\sum_{\ell\in\mathcal P_i}1/\ell\sim\log2`$，$`v_0=\prod_i V_i^{-1}`$。插入

```math
            H(q)=\prod_{i=1}^k \frac{\sum_{\ell\in\mathcal P_i}
                              \mathbf1_{\ell\mid q}}{V_i}.
```

展开即取 $`q=A_0 q'`$，$`A_0`$ 为每带选一素数的乘积。标记均大于 $`R`$，故 $`W_R(pqc)=W_R(pq'c)`$。把 $`A_0`$ 作光滑倍长分块，分割函数记为 $`\eta(A_0/T)`$，其中 $`T=N^{o(1)}`$。设

```math
              F(h)=W_R(h)\sum_{p q' c=h} b_c ,
```

内和保留 $`p,c`$ 的区间，$`q'`$ 不限。把 $`P,y`$ 切成有界个倍长子块，取

```math
 \alpha_y=\mathbf1_{I_y}(y)
       (\mathbf1_{y\ {\rm prime}}-\nu(y)/\log y),\qquad
 \beta_P=\mathbf1_{I_P}(P)\mathbf1_{P\ {\rm prime}}\log P/L.
```

则 $`|\beta_P|\le1`$，且 $`P>Z`$。所引二次矩给出

```math
  \sum_h\left|v_0\sum_{Py-2=A_0h}\eta(A_0/T)\alpha_y\beta_P\right|^2
                   \ll xT L^{-30}.                                    \tag{5}
```

先取足够大的固定 $`k`$，其下限与带指数无关。因 $`|F(h)|\ll_R\tau_3(h)`$，$`h\ll x/T`$，其平方和至多 $`O_R((x/T)L^8)`$，用 $`\tau_3^2\le\tau_9`$。对 $`h`$ 作柯西后所得上界是 $`O_R(xL^{-11})`$。恢复 $`\log P`$ 乘 $`L`$，恢复 $`\log y`$ 用分部求和损失 $`O(L)`$，再加 $`O_k(L)`$ 块仍为 $`o(x)`$。故 (4) 插入 $`H(q)`$ 后成立。由于另一因子 $`P`$ 本身为素数，完全不用排除 $`P`$ 中的标记素因子或除以相应避除密度。

### 2.2　去标记时必须保留两处素数的正确量级

固定 $`p,q,P`$，写 $`m=pq\asymp K`$，$`P>m`$。若 $`m`$ 偶，则正权下没有解。若 $`m`$ 奇，$`y`$ 落在模 $`m`$ 的可逆类 $`2\overline P`$，故对 $`\rho=\pi_*,\nu`$ 都有

```math
             \sum_{\substack{y\asymp Y\\Py\equiv2\bmod m}}\rho(y)
                         \ll_\delta \frac{Y}{\varphi(m)}.             \tag{6}
```

对于素数，这是布伦–蒂奇马什不等式，因为 $`\log(Y/m)\gg L`$。对于粗糙数，取偶数 $`j=2\lceil(\log L)^2\rceil`$ 阶的上容斥。整除 $`m`$ 的素数无需筛掉，其余 $`d\mid\prod_{\ell\le Z}\ell,\ (d,m)=1,\ \omega(d)\le j`$ 给出一条模 $`dm`$ 的级数。计入 $`V(Z)^{-1}`$，取整总损失至多 $`O(V(Z)^{-1} Z^j)=N^{o(1)}`$。主项因子为

```math
 \frac1{V(Z)}\left(\prod_{\ell\le Z,\ \ell\nmid m}(1-\ell^{-1})
                      +O_A(L^{-A})\right)\ll \frac{m}{\varphi(m)} .
```

这里 $`A`$ 任意大，尾项由 $`(\sum_{\ell\le Z}1/\ell)^j/j!`$ 控制。这个证明对 $`Y`$ 内任意子区间也给出长度除以 $`\varphi(m)`$ 的常数倍加 $`N^{o(1)}`$。以下只用整块的 (6)。

写 $`u(n)=n/\varphi(n)`$。用 $`u(pq)\le u(p)u(q)`$ 和

```math
                 \sum_{n\le X} u(n)^2\ll X                          \tag{7}
```

即可控制共同因子。(7) 由展开 $`\prod_{\ell\mid n}(1+((1-1/\ell)^{-2}-1))`$ 后用 $`\lfloor X/d\rfloor\le X/d`$ 得到，因为对应欧拉乘积的偏差和为 $`O(\sum_\ell\ell^{-2})`$。

对任何非负函数 $`J(q)`$，去掉 $`c`$ 的区间但保留 $`y\asymp Y,\ p\asymp S,\ q\asymp U`$。由 (6)、(7) 得

```math
 \begin{aligned}
 \sum_{Py-2=pqc}(\log P)\rho(y) J(q)
 &\ll MY\sum_{p\asymp S}\frac{u(p)}p
                \sum_{q\asymp U}\frac{u(q)}q J(q)\\
 &\ll x\left(\frac1U\sum_{q\asymp U}J(q)^2\right)^{1/2}.              \tag{8}
 \end{aligned}
```

只对奇 $`p q`$ 计数，非负上界可放宽到所有 $`p,q`$。每个 $`P,y,p,q`$ 对应至多一个 $`c`$。式 (8) 的第一步使用 $`\sum_{P\asymp M}\log P\ll M`$，它避免了去标记损失一个对数。

取 $`B_0`$ 套互不相交的素数带，每套 $`k`$ 个，各指数全异。记 $`H_i(q)`$ 为第 $`i`$ 套的标记，$`\bar H=B_0^{-1}\sum_i H_i`$。在完整的固定比例 $`q`$ 块上，

```math
 \mathbb E H_i=1+o(1),\quad
 \mathbb E H_i H_j=1+o(1)\quad(i\ne j),\quad
 \mathbb E H_i^2\ll_k1 .
```

展开后对每个至多 $`2k`$ 个标记素数组成的最小公倍数按倒数计数。所有取整误差除以 $`U`$ 后合计 $`N^{o(1)}/U=o(1)`$。同带二次矩按倒数计的上界为 $`V_i+V_i^2`$，故对角主项上界独立于带指数。由此
$`\mathbb E(1-\bar H)^2\ll_k B_0^{-1}+o_{B_0,k}(1)`$。
用 (8) 分别取 $`J=|1-\bar H|`$ 与 $`J=1`$。前者控制去标记的误差，后者给出不带标记的 $`O(x)`$ 质量上界。先令 $`N\to\infty`$，再令 $`B_0\to\infty`$，即得 (4)。

### 2.3　换回矩形

(4) 也适用于 $`p,q,P,c`$ 矩形，此时 $`y`$ 仅由方程确定。在原坐标下 $`q/U=(Py-2)/(pcU)`$ 是归一化紧集上的一致光滑函数。对边界层 $`|q/U-u_0|\le\xi`$，在 (8) 中取对应的指示函数，得到每种非负测度下 $`O(x\sqrt{\xi+1/U})`$ 的质量。固定 $`\xi`$ 用原坐标的矩形阶梯函数夹逼 $`q`$ 的约束，把边界误差放到该上界中，最后令 $`\xi\downarrow0`$。固定连续权由同样的 $`O(x)`$ 总质量界处理。全程允许任意 $`b_c`$，故换回矩形后对 $`c`$ 的绝对误差和为 $`o(NK)`$。

## 3　粗糙数模型与高频

现在固定 $`p\in I_p,\ q\in I_q,\ P\in I_P,\ c\in J`$，前三个区间是相应固定倍长范围内的子区间，$`J\subset I_N`$ 为长 $`\asymp N`$ 的区间。下文实区间的长度记为 $`|I|`$，整数点数记为 $`\# I`$，$`\|\cdot\|_{r,J}`$ 用 $`(\# J)^{-1}`$ 归一化。令

```math
 \begin{aligned}
 F(c)&=\sum_{p,q,P}(\log P) W_R(pqc)\,
       \mathbf1_{P\mid pqc+2}\nu((pqc+2)/P),\\
 B_N&=\frac{(\# I_p)(\# I_q)}K\sum_{P\in I_P}\frac{\log P}P
   =\frac{|I_p||I_q|}K\int_{I_P}\frac{dP}P+o(1)=O(1).
 \end{aligned}
```

无整除时该项约定为零。只在最后一步用素数定理将 $`B_N`$ 换成积分，求低频时保留离散量。需要证明

```math
                       \|F/K-B_N G_R\|_{1,J}=o_R(1),                 \tag{9}
```

此处和下文 $`o_R(1)`$ 指固定 $`R`$ 后令 $`N\to\infty`$。

令 $`\mathscr D`$ 为无平方因子、素因子均不超过 $`Z`$ 且 $`\omega(d)\le j`$ 的整数集合，含 $`d=1`$。沿用第 2.2 节的偶数 $`j`$，故 $`\#\mathscr D,\max\mathscr D\le Z^j=N^{o(1)}`$。取

```math
                 \widetilde\nu(n)=
                V(Z)^{-1}\sum_{d\in\mathscr D,\ d\mid n}\mu(d),
```

相应地定义 $`\widetilde F`$。由相邻两阶容斥，$`0\le\nu\le\widetilde\nu`$。对固定 $`p,q,P`$ 且 $`pq`$ 奇，$`c\in J`$ 命中 $`\ell\mid (pqc+2)/P`$ 的多重条件可直接按 $`Pd`$ 计数。若 $`(pq,d)>1`$ 则无解，否则为一个类，因 $`P>pq`$ 且 $`P>Z`$。故以第 $`j`$ 阶控制差值，得到

```math
 \|\widetilde F/K-F/K\|_{1,J}
  \ll_R V(Z)^{-1}\left(
        \frac{(\sum_{\ell\le Z}1/\ell)^j}{j!}
         +\frac{M Z^j}{N}\right)\ll_{R,A_0}L^{-A_0}                 \tag{10}
```

对任意固定 $`A_0>0`$ 成立。

按 $`c\bmod D`$ 分开，把此剩余类只作为 $`W_R`$ 的参数。再按 $`k'=pq\bmod D`$ 分开。未乘回 $`c`$ 的剩余类指示前，$`\widetilde F/K`$ 是有界个如下形式的和乘以固定常数

```math
 \frac1K\sum_{z\ll M Z^j} b_z\sum_{k'\asymp K}\lambda_{k'}
                   \mathbf1_{z\mid k'c+2}.                          \tag{11}
```

这里 $`z=Pd`$，$`P\in I_P`$ 为素数，$`d\in\mathscr D`$。因为 $`P>Z`$，分解唯一，$`|b_z|\le V(Z)^{-1}\log P\ll L^2`$。$`\lambda_{k'}`$ 数 $`k'=pq`$ 的矩形内分解，限于 $`k'`$ 奇，故

```math
             \sum_{k'}|\lambda_{k'}|^2\le
             \sum_{k'\ll K}\tau(k')^2\ll K L^3.
```

没有使用 $`p,q`$ 各自为素数或互素的假设。

因 $`k'`$ 为奇数，(11) 的同余可解时 $`(k',z)=1`$。合并既约频率 $`a_0/r`$，傅里叶系数为

```math
 C_{r,a_0}=\frac1K\sum_{r\mid z}\frac{b_z}{z}
        \sum_{(k',z)=1}\lambda_{k'}e(2a_0\overline{k'}/r),
 \qquad e(t)=\exp(2\pi i t).
```

固定 $`z`$，对全部 $`a_0\bmod r`$ 用正交性，内和平方和至多

```math
           r\, O(1+K/r)\sum_{k'}|\lambda_{k'}|^2 .
```

确实碰撞要求 $`k'_1\equiv k'_2\bmod r/(2,r)`$，每类至多 $`O(1+K/r)`$ 项。再以向量三角不等式和 $`\sum_{r\mid z}|b_z|/z\ll L^3/r`$ 得

```math
            \sum_{a_0\bmod r}^*|C_{r,a_0}|^2
                    \ll L^9\left(r^{-2}+(K r)^{-1}\right).
```

星号表示既约分子。取 $`H=L^{40}`$。对 $`r>H`$ 分倍长块 $`\Delta<r\le2\Delta`$，按 [近满稿 (11)](near-perfect.md) 的间距估计，各块归一化均方至多

```math
          O\left(L^9(1+\Delta^2/N)(1/\Delta+1/K)\right).
```

由 $`\Delta\ll MZ^j\le N^{3/4-\delta+o(1)}`$，各块开根后相加仍为 $`o(1)`$。乘回 $`c`$ 的剩余类指示不增加每个误差项的二范数，低频的分母则至多乘以 $`D`$。因此

```math
       \widetilde F/K=\mathcal E u+E_{\rm hi},\qquad
       \|E_{\rm hi}\|_{2,J}=o_R(1),                                 \tag{12}
```

其中 $`\mathcal E`$ 把分母 $`\le DH`$ 的既约频率系数向量合成为 $`J`$ 上的指数和。所有分数取在 $`[0,1)`$。

## 4　低频直接按 $`p,q,c`$ 的完整小周期计数

这里 $`p,q`$ 皆自由，允许把截断筛同低频一起作有限环计算，避免要求粗糙数在任意大模数上等分布。对 $`a_0/r`$ 如 (12)，写

```math
 \mathfrak D=\operatorname{lcm}\!\left(D,\operatorname{lcm}_{r\le DH}r,
                                    \prod_{\ell\le Z}\ell\right).
```

它只定义一个有限概率模型，不在实际整数区间上按此巨大周期取整。记 $`\mathbb E_{\mathfrak D}`$ 为变量独立均匀于模 $`\mathfrak D`$ 的剩余环时的平均。

固定 $`d\in\mathscr D,\ P\in I_P`$，只需在模 $`l=\operatorname{lcm}(D,r,d)\le N^{o(1)}`$ 上拆开 $`p,q,c`$。因 $`P>l`$，$`P>pq`$，对固定 $`p,q`$ 每个 $`c\bmod l`$ 与 $`P\mid pqc+2`$ 的交是一个模 $`Pl`$ 的类，故数目为 $`(\#J)/(Pl)+O(1)`$。且 $`d\mid (pqc+2)/P`$ 等价于 $`d\mid pqc+2`$。对每个 $`p,q`$ 剩余类也按长度除以 $`l`$ 取整。于是

```math
 \begin{split}
 &\frac1{\#J}\sum_{c\in J}\frac{\widetilde F(c)}K e(-a_0c/r)\\
 &\quad=\frac{B_N}{V(Z)}
    \mathbb E_{\mathfrak D}\left[
        W_R(pqc)e(-a_0c/r)\sum_{\substack{d\in\mathscr D\\d\mid pqc+2}}\mu(d)
                              \right]+O_R(N^{-\delta+o(1)}).          \tag{13}
 \end{split}
```

例如三个取整误差在每个 $`d`$ 上除去 $`V(Z)^{-1}`$ 后的总界为
$`O_R(l(M/N+1/S+1/U))`$。这是先在固定 $`p,q`$ 下对 $`c`$ 的 $`l`$ 个类求和，再用 $`p,q`$ 各类计数相对整块的总变差 $`O(l/S+l/U)`$ 得到的，允许任意截短子区间。加上 $`N^{o(1)}`$ 个 $`d`$ 仍有幂次节省。各局部函数的平均能写成 $`\mathfrak D`$ 上的平均，因为每一项原只依赖于一个整除 $`\mathfrak D`$ 的小模数 $`l`$。

在有限模型中，奇素数 $`\ell`$ 满足 $`\Pr(\ell\mid pqc+2)=(\ell-1)^2/\ell^3\le1/\ell`$。二进处直接用 1 作上界。不同素数事件独立。用同一相邻阶容斥，(13) 中的截断和可换为 $`\mathbf1_{P^-(pqc+2)>Z}`$，逐频误差 $`O_{R,A_0}(L^{-A_0})`$ 对任意 $`A_0`$ 成立，因绝对值上界仅多了固定的 $`\|W_R\|_\infty`$。这里粗糙指示只表示每个 $`\ell\le Z`$ 均不整除该环元素。

**边缘密度。** 固定 $`c`$ 后平均另两个变量。二进因子为

```math
               \frac85\cdot 2\cdot\frac14\ \mathbf1_{2\nmid c}
                    =\frac45\mathbf1_{2\nmid c}.
```

奇 $`\ell\le R`$ 处固定 $`p,c`$，对 $`q`$ 平均

```math
        \frac{\ell}{\ell-1} w_\ell(p q c)\mathbf1_{\ell\nmid p q c+2}.
```

若 $`\ell\mid pc`$ 则恒为一，否则在 $`\ell`$ 个类中，一类为一、一类为零，另 $`\ell-2`$ 类均为 $`(\ell-1)/(\ell-2)`$。平均仍为一。对 $`R<\ell\le Z`$，若 $`\ell\mid c`$ 则直接得 $`\ell/(\ell-1)`$，若 $`\ell\nmid c`$，恰有 $`\ell-1`$ 对 $`(p,q)\bmod\ell`$ 使 $`pqc=-2`$，故得到

```math
          \frac{\ell}{\ell-1}\left(1-\frac{\ell-1}{\ell^2}\right)
                       =1+\frac1{\ell(\ell-1)}.
```

这个计算给出与 [双大素数拆端稿 (5)](../bulk/double_large.md) 相同的两个因子。令

```math
 G_{R,Z}(c)=\frac45\mathbf1_{2\nmid c}\prod_{R<\ell\le Z}h_\ell(c).
```

因此 (13) 右端为 $`B_N\mathbb E_{\mathfrak D}[G_{R,Z}(c)e(-a_0c/r)]`$ 加 $`O_{R,A_0}(L^{-A_0})`$。所有频率共用同一有限密度，故逐频的任意对数精度足以相加，而不同素数带来的系统偏差应作为一个向量整体估计。

## 5　从有限模型回到实际区间

在均匀有限环内写 $`h_\ell=1+\theta_\ell`$。直接由两个值可知

```math
 \mathbb E\theta_\ell=\frac1{\ell(\ell-1)}+\frac1{\ell^2}
       \ll\ell^{-2},\qquad \mathbb E\theta_\ell^2\ll\ell^{-3}.
```

对任意 $`R\le R'\le Z`$，用独立性计算均值和方差。尾乘积均值与一相差 $`O(1/R')`$，方差至多

```math
 \prod_{R'<\ell\le Z}(\mathbb E h_\ell)^2
 \left(\prod_{R'<\ell\le Z}
      \left(1+\frac{\operatorname{Var}(h_\ell)}{(\mathbb E h_\ell)^2}\right)-1\right)
                   \ll (R')^{-2}.
```

首段乘积的二阶矩绝对有界，故

```math
        \|G_{R,Z}-G_{R,R'}\|_{2,\mathfrak D}\ll 1/R'.                \tag{14}
```

常数与 $`R,R',Z`$ 无关。

固定 $`R'`$ 后令 $`N\to\infty`$。$`G_{R,R'}`$ 的周期为固定数，最终其全部频率均在 $`\mathcal E`$ 中。对分母 $`\le DH`$ 的频率，$`G_{R,R'}`$ 在 $`J`$ 上的实际内积与相应有限环内积之差为 $`O_{R'}(DH/N)`$，按两周期的最小公倍数取整即可。因此由有限帕塞瓦尔和 (13)、(14)，

```math
 \left\|\mathcal E^*\big(\widetilde F/K-B_N G_{R,R'}\big)\right\|_2
                      \ll 1/R'+o_{R,R'}(1).                        \tag{15}
```

这里 $`A_0=100`$ 足够处理 $`O_R(H^2)`$ 个频率，$`\mathcal E^*`$ 用 $`J`$ 上归一化内积定义。由几何级数，$`\mathcal E^*\mathcal E=I+o(1)`$ 在算子范数下成立，因每个非对角元 $`O_R(H^2/N)`$。代入 (12)，整个 $`E_{\rm hi}`$ 在 (15) 左侧的贡献至多 $`(1+o(1))\|E_{\rm hi}\|_{2,J}=o_R(1)`$。于是低频系数之差的二范数也至多 $`O(1/R')+o_{R,R'}(1)`$，从而

```math
       \|\widetilde F/K-B_N G_{R,R'}\|_{2,J}
                     \ll 1/R'+o_{R,R'}(1).                         \tag{16}
```

最后还须检查实际整数上的尾乘积。写

```math
 h_\ell(c)=a_\ell(1+\gamma_\ell\mathbf1_{\ell\mid c}),\quad
 a_\ell=1+\frac1{\ell(\ell-1)},\qquad
 \gamma_\ell=\frac{\ell-1}{\ell^2-\ell+1}.
```

在 $`1\le c\le N`$ 上，任何由整除指示组成的非负系数多项式的均值至多为独立模型均值，因为每个单项式都是一个整除指示，$`\lfloor N/d\rfloor/N\le1/d`$。应用于

```math
 \left(\prod_{R<\ell\le R'} h_\ell(c)\right)^2
 \left(\prod_{R'<\ell\le T}h_\ell(c)-1\right)^2
```

合法，因每个 $`a_\ell\ge1`$，尾部减一后所有系数仍非负。略去奇数指示，上述均值由同一独立模型的二阶矩估计至多 $`O((R')^{-2})`$，再令 $`T\to\infty`$。故实际区间上

```math
            \|G_R-G_{R,R'}\|_{2,J}\ll_J 1/R' .                       \tag{17}
```

结合 (10)、(16)、(17)，先令 $`N\to\infty`$ 再令 $`R'\to\infty`$ 得 (9)。特别地，对 (17) 取 $`R'=R`$ 得到 (3) 所需的 $`O(1/R)`$ 误差。这里 $`J`$ 长度为任意固定比例，后续做网格时先在每个固定格内完成 (9)，因此 (17) 的比例常数不会在令 $`R\to\infty`$ 时累加。

## 6　权重归一化与适用范围

由 (4)、(9)，对每个固定的 $`p,q,P,c`$ 矩形，带双素数权的整端计数在归一化 $`L^1(J)`$ 下为

```math
 \sum_{\substack{Py=pqc+2\\P,y\ {\rm prime}}}
       (\log P)(\log y)W_R(pqc)
       =G_R(c)\int\frac{dp\,dq\,dP}{P}+o_{L^1(J),R}(K).              \tag{18}
```

求和时 $`c`$ 固定。实积分与离散系数的替换用 $`B_N`$ 的素数定理及 (17)。按 $`p,q,P,c`$ 的归一化紧集作固定细网格，乘回 $`4\sqrt{ABC}/\lambda^2`$ 并限制 $`a,b,c\in I_N`$。两种权非负，故可用 (18) 的矩形上界控制端点条。具体地，在固定 $`p,q,c`$ 下，$`A=pP/N`$、$`B=q(pqc+2)/(PN)`$ 对 $`P/M`$ 单调，导数的绝对值均有正常数下界。宽度 $`\xi`$ 的归一化边界层在 $`dP/P`$ 下的长度为 $`O(\xi)`$，对 $`c`$ 平均用 (17) 给出的有界一阶矩。固定网格后各倍长块误差一致，再令网格宽度趋零。

在极限关系 $`AB=r_0^2 C,\ r_0=pq/K`$ 下，固定 $`c`$ 时

```math
      \frac{dp\,dq\,dP}{K P}
         =\frac{dq}{q}\frac{dr_0\,dA}{A}
         =\frac{dq}{q}\frac{dA\,dB}{2\sqrt{ABC}} .
```

这是雅可比绝对值，真实关系多出 $`2r_0/N^{3/2}`$ 的误差，由固定网格夹逼吸收。乘 (1) 的实权再对 $`A,B`$ 各积分长度 $`\lambda`$，得到因子 2。余下 $`dq/(q L_N)`$ 的积分为 $`|\mathcal T|`$。$`O(L_N)`$ 个倍长块各有 $`o_R(NK)`$ 的绝对误差和，乘回 $`1/(K L_N)`$ 即得 (2)。

该族只按 $`q`$ 的小指数范围标记一次，与 [两个拆端](../bulk/double_large.md) 的顺序一致。三端的主系数分别为

```math
 \frac85\mathbf1_{v\ {\rm odd}}\left(
 |\mathcal T|,\quad
 \sum_{\substack{P\mid v,\ P\ {\rm prime}\\ \log_N P\in 1/2+\mathcal T}}\log_N P,\quad
 \sum_{\substack{y\mid v,\ y\ {\rm prime}\\ \log_N y\in 1-\mathcal T}}\log_N y
 \right)
```

，依次为 $`c,a,b`$，均按先 $`N\to\infty`$ 后 $`R\to\infty`$ 的平均绝对误差理解。三端各自的平均都是 $`4|\mathcal T|/5+o(1)`$。本稿不涉及由单点度数推出带任意符号的三端联合估计。
