# 有界对偶计数接口的显式门槛

**更新。** [first_marks.md](first_marks.md) 和 [short_local.md 第 7 节](short_local.md) 已把下文的 (I)、(II) 压缩为 $`r_{\rm bands}=\lceil6k+1000\log H\rceil,\ \log\log x\ge\max(10^{10},40(r_{\rm bands}+1))`$。使用压缩版时仍取 $`H=R=\lceil10^{10}/a\rceil`$，并核查相同参数的行列式二次矩输入。第 2 至 5 节的计数与局部公式不变。下文保留较宽松的原门槛，便于不采用短展开时单独复核。

本稿对齐 [tensor/quantitative_dual.md](../tensor/quantitative_dual.md) 的式号。处理该稿的 A、B、D 三组输入，即 (4)–(9)、(12) 与三族中除双小素以外的所有单端。双小素专门的 (10)、(11) 不作为本稿已经证明的结论。文中 $`X=N`$ 为顶点尺度，$`x=X^{3/2}`$，$`K=\sqrt X`$，$`L=\log x`$，$`L_X=\log X`$。压缩时必须记住原始权分母为 $`K L_X`$。

## 1　数值选择

输入 $`0<\varepsilon\le1`$，按对偶稿 (2) 计算 $`r_{\rm cut},t,\Gamma,b,D,\Delta,\eta,a`$，其中 $`r_{\rm cut}=\varepsilon^2/100`$，$`t=1/4-2r_{\rm cut}\ge .23`$，$`D`$ 为局部测试截止。特别有 $`a\le\eta`$，$`a\le\Gamma/(224D)`$，$`\eta\le\Gamma/4096`$。为避免和导子、带数混淆，保留 $`D`$ 而以 $`D_{\rm loc}`$ 表示真的局部模数。推荐一套可直接代入的选择

```math
 \boxed{\quad H=R=\lceil10^{10}/a\rceil,\qquad
 k=500000,\quad A_0=3000,\qquad
 r_{\rm bands}=\left\lceil10^{66}(1+\log H)^6 k^2/a^2\right\rceil .\quad} \tag{I}
```

这使 $`H\ge10^6,\ H\ge10^4D,\ H\ge1/\eta,\ H\ge10^4/\xi`$，其中
$`\xi=b\alpha\lambda/100,\ \alpha=1/100,\lambda=99/100`$。令

```math
   W_0=\max\{10^{10},100(r_{\rm bands}+1)^2,1000\log H\},\qquad
   X_{\rm ar}=\left\lceil\exp(\exp W_0)\right\rceil .
```

本稿要求

```math
  \boxed{\qquad X\ge\max\{X_{\rm ar},
             \mathfrak D^\sharp(H,k,r_{\rm bands},A_0)\} .\qquad}    \tag{II}
```

若行列式二次矩提供者已在 $`\log\log x\ge W_0`$ 保证 [显式替换稿 (D)](explicit_marks.md) 的 $`\nu^\sharp`$ 版本，则 (II) 只剩 $`X_{\rm ar}`$。否则不可删去第二项。这是该输入的**传递**，不是重新核查长矩。$`k,A_0`$ 也允许换成行列式提供者的其他固定值，在 $`W_0`$ 中再加入 $`20\log(10^{12}H(1+\lceil A_0\rceil))`$ 即可。

由 $`H\le 2\cdot10^{10}/a`$，$`W_0\ge\max(10^6 H^2,40(r_{\rm bands}+1))`$，并满足 [例外修正稿 (1)](exception_transfer.md)。所需两拆端的大素数定理只用 [bulk/effective_primes.md (4)](../bulk/effective_primes.md) 给定范围内的 $`A=300,\ B=50,\ \delta=1/(10H)`$。由 $`L\ge e^{10^6H^2}`$ 显然达到其 (1) 的多项式乘对数门槛。其余各项只需 [显式替换稿 §2](explicit_marks.md) 的素数定理和大筛常数。

### 为什么不必使用 $`H^{80}k^2`$ 个候选带

这里区间和七个正格是固定的。对 $`q/U\in[1,2]`$，$`r_0=pq/K`$，有

```math
 r_0^2=(A B'-2r_0/X^{3/2})/C,\qquad
 P/(KU)=(q/U)A/r_0,\quad y/(X/U)=B'/(q/U),
```

其中 $`A=pP/X,\ B'=qy/X,\ C=c/X`$。故实际的五个尺度比及碰到支撑的网格都落在 $`[10^{-3},10^3]`$。这里 $`r_0\ge.009,\ r_0\le10`$，且 $`A/r_0`$ 与 $`\sqrt{AC/B'}`$ 相差至多 $`10^{-4}`$。因此仅在显式替换稿 (7) 和 (9) 的去标记项，可以取 $`\Lambda=10^3`$。同稿 §2 的初等欧拉乘积界给出

```math
          |W|\le 3 e^2(1+\log H)^e\le25(1+\log H)^3.
```

双大素的奇素权也满足它，因 $`(\ell-1)^2/(\ell(\ell-2))\le\ell/(\ell-1)`$ 对 $`\ell\ge3`$ 成立。实权至多 5，含边界格时取 6。其余大筛计算仍可沿用 $`\Lambda=H^3`$ 的较大预算。

按显式替换稿 (6)，(I) 下有

```math
   \Delta_{\rm mark}\le 10 k/\sqrt{r_{\rm bands}}
                     \le 10^{-32}a/(1+\log H)^3.
```

该稿第 2 节及 (4)–(8) 只要求 $`k\le\sqrt{\log L}`$ 和带指数分离，并未用到 $`H^{80}`$。把实际局部权和实权代入其 (9)，即使计入 $`\nu^\sharp`$ 的翻倍，去标记项除以 $`x`$ 至多

```math
        20\cdot150(1+\log H)^3\cdot10^5(10^3)^6
                                      \Delta_{\rm mark}\le3\cdot10^{-6}a .
```

其余网格项继续用 $`H^6`$ 放大，合计至多 $`H^{-15}`$。所以每块替换误差可以定为 $`10^{-5}a x`$。所有块恢复 $`1/(K L_X n)`$ 后误差不超过 $`3\cdot10^{-5}a`$，这里 $`n=|I|\ge .98X`$，块数不超过 $`2L_X`$。这只用于需要替换的大指数整端与双大素整端，不用于要求更细精度的 (8)、(9)。

## 2　普通计数、总度与单格

记 $`\rho_O=1/2,\ \rho_{D_2}=\rho_{B_2}=1/4`$。下文 $`O_*(b_1)`$ 表示误差绝对值不超过 $`b_1`$。对偶稿所用全部素数指数段 $`[u,v]`$ 都在 $`[1/H,1-1/H]`$ 内。由 $`|\vartheta(y)-y|\le y/\log y`$ 分部求和，

```math
 \sum_{X^u\le p\le X^v}\frac{\log_X p}{p}
               =v-u+O_*(20H/L_X).
```

固定状态 $`s`$，$`|I_s|=\rho_s n+O_*(2)`$。对任意奇数 $`d\le H^4`$，$`p`$ 与 $`4d`$ 互素。故在 $`I_s`$ 中满足 $`d p\mid v`$ 的数为 $`|I_s|/(dp)+O_*(4)`$。加上取整误差，得到

```math
       M_s(Z_j\mathbf1_{d\mid v})=t/d+O_*(H^{-100}),\quad
       M_s(Z_j)=t+O_*(H^{-100}),\quad |M(\chi_d)|\le10d/n
                                                                      \tag{5}
```

最后一式只对 $`d>1`$ 的奇平方自由数。计数误差上界可取 $`20H/L_X+100X^{-1/H}`$，小于 $`H^{-100}`$。因此对偶稿 (4)、(6) 成立。式 (6) 中实格数量的要求 $`X^{2r_{\rm cut}}\ge80/\xi`$ 也由 $`r_{\rm cut}\ge1/H,\ H\ge10^4/\xi`$ 给出。

对 (5) 的集合概率，令 $`m=1`$ 或先固定 $`m=q`$，其中 $`\log_X q\in E_0`$。对 $`v/m\in(\alpha X/m,X/m]`$ 的奇数数素因子。单素数倒数质量在所给两段分别为 $`\log(49/27),\log(73/51)`$，各误差不超过 $`100/L_X`$。第一阶取整相对误差至多 $`20X^{-.02}`$，因 $`m\le X^{.25}`$。两枚来自高段的素数乘积超过 $`X`$，故它们不出现在第二阶。其余二阶取整只数 $`p p'\le X/m`$，固定 $`p`$ 后对 $`p'\ge X^{.27}`$ 用
$`\#\{p'\}\le 10X/(m p L_X)`$，再用第一阶倒数和至多二。二阶取整相对误差小于 $`200/L_X`$。由头两阶容斥，两个所需概率的下界都至少为

```math
         .953-(.956^2-.358^2)/2-.005>.55 .
```

这里 $`.595<\log(49/27)<.597,\ .358<\log(73/51)<.359`$ 可由 $`2\sum_{i=0}^{10}z^{2i+1}/(2i+1)`$ 及尾界 $`2z^{23}/(23(1-z^2))`$，$`z=(w-1)/(w+1)`$ 验算。$`M_0`$ 是上述固定 $`q`$ 后各条件概率的正加权平均。

主族三端用 [显式度数稿 (1)](explicit_degree.md) 和 [例外修正](exception_transfer.md)，按上一节把替换误差 $`4H^{-7}`$ 换为 $`3\cdot10^{-5}a`$。三端合计的平均绝对误差至多

```math
                  H^{-4}+10^4/R+3\cdot10^{-5}a<10^{-4}a.          \tag{6}
```

对每个正格只保留该格时，目标密度要乘 $`m_{uv}/\rho_s`$。除以 $`2t m_{uv}`$ 后至多放大 $`16/.23<70`$ 倍，再用 (5) 与 $`M_s,M_{s,j}`$ 的实际归一化，误差小于 $`a`$。这覆盖 $`\mathcal P_{uv}`$ 与 $`\mathcal P'`$。较短的任意子段也可原样使用 (6)，但若除以该段长度，误差须同比例放大。双大素整端用显式度数稿 (3)，归一化只放大 $`5/(4t)<6`$ 倍，故误差也小于 $`a`$。

对总度 (7)，不要套显式度数稿最后为一般区间取的 $`10^3\delta`$。设 $`Z_{\rm tot}`$ 是主族 $`\eta`$ 截断下四个指数段的不同素因子质量。重用 (5) 在全区间上的计数，有

```math
 n^{-1}\sum Z_{\rm tot}\ge1-8\eta-4H^{-100},\qquad 0\le Z_{\rm tot}\le1.
```

由 $`g\le3/2,\ 2f\le11/4,\ g+2f=3`$，目标度平均偏差至多
$`12\eta+22\eta+11H^{-100}`$。再加 (6) 小于 $`40\eta`$。对偶稿 (12) 的 $`W_*'\le 25(1+\log H)^3`$，$`1/\eta\le H`$，故其正部预算的长度条件也满足。

## 3　任意整端、大素端双线性测试，接口 (8)

只对小段 $`U=E_0`$ 需要。本节给出每个正格上更强的误差

```math
        \left|\mathcal P_{uv}[G(H_{\rm tag})H_1(V)]
                      -M_u(G)M_{v,2}(H_1)\right|\le H^{-10}.        \tag{7}
```

$`H_{\rm tag}=c`$，避免与精度参数 $`H`$ 混淆。这里两个测试可随 $`X`$ 变化，只需模不超过一。

用 $`p,q,P,c`$ 网格。在 [显式度数稿 §3](explicit_degree.md) 以固定 $`P`$ 合并 $`k'=pq`$ 时，把 $`H_1(pP)`$ 乘入系数。系数总绝对值及逐项模的上界不变，所以该稿 (6) 仍给归一化二范数不超过 $`K B_*^{-100}`$，其中 $`B_*=\exp(H^2)`$。只在此后乘 $`G(c)`$。常数项改为固定 $`p,P,c`$，先对 $`q\bmod D_{\rm loc}`$ 的单位平均。给定单位 $`P`$，$`T=q/P`$ 均匀，奇素数处平均权恒为一，留下二进常数 $`m_{uv}/(\rho_u\rho_v)`$ 及状态指示。每类素数误差不超过 $`20 H\Lambda U_{\rm scale}/L`$，$`U_{\rm scale}`$ 为该块的 $`q`$ 尺度，合计乘以 $`D_{\rm loc}\le B_*`$ 以及 $`H`$ 的固定幂，仍在 $`K B_*^{-10}`$ 内。这里只移除所有 $`q`$ 的同余偏差，没有将 $`p,P,c`$ 上的测试换成积分。

给定 $`p,P,c`$ 后，连续主变量 $`q`$ 满足 $`B'=r_0^2 C/A+2r_0/(A X^{3/2})`$，$`r_0=pq/K`$。在极限关系上

```math
             \frac{4\sqrt{AB'C}}{\lambda^2 K P}\,dq
                        =\frac{2}{X\lambda^2}\,dB' .
```

对 $`B'\in(\alpha,1]`$ 积分给 $`2/(X\lambda)`$。故未按正格归一化的主项为

```math
  \frac{2m_{uv}}{X\lambda\rho_u\rho_v}
 \left(\sum_{c\in I_u}G(c)\right)
 \left(\sum_{a'\in I_v}H_1(a') Z_2(a')\right).
```

端点条和换指数按显式度数稿 §6，其归一化代价在此处没有任何 $`1/R`$ 项，也没有大素数替换。更具体地，网格累计、端点、换指数三项不超过
$`H^{640}B_*^{-10}+H^{-80}+10^5 H^2(1+\log H)/L_X`$。
利用 (5)、$`X\lambda=n+O_*(1)`$ 及 $`2tm_{uv}>1/70`$ 即得 (7)。这也允许取小段内的其他固定子段，只须按子段真实长度重新计算最后的归一化费用。

## 4　输出端投影与四次矩，接口 (9)

给定奇平方自由 $`1<d\le H`$，对 [显式度数稿 §5](explicit_degree.md) 的输出端分母展开额外乘

```math
            \mathbf1_{d\mid pP}\chi_d(c),\qquad
                 \chi_d(c)=c_d(c)/\varphi(d).
```

这里 $`c_d`$ 表示拉马努金和。将模数改成 $`\operatorname{lcm}(D_{\rm loc},d)`$，仍 $`\le B_*`$，因 $`D_{\rm loc}\le4H!`$。在 $`P>d`$ 的实际范围内 $`\mathbf1_{d\mid pP}=\mathbf1_{d\mid p}`$。系数模上界不增，大分母和含公共因子 $`q`$ 的部分照旧，式 (14) 中的素数序列仍与 $`q`$ 无关。

对固定小分母，模数提升后在任意包含该局部模的有限环上，令 $`T=q/P,\ V=pP`$，则 $`T`$ 为均匀单位，$`c,V`$ 为独立均匀标签。固定 $`\ell\mid d`$，$`\ell\mid V`$ 时该处的原奇素权为一，输出为 $`J=T^2 c V+2T`$。对任意两个单位 $`T,T'`$，有

```math
           J(T)-J(T')=(T-T')\big(2+c V(T+T')\big).
```

括号内为单位，且 $`J(T)`$ 始终是单位，故在每个 $`\ell^j`$ 上此映射是单位群的置换，输出分布与 $`c`$ 无关。对 $`c`$ 平均 $`\chi_\ell(c)`$ 恰得零。由中国剩余定理所有小分母主项均为零，包括附加素数幂的频率。因此没有 $`1/R`$ 损失。用上一节的同一网格费用，

```math
                 |\mathcal P[\mathbf1_{d\mid V}\chi_d(c)G(J)]|
                                      \le H^{-10}.                 \tag{8}
```

再取正格 $`OO`$。展开 $`\mathcal K^4`$ 至多 $`D^4`$ 项，每项是两个模不超过一的测试的积。由 (7) 换成乘积均值损失至多 $`D^4 H^{-10}`$。每项用到的模数 $`d_0=\operatorname{lcm}(d_1,d_2,d_3,d_4)\le D^4`$。整端按此模数的各类求和，误差总和至多 $`10d_0/n`$。大素端只需 $`M_2(\mathbf1_{d_0\mid V})`$，由 (5) 与 $`M_O(Z_2)\ge.22`$，和 $`1/d_0`$ 相差小于 $`10 H^{-100}`$。因此将两端都换成精确的独立均匀模型，总损失小于一。

令 $`a_\ell=|\chi_\ell(c)|`$，则理想模型中

```math
 \mathbb E\mathcal K^4
  \le\prod_{2<\ell\le D}\mathbb E(1+\mathbf1_{\ell\mid V}a_\ell)^4
  =\prod_{2<\ell\le D}
       \left(1+\frac{15+(\ell-1)((1+1/(\ell-1))^4-1)}{\ell^2}\right).
```

括号分子中的第二项按二项式展开随 $`\ell`$ 递减，在 $`\ell=3`$ 取 $`8.125`$。由
$`\sum_{\ell>2}1/\ell^2\le\sum_{j\ge1}1/(4j(j+1))=1/4`$
得到乘积至多 $`\exp(23.125/4)<326`$，加回费用小于 $`400`$。

## 5　双大素的两个拆端

下面量化 [bulk/double_large.md](../../bulk/double_large.md) 第 2 至 5 节。$`U_s`$ 是当前自由小因子 $`q`$ 的尺度，$`S=K/U_s,\ M=K U_s,\ Y=X/U_s`$。本节允许
$`X^{1/H}/\Lambda\le U_s,S\le\Lambda K/X^{1/H}`$，以便交换两端。用 $`D_0=2\prod_{3\le\ell\le R}\ell\le B_*`$ 和固定网格上的 $`p,P`$ 区间。固定标签 $`b'=q y`$ 和素数 $`y`$ 时，$`y`$ 同时作为输出变量，按 $`\log y`$ 取均方。$`q`$ 用计数平均。若 $`q`$ 偶，真实计数与目标都为零，以下仅看奇数 $`q`$。二进因子在离开真实整除支撑后延拓为常数 $`8/5`$，不要在推导中把它变成对 $`c`$ 的先验限制。

记 $`e(z)=e^{2\pi i z}`$。先去掉实权及 $`(\log y)/(K L_X)`$。按 $`c\equiv h_0\bmod D_0`$，

```math
 y\equiv(2+p q h_0)\bar P\bmod D_0pq,\qquad
 C_{d,j}(q)=
 \sum_{\substack{p,P\\d\mid D_0 p q}}
 \frac{\log P}{D_0 p q}\sum_{h_0\bmod D_0}W(p,q,h_0)
                  e\big(-j(2+p q h_0)\bar P/d\big).
```

这里 $`P>D_0p q`$，素数 $`P`$ 全在固定公共区间内。将 $`C_{d,j}`$ 乘 $`e(jy/d)`$ 并按既约频率相加即为该矩形的输出次数。

### 5.1　大分母数值预算

取 $`H_0=L^{40}`$。写 $`g=(d,q),\ s=d/g`$，故 $`g\mid q,\ s\mid D_0p`$。固定 $`p,h_0`$，将相位分子中的公因子 $`u=(2+p q h_0,d)\mid2D_0`$ 提出。记

```math
 \mathcal A(f)=\sum_{j\bmod f}^*
             \left|\sum_{P\in I_P}(\log P)e(jP/f)\right|^2.
```

求逆保持此和，因展开后 $`c_f(\bar P-\bar P')=c_f(P-P')`$。约分后的每个既约分子原像至多 $`u`$。由向量三角不等式与
$`\sum_{p:s\mid D_0p}1/(p q)\le 2\Lambda^2D_0/(q s)`$，得

```math
  \sum_j^* |C_{d,j}(q)|^2
       \le\frac{B_*^8}{q^2s^2}
                   \sum_{\substack{u\mid2D_0\\u\mid gs}}\mathcal A(gs/u).
                                                                    \tag{9}
```

$`W`$ 只依赖 $`p,q,h_0`$，在该素数和中固定。按 $`G\le g<2G`$ 切块，固定 $`s,u`$ 时分母 $`gs/u`$ 各不相同。由普通加法大筛，

```math
   \sum_{\substack{g\asymp G\\u\mid gs}}\mathcal A(gs/u)
        \le (2\Lambda M+4G^2s^2)\, 2\Lambda M L.
```

$`q`$ 取 $`[U_s/\Lambda,\Lambda U_s]`$ 的截短区间，$`g\mid q`$ 的数目至多 $`\Lambda U_s/g`$。将 (9) 对 $`q`$ 求和，先到 $`s\le D_0\Lambda S`$，再对所有 $`G\le\Lambda U_s,\ 2Gs>H_0`$ 求和，得到

```math
 \begin{aligned}
  \frac1{U_s K^2}\sum_q\sum_{d>H_0}\sum_j^*|C_{d,j}(q)|^2
  &\le B_*^{12}L^2\sum_{s\le D_0\Lambda S}\frac1{s^2}
         \sum_G\left(\frac1G+\frac{G s^2}{M}\right)\\
  &\le B_*^{16}L^2
          \left(\frac{1+\log H_0}{H_0}+\frac1{U_s}\right).
 \end{aligned}
```

最后一行用 $`\sum_G 1/G\le4\min(1,s/H_0)`$，$`\sum_G G\le2\Lambda U_s`$。输出分母两两最小公倍数至多 $`D_0^2\Lambda^3Y`$。再用大筛并以 $`L`$ 吸收 $`\log y`$，得到

```math
    \frac1{U_s Y K^2}\sum_q\sum_{y\ {\rm prime}}(\log y)
       \left|\sum_{d>H_0}\sum_j^* C_{d,j}(q)e(jy/d)\right|^2
                                 \le L^{-30}.                     \tag{10}
```

$`y`$ 限在本尺度范围。上式最多再乘 $`(2\Lambda+D_0^2\Lambda^3)L`$，由 $`B_*^{10^6}\le L`$ 可核对。使用 (10) 时对 $`q,y`$ 用计数的柯西，按尺度归一化，不除以可能很小的素数格实际点数。

### 5.2　小分母先合并分子，再处理例外实特征

对 $`d\le H_0`$ 先求和于全部既约 $`j\bmod d`$，在 $`P`$ 上将相位变为

```math
              c_d(yP-2-pq h_0).
```

用到 $`P`$ 是单位。记 $`u_0=2+p q h_0`$。此处 $`y`$ 为素数，且 $`y>H_0`$。在 $`P\bmod d`$ 的单位类上用 [有效素数稿 (4)](../bulk/effective_primes.md)，$`t_{\rm Mellin}=0,\ A=300,\ B=50,\ \delta=1/(10H)`$。每类误差在切开固定比例范围后不超过 $`4\Lambda M L^{-300}`$。乘以 $`|c_d|\le d`$，再按 $`d`$ 类、至多 $`H_0`$ 个 $`d`$、$`\sum_p1/(p q)\le2\Lambda^2/q`$ 以及 $`W\le H^3`$ 累加，逐个 $`q,y`$ 至多损失 $`K B_*^3 H_0^3 L^{-300}< K L^{-150}`$。

主特征部分对单位 $`v\bmod d`$ 平均为

```math
      \frac1{\varphi(d)}\sum_{v\bmod d}^* c_d(yv-u_0)
                              =\frac{\mu(d)c_d(u_0)}{\varphi(d)} .
```

我们先不移去 $`d\mid D_0 p q`$ 的条件来估计例外项。设该次有效素数估计给出的本原导子为 $`r_{\rm ex}>L`$。它不必与整端替换所用的导子相同。若没有例外直接跳过。只有 $`r_{\rm ex}\mid d`$ 时才有此项。对任何 $`u_0`$，

```math
 \frac1{\varphi(d)}\sum_{v\bmod d}^* |c_d(yv-u_0)|
      \le\sum_{a'\mid d} \frac{a'}{\varphi(a')}\le \tau(d)^2 .
```

这是展开拉马努金和的整除公式，对每个 $`a'`$ 至多一个可逆类模 $`a'`$ 有解，且投影等重。例外实幂至多一。另一方面，对矩形中所有 $`p,q`$，

```math
   \frac1{S U_s}\#\{(p,q):d\mid D_0 p q\}
                         \le \Lambda^2 D_0\, \tau(d)/d.
```

证明只须把 $`d/(d,D_0)`$ 分成两个因子，分别整除 $`p,q`$，再对所有分法取并。故对 $`q`$ 求和除以 $`U_s`$，并按 $`K`$ 归一化，例外项的绝对误差不超过

```math
 \begin{aligned}
 B_*^3\!\sum_{\substack{d\le H_0\\r_{\rm ex}\mid d}}\frac{\tau(d)^3}{d}
   &\le B_*^3\,\frac{\tau(r_{\rm ex})^3}{r_{\rm ex}}
                   (1+\log H_0)^8
    \le B_*^3 e^{500} L^{-1/2}(1+40\log L)^8
    \le L^{-1/3}.                                                \tag{11}
 \end{aligned}
```

用到 $`\tau(m)^3\le\tau_8(m)`$ 和 $`\tau(r)^3\le e^{500}\sqrt r`$。后者对每个 $`\ell\ge64`$ 由 $`(a+1)^3\le8^a\le\ell^{a/2}`$，对其余至多 64 个素数各付不超过 $`\sum_{a\ge0}(a+1)^3 2^{-a/2}<1000`$。此平均上界对每个 $`y`$ 一致，更准确地说，对每个 $`q`$ 可先取所有 $`y`$ 的上确界再加总。因此按 $`y`$ 的对数权求和只须用总质量 $`2\Lambda Y`$。这就处理了导子可能很大的单个例外，未假定例外零不存在。

### 5.3　主特征的局部余项

对剩下的主特征部分，把 $`h_0\bmod D_0`$ 提升到模 $`dD_0`$ 的平均。新增所平均的是 $`d`$ 个完整提升，按既约分子展开可知它们恰好产生 $`d\mid D_0p q`$ 的指示。故可移除该条件。对 $`p`$ 按模 $`dD_0`$ 求 $`1/p`$ 的和，逐类取整误差至多 $`4\Lambda/S`$。所有 $`d`$ 的误差合计至多 $`K B_*^4 H_0^3/S\le K L^{-100}`$。于是主项为

```math
 B_q\sum_{d\le H_0}\mu(d)B_d(q),\qquad
 B_q=\int_{I_p\times I_P}\frac{dp\,dP}{pq},\qquad
 B_d(q)=\mathbb E_{p_0,h_0\bmod dD_0}
         W(p_0,q,h_0)c_d(2+p_0 q h_0)/\varphi(d).
```

按 [双大素拆端稿第 4 节](../../bulk/double_large.md) 的逐素数恒等式，因 $`D_0<H_0`$，所有 $`d\mid D_0`$ 的主项之和正好给 $`4/5`$。其余项的绝对值和至多

```math
 \mathcal E_R(q)=4\left[
   \prod_{\ell>R}\left(1+\frac1{\ell(\ell-1)}\right)
   \prod_{\substack{\ell>R\\\ell\mid q}}
                 \left(1+\frac1{\ell-1}\right)-1\right].
```

这个常数 4 包含二进因子。奇素数 $`\ell\le R`$ 处的均值 $`u_\ell`$ 在 $`[0,1]`$，局部拉马努金项为 $`u_\ell-1`$，故展开绝对质量正好为一。第一个乘积至多 $`e^{1/R}\le1+2/R`$。第二个乘积减一后按平方自由因子展开，用
$`\sum_{q\le X,\ d\mid q}1/q\le(1+\log X)/d`$，得到

```math
                \sum_{q\le X}\frac{\mathcal E_R(q)}q
                          \le24(1+\log X)/R.                     \tag{12}
```

因此按 $`b'=qy\in I`$ 的 $`y`$ 对数权累加

```math
 \frac1n\sum_{q}\sum_{\substack{y\ {\rm prime}\\qy\in I}}
                    \mathcal E_R(q)\log_X y
                    \le \frac{2X}{n L_X}\sum_{q\le X}
                          \frac{\mathcal E_R(q)}q
                    \le 100/R .
```

此处实际 $`q\le\Lambda X^{1/2}`$，所有 $`X/q`$ 足够大。

合并网格时 (10)、(11) 及两个逐点算术误差合计按 $`K`$ 及 $`U_sY`$ 归一化后小于 $`B_*^{-10}`$，可直接代入显式度数稿 §6 的总预算。局部余项按每个 $`q`$ 乘非负积分 $`B_q`$ 计，恢复实权后积分至多 3（主值为 2），截取端点的费用仍按显式度数稿 §6 计算。交换 $`(p,P)`$ 与 $`(q,y)`$ 时，$`p`$ 的指数范围改为 $`1/2-U`$ 先略去端点 $`10\log H/L_X`$ 的条带，再按 $`P`$ 的指数 $`1/2+U`$ 恢复。上述界始终允许 $`\Lambda`$ 倍的尺度变化。于是两个位置各自在除以 $`n`$ 后的误差至多

```math
                      10^4/R+H^{-4}.
```

再除以 $`4t/5`$，并用 (5) 对精确概率 $`M_2,M_3`$ 归一化，两个误差均小于 $`a`$。至此完成对偶稿的全部 B 组接口。

## 6　代入时的限制

本稿保留两个不同的精度层次。需要带标记替换的整端只要求 $`a`$ 量级，所有批的去标记误差按整块支付。有限投影的 (8)、(9) 在小指数单大素族上，无需替换，因此可做到 $`H^{-10}`$ 而不反馈给标记带数。若要对**任意**极短子段保持归一化到概率后的同样误差，须传入其最小长度，不能把本稿对 $`t\ge.23`$ 的数字直接外推。

(II) 只给出此处所列接口的有效门槛。完整整数起点还取决于标记二次矩、双小素接口、稀疏检验、预留及随机匹配等步骤的共同有效阈值。具体的 $`k,A_0`$ 已按早期参数列入，但本稿并未独立证明这些值本身足以推出 (D)。
