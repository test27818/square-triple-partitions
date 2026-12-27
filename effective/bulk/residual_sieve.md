# 未选中时也可把损失限制在整端测试的支撑内

这里单独替换 [joint_430 第 4 节](joint_430.md) 的真实未命中计费。长矩只用于已经选中的部分。新的估计把真实未命中量系数乘上整端测试的一范数。因分层证明中通常取 $`F=g_u/(2u)`$，这个改动特别适合截断高度大时，见第 7 节。它无需素数前驱论文及带标记长矩，不提供有符号抵消或直接的双大素主项。

## 1　结论及记号

写 $`x=X^{3/2},Q=\sqrt X,\ell=\log X,L=\log x,t=\log L\ge280`$，
$`70\le h=\log H\le .30t`$。用[实际选带](joint_marks.md)的正整数方程

```math
    Py=pqc+2,\qquad A=pP/X,\quad B=qy/X,\quad C=c/X,\qquad
                        A,B,C\in(.01,1].
```

给定 $`q`$ 的一个倍长块或其子段，尺度 $`U`$，

```math
    u=\log_X U,\quad v=|u-1/4|\ge 1/H,\qquad
           S=Q/U,\quad M=QU,\quad Y=X/U .
```

单大素取 $`1/4+1/H\le u\le1/2-1/H`$，$`q`$ 素。双大素取 $`1/H\le u\le1/4-1/H`$，$`P`$ 素。矩形边界沿实际真组处理。用 $`\pi_*(a)=(\log a)\mathbf1_{a\text{ 素}}`$，$`Z=\exp(L^{.38})`$，任取 $`0\le\nu^\sharp\le2\mathbf1_{P^->Z}/\prod_{\ell'\le Z}(1-1/\ell')`$。涉及筛或欧拉乘积的 $`\ell'`$ 均指素数。整端 $`0\le F(c)\le1`$，记 $`m_F=X^{-1}\sum_{c\in I}F(c)`$。

令 $`\mathcal B_p,\mathcal B_y`$ 为各自单个整数的标记失败权，$`\mathcal B_d`$ 为 $`p,q`$ 两整数的标记失败权。只要求它们是取值在 $`[0,1]`$ 的任意非空模式函数，可在出现带内平方时另有误差 $`\le1`$；每一批至多 $`t`$ 个带，带素数的对数在 $`[10^4 t,2 L^{.36}]`$，各带倒数和至多一。把每一素数、每一坐标的整除指示换为独立概率 $`1/\ell'`$，记对应模型中三个函数的上界均值为 $`\epsilon_p,\epsilon_y,\epsilon_d`$。这包括按当前得分、最高带和空位数的停止条件、单次及双来源候补。也允许自己先放大成失败事件的上界。

令 $`\Omega=4\sqrt{ABC}/.99^2`$，$`W^\flat`$ 是单大素的任一短局部展开，$`W_0`$ 是双大素的完整局部权。保留某个二进正格亦允许。则逐块有

```math
\begin{aligned}
 \frac1x\sum
   \Omega |W^\flat| F(c)\pi_*(q)
   (\pi_*(P)+\nu^\sharp(P))\mathcal B_p(p)\mathcal B_y(y)
     &\le \frac{5\cdot10^5 (1+h)}v
               \epsilon_p\epsilon_y\,m_F+L^{-20},\\
 \frac1x\sum \Omega W_0 F(c)\pi_*(P)
   (\pi_*(y)+\nu^\sharp(y))\mathcal B_d(p,q)
     &\le\frac{10^6}v \epsilon_d\,
                      \frac1X\sum_{c\in I}F(c)\frac c{\varphi(c)}
                                +L^{-20}.
\end{aligned}                                                       \tag{1}
```

第二式可用

```math
 \frac1X\sum F(c)c/\varphi(c)\le 20m_F+e^{-120}
```

的固定高度版本，精确余项见 §6。
若要任意 $`t`$ 上保持对数幂精度，可直接用 $`10t\,m_F`$。

## 2　正筛只须筛上界

设

```math
             J_0=L^{120},\qquad J=L^{800},\qquad
     Z_1=X^{v/8},\quad Z_2=Z .
```

这里 $`Z_1,Z_2`$ 是筛限，不是非空标记权。记 $`K_0=\prod_{\ell'\le J}\ell'`$。这个大周期只在有限模型上使用。对任意正整数 $`k\le20Q`$ 和任意一项 $`D=Z_1,Z_2`$，设

```math
 \mathcal D_k=\{a\le D:\mu^2(a)=1,\ (a,k K_0)=1\},\qquad
    G_k=\sum_{a\in\mathcal D_k}1/\varphi(a),\qquad
     V_k=\prod_{\ell'\le J,\ \ell'\nmid k}(1-1/\ell').
```

取 $`s=2\lceil10^4t\rceil`$ 并定义

```math
 W_{k,D}(n)=
   \sum_{\substack{e\mid(n,K_0),\ (e,k)=1\\ \omega(e)\le s}}\mu(e)
   \cdot\left(\frac1{G_k}\sum_{a\in\mathcal D_k}
                \frac{\mu(a)c_a(n)}{\varphi(a)}\right)^2 ,
```

其中 $`c_a`$ 是拉马努金和。首项为偶阶容斥上界，各项总和非负。在 $`n`$ 是 $`D`$ 粗糙数时恰为一。特别当 $`n`$ 是实际被替换的 $`P`$ 或 $`y`$ 时，素数情形 $`n>Z_1`$，故

```math
     \pi_*(n)+\nu^\sharp(n)
          \le \ell W_{k,Z_1}(n)+20(\log Z) W_{k,Z_2}(n).
                                                               \tag{2}
```

所用 $`\prod_{\ell'\le Z}(1-1/\ell')^{-1}\le10\log Z`$ 由 [wide_effective (6)](wide_effective.md) 的阶乘法直接得到。全文先在原真实区间使用 (2)，再对非负测度放大矩形。

将大素数平方筛写成 $`(\sum_{a\mid n}\lambda_a)^2=\sum_{d\mid n}b_d`$。展开

```math
       \frac{\mu(a)c_a(n)}{\varphi(a)}
        =\prod_{\ell'\mid a}\frac{1-\ell'\mathbf1_{\ell'\mid n}}{\ell'-1}
                      \qquad(a\text{ 无平方因子})
```

得 $`|\lambda_a|\le a/\varphi(a)`$；在 $`\lambda_a\ne0`$ 时 $`a\in\mathcal D_k`$。于是 $`d\le D^2`$ 无平方、$`(d,kK_0)=1`$，并有

```math
          |b_d|\le4\cdot3^{\omega(d)},\qquad
                           \sum_d b_d/d=1/G_k .
```

第一式由 $`[a,a']=d`$ 的三种逐素分配及 $`a/\varphi(a)\le2`$ 得到。后一式对平方筛取完整周期平均，各个 $`c_a`$ 正交。把 $`n\le D`$、$`(n,kK_0)=1`$ 的整数按不同素因子的积归类，得到

```math
 G_k\ge \sum_{n\le D,(n,kK_0)=1}\frac1n
       \ge\frac{\varphi(kK_0)}{kK_0}\log D,\qquad
                 \frac{V_k}{G_k}\le\frac{k/\varphi(k)}{\log D}.
                                                               \tag{3}
```

第二步把所有只含 $`kK_0`$ 素因子的部分先拆出来求和。

若 $`G_1,V_1`$ 表示 $`k=1`$ 的同一筛限，由把 $`k`$ 中大于 $`J`$ 的素因子补回有

```math
   G_k\le G_1\le G_k\prod_{\ell'\mid k,\ell'>J}(1-1/\ell')^{-1}
                       \le (1+4L/J)G_k .
```

## 3　统一的频率分段

在单大素式子中把 $`g=(pq,y)`$ 分成 1、2，置 $`k=pq/g,\ b=y/g,\ \lambda=2/g`$。有解时 $`g\mid2`$，且 $`(k,b)=(k,\lambda)=1`$。后一项在 $`g=1`$ 由 $`P`$ 为奇数、若 $`pq`$ 偶则 $`y`$ 也偶得出。实际在 $`g=2`$ 时 $`k`$ 可以是偶数。双大素用 $`k=pq,\ b=P,\ \lambda=2`$，则 $`k`$ 奇、$`P>20Q`$。因此总可写

```math
                 n b=k c+\lambda,\qquad (k,b)=(k,\lambda)=1 .
```

给定 $`p,q`$ 时单大素的 $`g`$ 唯一，由 $`p`$ 奇偶决定。保留 $`c\in I`$，其余各自独立放宽至

```math
  p\le10 S,\quad U\le q\le2U,\qquad
    .005Y/g\le b\le Y/g\ \text{或}\ 
                         .001M\le b\le25M .
```

这些区间含实际记录，见 [joint_marks §4](joint_marks.md)。保留互素条件。放宽前用 $`\Omega\le6,\ |W^\flat|\le13(1+h), W_0\le4`$，其余只保留整端 $`F`$、另一枚素数、未命中权及 (2)。

展开 (2) 后出现同余 $`b e d\mid k c+\lambda`$，且 $`\nu=b e d`$ 与 $`k`$ 互素。有

```math
       \nu\le X^{.75-v/2}.
```

实际 $`b\le25 X^{.75-v}`$，$`D^2\le X^{v/4}`$，$`e\le J^s`$。最后用 $`10^8t^2+4L^{.38}<L^{.70}/1000`$，在 280 已满足。每个同余按既约分母展开为

```math
   \frac1{\nu}\sum_{a\mid\nu}\sum_{j\bmod a}^*
              \mathrm e\big(j(c+\lambda\bar k)/a\big),
      \qquad \mathrm e(z)=e^{2\pi i z}.
```

**大分母。** 对固定 $`\lambda`$ 及 $`D`$，将相同 $`k,\nu`$ 的权合并为 $`w_{k,\nu}`$，不带 $`1/\nu`$ 和 $`F(c)`$。包括外部实权、局部权上界、两种对数在内，有

```math
                  |w_{k,\nu}|\le L^3 \tau(k)\tau_4(\nu).
```

给定 $`k,\lambda`$，$`q`$ 只取 $`k`$ 的一个除数，单大素时 $`p=gk/q`$。给定 $`\nu`$，每个素因子在 $`e,d`$ 之一或不出现。小素数只有两种选择，大素数按 $`1+3`$ 收费。平方筛的 4 和所有常数由 $`L^3`$ 覆盖。

令 $`C_{a,j}`$ 为该频率的系数。固定 $`a,\nu`$ 后对分子补全正交，再用同一类上至多 $`1+20Q/a`$ 个 $`k`$，因 $`\lambda\le2`$，

```math
 \sum_j^*\left|\sum_k w_{k,\nu}
           \mathrm e(j\lambda\bar k/a)\right|^2
               \le L^{10} (a+Q)Q\,\tau_4(\nu)^2 .
```

这里 $`\sum_{k\le20Q}\tau(k)^2\le20Q(1+\log(20Q))^3`$。在 $`\nu`$ 上用向量三角不等式以及
$`\sum_{a\mid\nu\le X}\tau_4(\nu)/\nu\le L^4\tau_4(a)/a`$。由 $`\tau_4^2\le\tau_{16}`$，对 $`A<a\le2A`$ 得

```math
          \sum_{a,j}^* |C_{a,j}|^2
                    \le L^{34} Q(1+Q/A).
```

前者的逐素数不等式也可把两份有序四元分解写成一张 $`4\times4`$ 指数矩阵来证。

以加法大筛对 $`F(c)`$ 用 $`(X+4A^2)X`$，配合柯西，除以 $`x=XQ`$ 后的平方上界为

```math
            L^{34}(1+4A^2/X)(1/A+1/Q).
```

若 $`J_0\le A\le X^{.75-v/2}`$，此式 $`\le L^{-85}`$，因为 $`A^2/(XQ)\le X^{-v}`$。即使合并 $`2L`$ 个块和各固定分支，全部 $`a>J_0`$ 的费用也小于 $`L^{-40}`$。只在此处允许任意 $`k,\nu`$ 依赖。

## 4　小分母的真实低阶系数

设 $`a\le J_0,\ (a,k)=1`$。因 $`(a,d)=1`$，原 $`a\mid b e d`$ 等价于 $`a/(a,b)\mid e`$。先合并大素数平方筛得到 $`1/G_k`$，再合并 $`e`$ 的容斥。若施于全部 $`e\mid K_0`$，有精确恒等式

```math
 \sum_{\substack{e\mid K_0,\ (e,k)=1\\a/(a,b)\mid e}}\frac{\mu(e)}e
                       = V_k\,\frac{c_a(b)}{\varphi(a)} .
                                                              \tag{4}
```

当 $`a/(a,b)`$ 有平方因子时两边同为零。若无平方，逐素数给 $`\mu(a/(a,b))/\varphi(a/(a,b))`$。若 $`(a,k)>1`$，实际无项，另记零。截到 $`s`$ 阶造成的绝对误差 $`\le L^{-20000}`$，因为

```math
 \sum_{\ell'\le J}\frac1{\ell'}\le\log(1+\log J)+1+4/\log J
               < .06t,\qquad
  \sum_{j>s}\frac{(.06t)^j}{j!}
                     \le2(\mathrm e\cdot.06t/s)^s<L^{-20000}.
```

下面均相对于各自的真实候选矩形计数。把失败权放宽成理想模型中同一个非负模式函数，加上至少一枚带内素数平方整除的指示。该放宽在开始时即进行。因 $`m_i\ge10^4t`$，在模数 $`D'\le L^{1800}`$ 的任意普通类中，对每个长至少 $`X^{1/H}/1000`$ 的前缀或区间，失败权平均的算术主项就是对应的独立模型均值。绝对误差按整个区间长度为单位，单个类不超过 $`L^{-9000}`$，两个独立坐标逐类也是这个精度。

确切地，对每个带并的避除事件取 $`2\lceil10^4t\rceil`$ 阶及相邻阶容斥，尾至多 $`2(\mathrm e/20000)^{20000t}`$，项数至多 $`\exp(L^{.45})`$。按空、非空的全部指示恢复最多放大 $`3^t`$（双来源看两坐标乘积的避除，或独立两份再放大 $`9^t`$），相邻两阶的夹逼宽度与取整误差都有余量。平方项相对费用 $`\le 4e^{-10^4t}+\exp(3 L^{.36})/X^{1/H}`$ 再乘 $`10^4`$ 也足够。技术上在平方事件加入后，模式函数上界可由一换成二，不影响 §3 的 $`L^3`$。

对单大素中的 $`b`$ 还要附加 $`(b,k)=1`$。在 $`a\le J_0,\ (a,k)=1`$ 的类上做同一估计。先从筛条件中移除整除 $`k`$ 的带素数，这只使理想模型的概率总变差增加 $`2L e^{-10^4t}`$。剩余各项再对 $`k`$ 的素因子用精确互素容斥。每项主量多乘 $`\varphi(k)/k`$，取整至多多付 $`\tau(k)\le2\sqrt{20Q}`$。

因 $`Y\ge X^{1/2}`$，此费在 $`L^{-9000}`$ 内。还可以保留任意子段的端点，绝对误差仍按 $`Y`$ 归一，因取整只多一项，独立尾按长度计。在 $`1/b`$ 权上分部求和，取 $`L^{-8900}`$ 足够。

### 4.1　单大素时的完全抵消

固定 $`p,q,g`$。由于 $`b\mapsto c_a(b)/\varphi(a)`$ 在完整周期上均值为零（$`a>1`$），(4) 对 $`\mathcal B_y(y)/b`$ 求和后，全部非零频率只剩逐类的微小误差。这里原始 $`\mathcal B_y(g b)`$ 与 $`\mathcal B_y(b)`$ 的模式相同，因 $`g\mid2`$。对 $`a=1`$ 则主量至多

```math
      \frac{V_k}{G_k}
       \frac{\varphi(k)}k\,\epsilon_y\log200
                 \le 6\epsilon_y/\log D .
```

若独立模型均值以 $`\epsilon_y`$ 上界表示，先用真实的模型均值实现所有 $`a>1`$ 的抵消，最后才对 $`a=1`$ 取上界。剩余 $`p\le10S`$ 的 $`\mathcal B_p`$ 和至多 $`10S(\epsilon_p+L^{-9000})`$，$`q`$ 的对数总质量 $`\le4U`$。给定 $`p`$，$`g`$ 在这两组中是唯一的，宽松地再付两倍。用

```math
         \ell/\log Z_1+20\log Z/\log Z_2=8/v+20\le13/v .
```

若使用单大素局部权的 $`12(1+h)`$ 上界，则 $`6\cdot12\cdot2\cdot10\cdot4\cdot6\cdot13<5\cdot10^5`$。该上界来自 $`3\exp(2+4/h)/2<12`$（$`h\ge70`$）。
主项只随 $`\sum F`$ 支付。全部 $`a\le J_0`$ 的类数乘频率数至多 $`2 L^{360}`$，其它对数和局部因子小于 $`L^{10}`$，故上述误差按 $`x`$ 归一后在 $`L^{-1000}`$ 内。结合大分母即得 (1) 首行。

## 5　双大素时的局部核

此时 $`b=P`$ 是大素数，$`a\le J_0`$，故 (4) 的比值为 $`\mu(a)/\varphi(a)`$。不用对 $`P`$ 作任何同余平均。固定 $`c`$ 后要算的是

```math
 \sum_{\substack{p\le10S,\ U\le q\le2U\\p q\text{ 奇}}}
 \mathcal B_d(p,q)\frac{V_k}{G_k}
 \sum_{\substack{a\le J_0\\(a,k)=1}}
       \frac{\mu(a)}{\varphi(a)}
                \sum_{j\bmod a}^*
              \mathrm e(j(c+2\bar k)/a),\qquad k=p q.
                                                                \tag{5}
```

由 (3) 后一式，可以先用

```math
    V_k/G_k=(V_1/G_1)\prod_{\ell'\mid k,\ \ell'\le J}
                       (1-1/\ell')^{-1}\,(1+O_*(4L/J)),
        \qquad V_1/G_1\le1/\log D.
```

$`O_*(M')`$ 指绝对值至多 $`M'`$。逐点 $`\chi(k)=k/\varphi(k)\le10t`$，由对 $`\ell'\le L`$ 使用 (6) 同型的阶乘估计，对其余素数总和付 $`\exp(2/t)`$ 即可。故相对 $`Q`$ 的总误差，即使再放大到 $`L^{240}`$ 个频率也小于 $`L^{-500}`$。

小素数乘积是

```math
             \sum_{r\mid(k,K_0)} 1/\varphi(r) .
```

只在本节以 $`r`$ 指这个奇平方自由乘积。尾部 $`r>L^{1600}`$ 时，放宽至 $`p\le10S, q\le2U`$，以 $`r=r_1r_2,\ r_1\mid p,\ r_2\mid q`$ 作并，得相对 $`20Q`$ 的总费用（未计分母和分子）至多

```math
   2\sum_{r>L^{1600}}\frac{\mu^2(r)2^{\omega(r)}}{r\varphi(r)}
        \le 2 L^{-800}\zeta(3/2)^4\le 162 L^{-800}.
```

首因子二来自失败事件及平方误差的上确界。其余 $`r\le L^{1600}`$ 给 $`[2,a,r]\le L^{1800}`$，故可在 $`p,q`$ 上用 §4 的独立模型。每个 $`p,q`$ 类对的误差不超过 $`L^{-9000}`$ 乘 $`20Q`$，两个模类、$`r`$ 及频率总放大 $`\le 2 L^{3600+1600+240}`$，余误仍足够。

写 $`a=2^\lambda a_o,\ a_o`$ 奇，因 $`\mu(a)\ne0`$，$`\lambda=0,1`$。有贡献时 $`(a,r)=1`$。按模 $`[2,a,r]`$ 的两个完整均匀类，奇数指示、$`r\mid pq`$、$`(pq,a)=1`$ 及相位 $`\mathrm e(2j\overline{p q}/a)`$ 的乘积均值为

```math
       \frac14\prod_{\ell'\mid r}
                      \frac{2\ell'-1}{\ell'^2}\cdot
                  \frac{\varphi(a_o)\mu(a_o)}{a_o^2} .
```

确实前两项由中国剩余定理。模 $`a_o`$ 的单位条件概率 $`(\varphi(a_o)/a_o)^2`$，条件下 $`p q`$ 是均匀单位，且分子 $`2j/2^\lambda`$ 与 $`a_o`$ 互素，故均值 $`\mu(a_o)/\varphi(a_o)`$。

乘回 $`\mu(a)/\varphi(a)`$ 并将 $`j`$ 合并得 $`c_a(c)`$。在 $`r`$ 处取绝对值总积 $`\le\prod_{\ell'\ge3}(1+2/(\ell'(\ell'-1)))\le\mathrm e`$。在 $`a`$ 处，因为 $`|c_2(c)|=1`$，

```math
 \sum_{a\le J_0,\ \mu^2(a)=1} |c_a(c)|/a_o^2
      \le 2\prod_{\ell'\ge3}
                      (1+|c_{\ell'}(c)|/\ell'^2)\le2\mathrm e\,\chi(c).
```

所以 (5) 的总主量绝对值至多
$`20 Q\epsilon_d\,(\mathrm e^2/2)\chi(c)/\log D`$，可把 $`\mathrm e^2/2`$ 换成 4。余误统一为 $`Q L^{-450}`$。实际 $`P`$ 区间的 $`\sum\pi_*(P)/P\le30`$，因为 $`\vartheta(z)\le2z`$ 及区间比至多 25000。乘回 (2)、实权及完整局部权，用 $`6\cdot4\cdot20\cdot30\cdot4\cdot13<10^6`$，这一项即为 (1) 第二行。补回 §3、§4 的误差不超过 $`L^{-20}`$。

## 6　测试函数和总未选损失

对 $`\chi(c)`$ 的 300 次矩，按倍数指示的非负展开有

```math
  \frac1X\sum_{c\le X}\chi(c)^{300}
    \le \prod_{\ell'\ \mathrm{素}}\left(1+
            \frac{(1-1/\ell')^{-300}-1}{\ell'}\right)
                            \le 11^{300}\mathrm e^3 .
```

前 300 以内素数的 $`\prod(1-1/\ell')^{-1}<11`$ 可逐一相乘，见检查程序（另稿 `bulk/verify_residual_sieve.py`）。
剩余对数用 $`300\mathrm e\sum_{j>300}1/(j(j-1))=\mathrm e<3`$。故

```math
  \frac1X\sum F(c)\chi(c)
       \le20m_F+11^{300}\mathrm e^3/20^{299}<20m_F+e^{-170}.
```

此为第 1 节较松界的理由。

对任一族的四个以内实际指数子段分别作倍长块，所有 $`v`$ 调和和除以 $`\ell`$ 至多 $`2h`$。确实完整步长为 $`\log 2/\ell`$，端点另付至多 $`8H/\ell`$，积分至多 $`h/\log2`$。两族各用同一上界。按标签数 $`n=|I|`$ 恢复 $`1/(Q\ell n)`$ 的归一后，两次未命中合计至多

```math
 \boxed{\quad
     2\cdot10^6 h(1+h)\epsilon_p\epsilon_y\,m_F
        +3\cdot10^6 h\epsilon_d (20m_F+e^{-170})
              +L^{-19}.\quad}                                  \tag{6}
```

这里只用了整端的同一测试上界，各个 $`q`$ 块上的实际测试可不同。$`e^{-170}`$ 项可以随时改用 $`10t\,m_F`$ 的逐点版本，即把括号整个换成 $`10t\,m_F`$。更大的截尾也可由同一 300 次矩直接换算。

## 7　对偶中的使用边界

本稿没有把[未按测试缩放的度数](joint_degree.md)中主族的统一一范数误差直接改小。式 (6) 是用**还没有给未命中记录付费时的余项**替换该处原有的无条件估计，已选部分、实格边界、局部模型、主弧和其它两端都要另计。尤其不足以据此说主族的整端在任意小区间上都逐点满足相对误差。

若 $`\sum |f|\le X`$，$`g_u=\max(-2u,\min(f,u))`$，在主族及双大素各自的整端检验上 $`F=|g_u|/(2u)`$ 满足 $`m_F\le1/(2u)`$。对 $`F`$ 逐点受此测试支配的所有误差都可用同一数值。尤其从 [余尾递推 (8)–(9)](../referee/threshold_tail.md) 需要的
$`\sum g_u/X\le M u+E`$
中，未命中部分按 (6) 乘回 $`2u`$ 后只需附加

```math
 E_{\rm miss}=2\cdot10^6 h(1+h)\epsilon_p\epsilon_y+
                                6\cdot10^7 h\epsilon_d
```

及 $`2u(3\cdot10^6h\epsilon_d e^{-170}+L^{-19})`$ 的剩余量。前者与 $`u`$ 无关，故不会以几何级数的各级截断高度放大。使用哪几族、是否另有型别系数与正格归一，均须按相应的真实组合再乘一次。

例如仅看一份 (6)，取 $`t\ge300,\ h=80,\ m_F\le e^{-45},\ \epsilon_p\epsilon_y,\epsilon_d\le e^{-52}`$。则 (6) 小于 $`10^3/H`$。这里 $`52`$ 是两种失败所需的负指数，两个单整数相加即可。它没有断言 $`t=300`$ 时长矩能在这些未命中率下得到足够多的已选分数，也不宣称外部模块已能合用这个起点。
