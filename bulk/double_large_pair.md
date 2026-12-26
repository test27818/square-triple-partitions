# 双大素数族两个拆端的任意测试与小集估计

沿用 [双大素数计数稿](double_large.md) 的

```math
      Py=pqc+2,\qquad a=pP,\quad b=qy.
```

$`P,y`$ 是素数，$`p,q`$ 是奇数。置 $`K=\sqrt N,\ L=\log N`$，取

```math
   N^\delta\ll U\ll N^{1/2-\delta},\quad S=K/U,\quad M=KU,\quad Y=N/U .
```

在 $`p\asymp S,\ q\asymp U,\ P\asymp M,\ y\asymp Y`$ 中各取一个固定比例子区间，宽度相对于各尺度有固定正下界。以 $`1/p,1/q,\log P,\log y`$ 分别在四个位置上归一化为概率测度，记其独立乘积均值为 $`\mathbb E`$，各范数都指对应边缘概率测度的范数。

记 $`D'=\prod_{3\le\ell\le R}\ell`$，积只取奇素数。令 $`W_\ell`$ 为双大素数计数稿 (4) 的局部因子。在 $`pq\mid Py-2`$ 时令 $`c=(Py-2)/(pq)`$，定义

```math
 \begin{aligned}
 K_R&=pq\,\mathbf1_{pq\mid Py-2}\prod_{3\le\ell\le R}W_\ell(p,q,c),\\
 K_R^*&=K_R\prod_{\ell>R,\ \ell\mid pq}(1-1/\ell),\\
 T_R(F,G)&=\mathbb E K_R F(p,P)G(q,y),\\
 T_R^*(F,G)&=\mathbb E K_R^* F(p,P)G(q,y).
 \end{aligned}                                                        \tag{1}
```

不满足整除条件时核为零。此处已经限制 $`p,q`$ 为奇数，故略去共同常数 $`8/5`$。本稿不使用大素数替换引理。

## 1　结论

固定 $`R,\delta`$。以下误差对任意复值测试一致，测试可依赖 $`N`$，不要求有界。记 $`F_0=F-\mathbb EF,\ G_0=G-\mathbb EG`$。有

```math
 |T_R^*(F,G)-(\mathbb EF)(\mathbb EG)|
 \le
 \frac{1+\sqrt{97}}{18}\|F_0\|_2\|G_0\|_2
          +o(1)\|F\|_2\|G\|_2.                                      \tag{2}
```

常数 $`(1+\sqrt{97})/18<0.603`$。对任意 $`1\le J\le L^{30}`$，

```math
 |T_R^*(F,G)|\ll_{\delta,R}
       J^2\|F\|_1\|G\|_1+
       (J^{-1/3}+L^{-3})\|F\|_2\|G\|_2.                            \tag{3}
```

取两个参数集合 $`E\subseteq\{(p,P)\},\ B\subseteq\{(q,y)\}`$，各自密度为 $`\sigma,\theta`$。对**原来的非负核**也有

```math
 T_R(\mathbf1_E,\mathbf1_B)
 \ll_{\delta,R} \sqrt{\sigma\theta}
       \left((\sigma\theta)^{1/28}+L^{-1}\right).                  \tag{4}
```

若一个集合密度趋零且另一个不更大，则相交的边质量是前者密度的 $`o(1)`$ 倍。对 $`|F|,|G|\le1`$，原核与校正核在双线性平均上的差为 $`O(R^{-1/2})+o_R(1)`$，故 (2) 也给出原核的有界测试估计。

这是**同一倍长矩形内**的结论。跨块使用时要核对集合在各块中的占比。若两个集合都集中于一小段素因子指数，本结论不能把该段内的满密度误当成小密度。

## 2　按本原乘法特征展开

记 $`\chi`$ 为狄利克雷特征，$`\sum_{\chi\bmod d}^*`$ 仅取导子为 $`d`$ 的本原特征。记

```math
 A_{p,\chi}=\mathbb E_P F(p,P)\chi(P),\qquad
 B_{q,\chi}=\mathbb E_y G(q,y)\chi(y).
```

对奇数 $`d`$ 定义

```math
 \Gamma_d(p,q)=
 \prod_{\ell^k\parallel d}
 \left(\mathbf1_{\ell^k\mid pq}
       -\frac{\mathbf1_{k=1,\ \ell\le R,\ \ell\nmid pq}}
                       {\ell(\ell-2)}\right).
```

空积为一。则

```math
 T_R^*(F,G)=
 \mathbb E_{p,q}\sum_{d\mid D'pq}\Gamma_d(p,q)
        \sum_{\chi\bmod d}^{*}\overline{\chi(2)}
                          A_{p,\chi}B_{q,\chi}.                    \tag{5}
```

确实，$`P,y>D' p q`$ 最终成立。对 $`\ell^h\parallel p q,\ h\ge1`$，(1) 中的局部核为
$`\varphi(\ell^h)\mathbf1_{P y\equiv2\bmod\ell^h}`$，它是单位群上全部特征在 $`Py/2`$ 处的和。当 $`\ell\le R`$ 且 $`\ell\nmid pq`$ 时，(4) 中对应的局部权等于

```math
        1-\frac{1}{\ell(\ell-2)}
            \sum_{\substack{\chi\bmod\ell\\\chi\ne\chi_0}}
                          \chi(Py/2).
```

两式相乘，按本原导子归并即得 (5)。其中 $`d=1`$ 恰给出均值乘积。

## 3　大导子对任意测试的一致估计

置 $`H=L^{30}`$。固定 $`p`$，令 $`\mathcal D(p)`$ 为能整除 $`D'p q`$ 的所有不同正整数 $`d`$，这里 $`q`$ 取遍所在区间。则

```math
        \sum_{d\in\mathcal D(p)}\sum_{\chi\bmod d}^*
             |A_{p,\chi}|^2
           \ll_{\delta,R} L^2\,\mathbb E_P |F(p,P)|^2.           \tag{6}
```

关键是任意两个这样的分母最小公倍数至多 $`D'p q_1 q_2\ll_R S U^2=O_R(M)`$。各既约分数 $`j/d`$ 互异时的间距因此 $`\gg_R1/M`$。令 $`a_P=(\log P)F(p,P)/\sum_{P'}\log P'`$，则

```math
 \sum_{\chi\bmod d}^* \left|\sum_P a_P\chi(P)\right|^2
       \le\frac{\varphi(d)}d \sum_{j\bmod d}^{*}
                       \left|\sum_P a_P e(jP/d)\right|^2 .         \tag{7}
```

为核对 (7)，对本原 $`\chi`$，和
$`\sum_{j\bmod d}^{*}\overline{\chi(j)}e(jn/d)`$
在 $`n`$ 为单位时等于 $`\chi(n)`$ 乘固定高斯和，非单位时为零。后一结论由在模 $`d/(n,d)`$ 的单位投影核中取使 $`\chi`$ 非平凡的元素可知，否则 $`\chi`$ 不是本原。对 $`n`$ 取平方和得高斯和模方为 $`d`$。在 (7) 左边代入此式，把本原特征的平方和放大到所有特征，即得所列上界。用 [间距估计 (7) 的对偶式](bulk.md) 并注意 $`\sum_P|a_P|^2\ll (L/M)\mathbb E_P|F|^2`$，即得 (6)。交换 $`p,P`$ 和 $`q,y`$ 后同理，因为 $`U S^2=Y`$。

对 (5) 中 $`d>H`$ 的部分，令 $`r=d/(d,D'p)`$。分两类作柯西不等式，使用 $`|\Gamma_d|\le1`$。

* 若 $`r>H^{1/3}`$，固定 $`p,d`$ 后必须有 $`r\mid q`$。按 $`1/q`$ 归一化后，该事件概率 $`\ll H^{-1/3}`$。因此 (6) 对 $`A`$ 一侧的总平方和多出 $`O(H^{-1/3})`$ 因子，另一侧直接用同类不等式。
* 若 $`r\le H^{1/3}`$，则固定 $`q,d`$ 后，$`p`$ 必满足 $`d\mid D'p v`$ 对某个 $`v\mid d,\ v\le H^{1/3}`$ 成立。由于 $`p`$ 的尺度固定，其概率至多

```math
          O_R\left(\sum_{v\le H^{1/3}}\frac v d\right)
                       \ll_R H^{-1/3}.
```

这次在 $`B`$ 一侧省下同一因子。

区间长度与尺度同阶保证上述整除概率 $`\ll 1/r`$ 等估计，即使模数与区间长度相近也成立。由此大导子的双线性贡献至多

```math
             O_{\delta,R}(L^2 H^{-1/6})\|F\|_2\|G\|_2
                 =O_{\delta,R}(L^{-3})\|F\|_2\|G\|_2.             \tag{8}
```

整个估计没有把 $`\tau(p)`$ 当成对数幂的逐点量。

## 4　小导子与局部算子

对 $`d\le H`$ 的全体本原特征，在 $`P`$ 的概率空间上，Gram 矩阵是 $`\mathrm{Id}+o(1)`$，误差取算子范数。事实上不同本原特征的比是模两导子最小公倍数的非主特征，模数至多 $`H^2`$。由 [Siegel–Walfisz 定理](https://arxiv.org/pdf/2108.10878#page=3)，每个非对角内积小于任意固定负对数幂的常数倍，足以抵消 $`O(H^2)`$ 个特征的损失。对 $`y`$ 同理。因此

```math
 \sum_{d\le H}\sum_{\chi\bmod d}^*\mathbb E_p|A_{p,\chi}|^2
                  \le(1+o(1))\|F\|_2^2.                          \tag{9}
```

只取 $`1<d\le H`$ 时右侧可改为 $`(1+o(1))\|F_0\|_2^2+o(1)\|F\|_2^2`$。以 $`F_0`$ 代 $`F`$ 后常数部分由同一定理控制。

在 (5) 中 $`\Gamma_d`$ 自身已保证 $`d\mid D'pq`$。固定 $`d\le H`$ 后，$`\Gamma_d`$ 只依赖 $`p,q\bmod d`$。奇数 $`p,q`$ 分别带 $`1/p,1/q`$ 权的概率在各类中与 $`1/d`$ 之比为 $`1+O(d/S+d/U)`$，由等差数列求和立即得到。因此作为 $`\ell^2(q)\to\ell^2(p)`$ 的积分核，其范数至多为均匀模 $`d`$ 版本的 $`1+o(1)`$ 倍。可先把两边函数分别对剩余类作条件平均，再把各类测度比的平方根收到函数中。中国剩余定理将均匀版本分解成逐素数张量积，各因子的算子范数相乘。

令 $`v,w`$ 为两个独立均匀剩余类在素数 $`\ell`$ 上的赋值，超过 $`k`$ 的部分忽略。对于 $`\ell^k\parallel d,\ k\ge2`$，局部核是 $`\mathbf1_{v+w\ge k}`$。它的算子范数平方不超过希尔伯特–施密特范数平方，即

```math
      \Pr(v+w\ge k)=\frac{k+1-k/\ell}{\ell^k}\le\frac7{27}.
```

对于 $`k=1`$，在“单位”与“倍数”两类的归一化指示基中矩阵是

```math
       \begin{pmatrix}
        -\mathbf1_{\ell\le R}\dfrac{\ell-1}{\ell^2(\ell-2)}
              &\dfrac{\sqrt{\ell-1}}{\ell}\\[4pt]
         \dfrac{\sqrt{\ell-1}}{\ell}&\dfrac1\ell
       \end{pmatrix}.
```

$`\ell=3`$ 时因 $`R\ge3`$，特征值为 $`(1\pm\sqrt{97})/18`$。$`\ell\ge5`$ 时希尔伯特–施密特范数平方至多
$`2/\ell-1/\ell^2+1/(\ell^2(\ell-2)^2)\le82/225<(0.604)^2`$。
为核对精确的 (2) 常数，取真实的左上角平方而不放大，$`\ell=5`$ 时得 $`9/25+16/5625<((1+\sqrt{97})/18)^2`$，$`\ell\ge7`$ 已远小于此界。每个素因子处的范数平方也都至多 $`(k+1)/\ell^k`$。故对 $`1<d\le H`$，

```math
     \|\Gamma_d\|_{2\to2}
        \le(1+o(1))\min\left(\frac{1+\sqrt{97}}{18},
                                      \sqrt{\tau(d)/d}\right).      \tag{10}
```

对 (5) 每个特征项先应用 (10)，再对全部特征用柯西和 (9)，结合 (8) 即得 (2)。使用 $`\sqrt{\tau(d)/d}\ll d^{-1/3}`$ 于 $`J<d\le H`$，其余 $`d\le J`$ 的 $`O(J^2)`$ 个特征逐个按 $`\|F\|_1\|G\|_1`$ 估计，便得 (3)。

## 5　原来的权与小集

设 $`h_R(p)=\prod_{\ell>R,\ \ell\mid p}(1+1/(\ell-1))`$。逐项有

```math
              K_R^*\le K_R\le h_R(p)h_R(q)K_R^* .
```

对任意固定 $`k\ge1`$，由展开乘积及整除概率，

```math
 \mathbb E_p(h_R(p)^k-1)
  \ll\prod_{\ell>R}\left(1+
               \frac{(1+1/(\ell-1))^k-1}{\ell}\right)-1
        \ll_k 1/R .                                                \tag{11}
```

$`q`$ 上同样成立。另有逐点 $`h_R(p)\ll L`$，因为 $`\ell\le L`$ 的乘积放到全体整数上至多 $`L`$，更大素数的个数 $`O(L)`$，其总因子有界。由 (11) 得 $`\|h_R-1\|_2\ll R^{-1/2}`$。把 (2) 用于 $`h_R(p)h_R(q)-1=(h_R(p)-1)h_R(q)+(h_R(q)-1)`$ 的两项，便得到第一节所说的有界测试误差。

记 $`z=\sigma\theta`$，假设 $`z>0`$。对 (3) 取 $`F=h_R(p)\mathbf1_E,\ G=h_R(q)\mathbf1_B`$，并令
$`J=\min(z^{-3/14},L^{30})`$。
用 (11) 中的 $`k=28`$ 和赫尔德不等式，得

```math
       \|F\|_1\|G\|_1\ll z^{1-1/28},\qquad
       \|F\|_2\|G\|_2\ll z^{1/2-1/28}.
```

所以 (3) 第一项至多 $`O(z^{1/2+1/28})`$，$`J=z^{-3/14}`$ 时第二项的 $`J^{-1/3}`$ 部分也是同一上界。若 $`J=L^{30}`$，则该部分及任何情况下的 $`L^{-3}`$ 项均可改用 $`\|F\|_2\|G\|_2\ll L^2\sqrt z`$ 控制。于是得 (4)。

## 6　与真实标签的对应

在固定比例矩形中，若所有标签都在某固定正比例区间，则 $`pP`$ 与 $`qy`$ 各自唯一确定自己的参数，因为相应标记素数大于 $`\sqrt N`$。拆端参数空间的单点概率与 $`L/N`$ 同阶。对原始整除条件的加权和，(1) 中的 $`pq`$ 正好抵消概率测度中的 $`1/(pq)`$，余下是 (2) 所需的两素数对数权及局部因子。每矩形的总度量级为 $`N/L`$。对非负上界，可把 $`a,b,c`$ 的区间指示丢去，实变量权用上确界控制。于是对相近大小的两个拆端标签集，只要各自在对应矩形中的相对占比趋零，它们同时出现的真实边权为这两个集合较大基数的 $`o(1)`$ 倍。

本稿的间隙估计只针对两个拆端之间。它既不允许把整端的取值看成独立变量，也没有排除一个小集主要由整端吞掉所有搭档的可能性。
