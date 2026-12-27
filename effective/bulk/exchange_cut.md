# 换因子三角形的附加点估计

本稿处理 [04 换因子](../structural/04_exchange.md) 和 [05 主点计数](../structural/05_counts.md) 中未完成的附加点交数。要修改一处抽样规则。**一个三角形内的每条无向边，至多开启一个方向。** 每个方向仍用两份不同的标记交换。允许只开一个方向，或同时开三条有向边。特别是可以开 $`x\to y,\ z\to y,\ z\to x`$，三者足够作

```math
               h_+(x)\approx h_-(y)\approx h_+(z)\approx h_-(x)
```

的比较。要对另一个主点作同一比较，另用一个定向。不能在以下第 3 节直接加入同一条边的反向标记。

## 1　估计的精确形式

用 $`X`$ 为主尺度，$`L=\log X,\ K=\sqrt X`$。取

```math
  x+y=z,\quad x=g x',\ y=g y',\ z=g z',\qquad
  x'U-y'V=1,\quad W=U+V,\quad l=2/g,\quad g\in\{1,2\}.
```

主点 $`x,y,z\asymp X`$，分母 $`U,V,W\asymp K`$。给 $`x,y,z`$ 分别配分母 $`V,U,W`$，三条边的附加点为相应两分母乘积再乘 $`l^2`$。对一个所检验的方向，记其起始主点为 $`g n`$，目标主点为 $`g m`$，**起点配分母 $`E`$，目标配分母 $`D`$**。第三分母记为 $`F`$，于是

```math
           n D-m E=\sigma,\qquad \sigma=\pm1,\qquad
                 F=|D\pm E|\asymp K.                              \tag{1}
```

第三个约化主点形如 $`|m\pm n|`$。剩下的符号按所选方向固定。给定 $`n,D,E`$ 唯一确定原三角的所有参数，且 $`(D,E)=1`$。

每份换法有两批固定素数区间。不同份的全部区间互不相交，均在 $`[X^\alpha,X^\beta]`$，固定 $`0<\alpha<\beta<10^{-5}`$。取每批各一枚素数的乘积 $`P_i`$ 整除该换法的目标主点。再取同两批各一枚素数，分别整除目标和起点的配分母，其积为 $`R_i`$，且 $`P_i\asymp R_i`$。具体的区间可以更窄，比例和上限资格条件如 [04](../structural/04_exchange.md)。采用以下次序。

* 整除**起点**配分母的批次称小批，全部小批的指数上界记为 $`\beta_-`$。
* 整除**目标**配分母的批次称大批，全部大批的指数下界记为 $`\alpha_+`$。要求 $`30\beta_-<\alpha_+`$。
* 每份可照旧使两批的指数上下端之比各为 $`e^{M_0}`$，$`M_0`$ 为固定大数。把 [04 式 (8)](../structural/04_exchange.md) 的主导区间取为大批，即原稿中较大指数的那一批。两枚素数在两分母上的放置次序允许互换，实际采用上述放置。

最多开启 $`j\le6`$ 份。对本次检验的其中一份，简记为

```math
       P=P_i,\quad R_i=r_1 r_2,\qquad
       r_1\mid D,\ r_2\mid E,\quad r_1\text{ 大批},\ r_2\text{ 小批}.
```

换后的真实边是

```math
        \big\{g n,\;g mR_i/P,\; A=l^2 P D' E'\big\},\qquad
                         D'=D/r_1,\quad E'=E/r_2 .                 \tag{2}
```

除下述上界外，实际行权 $`\omega`$ 的限制可以任意增加。取足够小的固定 $`\zeta>0`$，$`Z=X^\zeta`$，令

```math
      h(a)=\prod_{\substack{5\le p\le Z\\p\mid a}}\frac12 .
```

设

```math
      0\le\omega\ll
          K^{-1}L^{3/2+j}\,h(D)h(E)h(F)\,
                    \mathcal C,\qquad
       \mathcal C=\prod_{v=x,y,z}(v/\varphi(v))^2 .                 \tag{3}
```

[05 式 (1)](../structural/05_counts.md) 乘实际的换法权满足此式，因为三个分母两两互素，奇素数校正因子 $`C_p\le(1-1/p)^{-2}`$，每份实位归一化至多 $`O(L)`$。所有常数可以依赖固定的各个实区间、素数区间和 $`\zeta`$，但与集合及 $`X`$ 无关。

**引理。** 任意 $`S,T\subseteq[1,X]`$，令 $`\rho=(|S|+|T|)/X\le1`$，有

```math
       \sum_{\rm 行}\omega\,\mathbf1_{gn\in S,\ A\in T}
                   \ll X\left(\rho^{1.02}+L^{-500}\right).         \tag{4}
```

这里先固定方向与被检换法。特别是当 $`h_+,h_-`$ 的支撑均为 $`o(X)`$，上确界至多 $`L^{300}`$ 时，

```math
 \sum_{\rm 行}\omega\min(h_+(gn),h_-(A))
           \le o(1)(\|h_+\|_1+\|h_-\|_1)+o(X).                    \tag{5}
```

这是把 (4) 逐高度积分。这里不需要 [04](../structural/04_exchange.md) 原来要求的 $`o(1)\sqrt{|S||T|}`$ 形式，高于 $`L^{300}`$ 的部分可先用[三角形稀疏估计](triangle_divisor.md)单独处理。

每个真实无序组三元组的被检换法总权至多 $`X^{-1/2+o(1)}`$。确实指定角色后，$`A`$ 给出 (2) 中的因数分解，$`R_i`$ 整除换出的主点，故有 $`X^{o(1)}`$ 种可能。恢复制换前的 $`n,m,D,E`$ 后，其余标记选择数有固定上界。

## 2　按三个目标位置固定乘积

以 $`B,B_1,B_2`$ 依次表示目标是 $`n,m,|m\pm n|`$ 的那些 $`P_i`$ 的乘积，空积为一。三个数两两互素，因子均大于 $`X^\alpha`$，$`B B_1 B_2\le X^{12\beta}`$。给定这些标记与 $`D,E`$，(1) 及主点整除条件是

```math
   n\equiv0\bmod B,\qquad
   nD\equiv\sigma\bmod E B_1,\qquad
   n(D\pm E)\equiv\sigma\bmod E B_2 .                             \tag{6}
```

这里 $`B_2\mid m\pm n`$ 取相同的符号。有解时 $`(B,E)=1`$，且两个乘子在各自模数上均为单位。故合并后是模

```math
                        M=E B B_1 B_2
```

的一个整数类 $`b(D)`$。即使 $`E`$ 与 $`B_1`$ 或 $`B_2`$ 有公共因子，第二、三模数的最大公因数也恰为 $`E`$，结论不变。

一个重要的逆向性质是若 $`s\mid M,\ s_0=s/(s,B)`$，则在固定 $`E,B,B_1,B_2`$ 时

```math
                 b(D)\equiv b(\widetilde D)\bmod s
                 \ \Longrightarrow\
                      D\equiv\widetilde D\bmod s_0.               \tag{7}
```

事实上 $`s_0\mid EB_1B_2`$，对 $`s_0`$ 的每个素数幂，总有 (6) 后两式之一的模数含此幂。因右侧为单位，可以反解 $`D`$。

暂去掉 (3) 中的 $`\mathcal C`$。固定 $`B`$ 的各因子和所属位置，记

```math
 {\cal U}_B(D,E;T)=
     \frac K E L^{3/2+j}h(D)h(E)h(F)
       \sum_{\substack{\text{其余相容的标记}\\ A\in T}}
                                  \frac1{B_1 B_2}.
```

该和包括所有 $`R_i`$，固定 $`B`$ 时也未固定同一位置的 $`R_i`$。定义中只保留各标记的范围、$`P_i\asymp R_i`$、$`R_i`$ 的分母整除条件、(6) 的相容性和 $`A\in T`$。不再用任何关于 $`n`$ 实际位置的额外筛选，故可在 (6) 的整个进程上使用。取 $`D,E\asymp K`$ 的固定正比例范围，要求 $`(D,E)=1,\ F\asymp K`$。记去掉 $`A\in T`$ 的权为 $`\mathcal U_B(D,E)`$，记

```math
             \langle f\rangle=K^{-2}\sum_{D,E} f(D,E),
                     \qquad \tau=|T|/X,\quad V_*=L^{10000}.
```

下节证明以下三个界，对固定 $`B`$ 一致。

```math
 \begin{split}
 \left\langle {\cal U}_B\mathbf1_{h\mid E,\ D\equiv r\bmod h}\right\rangle
                  &\ll h^{-2}\chi(h)^4,\\
 \left\langle{\cal U}_B(D,E;T)\right\rangle
                  &\ll_\epsilon \tau^{1-\epsilon},\\
 \left\langle {\cal U}_B\,\tau_R(E)^k\right\rangle
                  &\ll_{k,\epsilon} R^\epsilon,\qquad
                   \tau_R(E)=\sum_{h\mid E,\ R\le h<2R}1 .
 \end{split}                                                       \tag{8}
```

这里 $`\chi(h)=h/\varphi(h)`$，第一式允许任意 $`h\le V_*^{O(1)}`$，$`r`$ 任意，第三式 $`1\le R\le V_*`$。$`k`$ 为任意预先固定正整数，$`\epsilon>0`$ 固定。第一式中的整数 $`h`$ 与函数 $`h(D)`$ 由是否带自变量区分。

## 3　局部上界与交换后的乘积

确定 $`D,E`$ 后，可先去掉任何既不以 $`n`$ 为目标、也不是被检换法的其他标记。
因为 $`R_i`$ 是指定分母的大素数因子之积，只有常数种选择。再对满足 $`P_i\asymp R_i`$ 的两素积求和，$`\sum 1/P_i\ll1/L`$。这是固定一枚素数后，另一枚在固定比例区间内倒数和为 $`O(1/L)`$，然后对第一枚求有界倒数和。该上界抵掉恰好一份 $`L`$。求 $`{\cal U}_B`$ 的上界时，被检换法也可这样去掉。

### 3.1　（8）第一、三式

在固定 $`B`$ 而未固定其对应 $`R_i`$ 的位置，先取出全部 $`R_i`$。它们的素数分散整除 $`D,E,F`$，每枚素数只对应一条非退化线性条件。因各批不交，三种整除条件在独立剩余类模型中合计给 $`\prod_i 1/R_i`$。限制 $`h\mid E,\ D\equiv r\bmod h`$ 给 $`h^{-2}`$。剩余小素数权的模型均值至多

```math
      \prod_{\substack{5\le p\le Z\\p\nmid h}}
            \left(1-\frac{3}{2p}+O(p^{-2})\right)
                \ll L^{-3/2}\chi(h)^4 .
```

这是因为 $`D,E,D\pm E`$ 三条线模 $`p`$ 只在原点相交，对 $`p\mid h`$ 的部分直接用权不超过一。计数时可放宽 $`F`$ 的范围，保留其小素数处的整除权，且允许忽略 $`(D,E)=1`$。

把独立模型转回真实区间的上界，用 分块容斥（另稿 `bulk/farey_pentagon.md`） 第 3 节。每一个涉及的小素数模数与总展开项数至多 $`X^{C_0\zeta}`$，$`C_0`$ 只需取一个固定常数。约定

```math
      C_0\zeta<\min(\alpha/100,\alpha_+/100).
```

总模数至多 $`h X^{12\beta+C_0\zeta}`$，故两个长 $`\asymp K`$ 的区间内逐剩余类取整，乃至对全部展开项求和，误差仍小于主尺度乘一个固定负幂。这里主尺度按固定标记为 $`h^{-2}\prod 1/R_i`$，取整可相对这一尺度计，因为每个展开项仍保留这些基础剩余类条件。再用
$`\sum_{R_i\asymp P_i}1/R_i\ll1/L`$ 支付每个剩余槽的 $`L`$，得到第一式。

第一式对 $`r`$ 求和给出 $`h^{-1}\chi(h)^4`$。展开 $`\tau_R(E)^k`$，按各 $`h_i`$ 的最小公倍数 $`d`$ 归并，每个 $`d`$ 至多对应 $`\tau(d)^k`$ 份，故

```math
     \left\langle {\cal U}_B\,\tau_R(E)^k\right\rangle
                  \ll\sum_{d\le(2R)^k}\frac{\tau(d)^k\chi(d)^4}{d}
                  \ll_{k,\epsilon} R^\epsilon.
```

即为第三式。

### 3.2　固定 $`A`$ 的乘积权

除被检换法外，仍保留以 $`n`$ 为目标的换法。关键在于其起点只能是第三主点。即使有两份这样的换法，它们的分母条件都为

```math
       \rho_i\mid E,\qquad \lambda_i\mid F,\qquad
        R_i=\rho_i\lambda_i\asymp P_i,\qquad
                   \lambda_i\le X^{\beta_-}.                     \tag{9}
```

因为同一个无向边没有反向标记。这里 $`\rho_i,\lambda_i`$ 分别属于该份的大批、小批。正是 (9) 让固定 $`B`$ 的估计保留 $`T`$ 的密度。

固定 $`A\in T`$，先取 $`P`$ 的两枚素数，均为 $`A`$ 的大于 $`X^\alpha`$ 的素因子，只有常数个选择。
再固定

```math
                D'E'= A/(l^2P),\qquad (D',E')=1,\qquad
                U_1=K/D',\quad U_2=K/E'.
```

必须 $`r_1\asymp U_1,\ r_2\asymp U_2,\ U_1 U_2\asymp P`$。由各批不同，(9) 中的 $`\rho_i`$ 均整除 $`E'`$，所以也只有常数种选择。给定这些素数与小批 $`\lambda_i`$，先取 $`r_2`$，至多 $`O(U_2/L)`$ 种。对 $`r_1`$ 要求为大批素数，且

```math
                r_1 D'\pm r_2 E'\equiv0\bmod \lambda_i .
```

各自有解时恰给一个类，因 $`(D',E')=1`$ 且 $`\lambda_i\ne r_2`$。

令 $`Q=\prod\lambda_i`$，无此类标记时 $`Q=1`$。把 $`r_1`$ 的素性放宽为不被 $`5\le p\le Z`$ 中任一素数整除，同时保留 $`h(F)`$，按 (9) 的级数上筛，则

```math
          \sum_{r_1} h(F)
           \ll \frac{U_1}{Q} L^{-3/2}\,\chi(A)^4.                 \tag{10}
```

这里对 $`p\nmid A`$，$`r_1\equiv0`$ 和 $`F\equiv0`$ 两类不同，所以每个局部保留率为 $`1-3/(2p)`$。对 $`p\mid A`$ 的额外损失用 $`\chi(A)^4`$ 支付。按同一分块容斥，$`Q\le X^{2\beta_-}`$ 而 $`U_1\gg X^{\alpha_+}`$，故取整余项有固定幂次节省。这就是把各起点配分母的素因子均放在小批的原因。

由 (9)，在 $`\rho_i,P_i`$ 已固定后，$`\lambda_i`$ 只有一个固定比例区间，故 $`Q^{-1}`$ 求和每份给 $`O(1/L)`$，抵消每份根标记的 $`L`$。把 (10)、$`r_2`$ 的计数、$`U_1U_2\asymp P`$、被检方向的 $`1/P`$ 和其余 $`L^{3/2+1}`$ 相乘，得到至多

```math
                  O\big(\chi(A)^4 h(D') h(E')\big).
```

这里被检换法的 $`P`$ 属于 $`B_1`$，没有成为固定根的标记。对全部互素分解 $`D'E'=n_0=A/(l^2P)`$，有

```math
            \sum_{D'E'=n_0,\ (D',E')=1}h(D')h(E')\ll_\zeta1 .
```

每个 $`5\le p\le Z`$ 的完整素幂只有两个放置位置，每个付 $`1/2`$，恰好抵消。2、3 和大于 $`Z`$ 的不同素因子只有常数枚。最后

```math
        \left\langle {\cal U}_B(D,E;T)\right\rangle
                  \ll X^{-1}\sum_{A\in T}\chi(A)^4
                  \ll_\epsilon \tau^{1-\epsilon}.
```

最后一条由 $`\chi`$ 任意固定阶矩有界及赫尔德即得，证明 (8)。

## 4　按模 $`M`$ 展开并估计大分母

在 (3) 中先去掉 $`\mathcal C`$。实际限制可放宽为 $`g n\in S,\ A\in T`$ 及第 2 节定义的标记约束，并按 (6) 计 $`n`$。记 $`S'=\{n:g n\in S\}`$。每份记录的进程指示展开为

```math
          M^{-1}\sum_{s\mid M}c_s(n-b(D)),
                  \qquad c_s(v)=\sum_{j\bmod s}^*\mathrm e(jv/s).
```

先取 $`s_0=s/(s,B)>V_*`$。记这些项在频率 $`j/s`$ 上（含 $`1/K`$ 的归一化）的合并系数为 $`C_{s,j}`$。在 $`E,B,B_1,B_2`$ 固定后，给定 $`D`$，其余标记选择数有固定上界。由 (7) 和完整分子正交性，对任意 $`|w_D|\ll1`$，

```math
      \sum_{j\bmod s}
         \left|\frac1K\sum_D w_D\mathrm e(-j b(D)/s)\right|^2
             \ll s\left(\frac1K+\frac1{s_0}\right).
```

这里固定一个 $`D`$ 后可行的 $`\widetilde D`$ 至多 $`O(1+K/s_0)`$。同一 $`M`$ 可以按 $`E`$ 及至多 12 枚素数分解，重数至多 $`\tau_{13}(M)`$，且 $`M\ll K X^{12\beta}`$。因此

```math
       \sum_{\substack{E,B,B_1,B_2\\s\mid M}}\frac1M
            \ll \frac{\tau_{13}(s)L^{13}}s,
```

由 $`\tau_{13}(uv)\le\tau_{13}(u)\tau_{13}(v)`$ 可见。利用 $`s_0\ge\max(V_*,s/X^{12\beta})`$，对系数二范数用三角不等式，再用
$`\sum_{s\le H}\tau_{13}(s)^2\ll H(1+\log H)^{168}`$，得到

```math
       \sum_{R\le s<2R}\sum_j^* |C_{s,j}|^2
       \ll L^{300}\left(\frac1K+
                      \min\left(\frac1{V_*},\frac{X^{12\beta}}R\right)
                       \right).                                  \tag{11}
```

上面的二阶矩由 $`\tau_{13}^2\le\tau_{169}`$ 逐素比较。可把两组 13 元指数分解看作行和与列和，按固定的顺序用一个非负整数矩阵同时实现，矩阵能恢复这两组分解。

对 $`[1,X]`$ 用 间距大筛（另稿 `bulk/lift_all.md`） 式 (8) 的对偶形式，每块平方和再乘 $`O(X+R^2)`$。当 $`R\le K`$，用 $`V_*^{-1}`$。当 $`K<R\ll KX^{12\beta}`$，相对于 $`X`$ 的额外代价至多 $`O(X^{24\beta})`$，可用 $`K^{-1}+X^{12\beta}/R`$ 支付且仍有固定幂次节省。最后用柯西对 $`n\in S'`$ 求和，并加上 $`O(L)`$ 个块，总贡献至多 $`O(X L^{-4000})`$。

## 5　把根标记整除条件完整放回

考察 $`s_0\le V_*`$。所有标记素数均超过 $`V_*`$，所以 $`s_0=h\mid E`$，且 $`(h,B)=1`$。对固定记录把 $`s`$ 中来自 $`B`$ 的所有分母重新合并，

```math
     \sum_{\substack{s\mid M\\s/(s,B)\le V_*}}
             c_s(n-b(D))
       = B\,\mathbf1_{B\mid n}
                   \sum_{\substack{h\mid E\\h\le V_*}}
                          c_h(n-\sigma\bar D).
```

因 (6) 使 $`b(D)\equiv0\bmod B`$，并且模 $`h`$ 的值为 $`\sigma\bar D`$，故此式准确。不能把 $`B\mid n`$ 视为与 $`n\in S'`$ 独立。

记 $`\sigma_B=B\,\#\{n\in S': B\mid n\}/X`$，并定义

```math
     F_B(h,j)=\frac B X\sum_{n\in S',\, B\mid n}\mathrm e(jn/h),
\quad
     G_B(h,j)=\left\langle{\cal U}_B(D,E;T)\,
             \mathbf1_{h\mid E}\mathrm e(-j\sigma\bar D/h)\right\rangle.
```

则小分母贡献为

```math
              X\sum_B\frac1B
               \sum_{h\le V_*}\sum_j^* F_B(h,j)G_B(h,j).           \tag{12}
```

有

```math
       \sum_B1/B\ll1,\qquad
           \sum_B\sigma_B/B\ll |S|/X,\qquad
      \sum_{h\le V_*}\sum_j^* |F_B(h,j)|^2\ll\sigma_B .
```

第一式由各批素数倒数和，第二式用每个 $`n\le X`$ 只有有界个可能的标记组合。对第三式写 $`n=B n'`$，乘 $`B`$ 在模 $`h`$ 的既约分子上是置换，故直接用长度 $`X/B`$、间距 $`V_*^{-2}`$ 的大筛。

在 $`h\le J`$ 上用 $`|F_B|\le\sigma_B,\ |G_B|\ll\tau^{.99}`$。对较大分母，先记

```math
         G_B^0(h)=\left\langle{\cal U}_B(D,E;T)
                                      \mathbf1_{h\mid E}\right\rangle .
```

因为 $`D`$ 为单位，按全部分子取平方和得到

```math
 \sum_j^* |G_B(h,j)|^2
       \le h\,G_B^0(h)
                  \max_{r\bmod h}
                    \left\langle{\cal U}_B(D,E)
                            \mathbf1_{h\mid E,\ D\equiv r\bmod h}\right\rangle
       \ll \frac{\chi(h)^4}h G_B^0(h).
```

对 $`R\le h<2R`$ 求和，用 (8) 的第二、三式和赫尔德，

```math
 \sum_{R\le h<2R}G_B^0(h)
      \le\left\langle {\cal U}_B(D,E;T)\right\rangle^{.99}
       \left\langle {\cal U}_B(D,E)\tau_R(E)^{100}\right\rangle^{.01}
             \ll \tau^{.98} R^{.01}.
```

故 (12) 在除以 $`X`$ 后，由幂均值及柯西所得上界为

```math
    \ll J^2 (|S|/X)\tau^{.99}
         + (|S|/X)^{1/2}\tau^{.49} J^{-.49}.
```

这里用 $`\chi(h)^4\ll R^{.01}`$ 与倍长块求和。若 $`\rho\ge L^{-1000}`$，取 $`J=\rho^{-1/8}`$，上界为 $`O(\rho^{1.05})`$。若 $`\rho<L^{-1000}`$，取 $`J=1`$，上界为 $`O(L^{-990})`$。加上第 4 节的大分母，证明去掉 $`\mathcal C`$ 时总量为

```math
                         O(X(\rho^{1.05}+L^{-990})).               \tag{13}
```

## 6　恢复小素数校正因子

固定 $`D,E`$ 与全部标记后，按 (6) 的进程看 $`n,m,m\pm n`$。三者作为进程变量的仿射函数，在只要求基本式 (1) 时步长分别是 $`E,D,D\pm E`$，绝对值均 $`\asymp K`$。每条式子的截距与步长互素，因为 (1) 的行列式为单位。附加标记以后各步长乘 $`B B_1 B_2`$。在任何一个主点的仿射式中，截距与新步长的公因子都只可能来自这些标记的固定多枚大素数。

取任何固定整数 $`k\ge1`$。在每一条这样的进程中，$`\chi(v)^k`$ 的总和至多 $`O_k(X/M)`$，只计 $`n\ll X`$ 且相应绝对值 $`1\le |v|\ll X`$ 的项。事实上

```math
                 \chi(v)^k=\sum_{d\mid v}b_k(d),
        \quad b_k(p)=(1-1/p)^{-k}-1=O_k(1/p),
```

系数乘法且只在平方自由数上非零。若步长为 $`l`$，相容时 $`d\mid v`$ 的次数至多 $`O(X(d,l)/(M d)+1)`$。主项中 $`(d,l)`$ 的实际素因子只能来自 $`B B_1 B_2`$，故倒数和的欧拉积一致有界。取整误差至多 $`\sum_{d\ll X}b_k(d)\ll L^{O_k(1)}\ll X/M`$。
主点前的因子 $`g\le2`$ 至多引起固定常数。于是 $`{\cal C}^{100}`$ 按第 2 节放宽过的参数、仅含 $`K^{-1}L^{3/2+j}h(D)h(E)h(F)`$ 的基权计，总量至多

```math
             O\left(X\sum_B\frac1B
                                  \langle{\cal U}_B(D,E)\rangle\right)
                           \ll X,
```

利用三项乘积不超过各自三次幂之和，以及 (8) 第一式的 $`h=1`$。这里不需要对根作任何主项假设。

对 (13) 使用赫尔德，按 $`99/100`$ 次幂的代价恢复 $`\mathcal C`$ 后即得 (4)，因为 $`1.05\cdot.99>1.02,\ 990\cdot.99>500`$。证明完毕。

**适用说明。** 这里不对包含同一无向边两个方向的整套 12 份标记声称 (4)。当把反向也开启时，(9) 的小批可能整除 $`D'`$ 而不再整除 $`F`$，固定 $`A`$ 以后就未必能按 (10) 恢复这笔 $`L`$ 费用。后续只用三种不同的单向定向，各自需要独立验证主点权的上下界。
