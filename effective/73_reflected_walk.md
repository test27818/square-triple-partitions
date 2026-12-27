# 73　一次反射构成的随机游走，一阶距离直接控制大标记端

[低段直接法](analytic/low_direct.md)的第 3 节在特征函数不为零的区间约去共同因子。这里给出带定量误差的做法。把整端按小素数的对数质量加权以后，它的价格律恰与原来小端的价格律相同，而小端本身的边缘几乎不动。利用这个回到同一分布的操作，可以直接估计中端的一阶绝对矩。每次反射所产生的误差只收一次费用。

## 1　概率引理

在实直线上取三种可积概率律 $`P,Q,R`$，设

```math
    P\ge\lambda R\quad\text{作为测度},\qquad 0<\lambda\le1.
```

写 $`\check P`$ 表示变号的律，星号表示独立卷积，$`d`$ 为一阶 Wasserstein 距离。若

```math
          d(\check Q,Q*R)\le A,\qquad
          d(\check Q,P*R)\le B,                                \tag{1}
```

则写 $`p=\int x\,dP,\ m=\int y\,dR`$，有

```math
             \boxed{\quad
       \int |y-m|\,dR(y)\le (25A+B)/\lambda,\qquad
              |m|\le 2|p|+2B+A .
                      \quad}                                   \tag{2}
```

这里不要求二阶矩。

**证明。** 令 $`D=R*\check R`$，即两个独立的 $`R`$ 样本之差。变号不改距离，同卷一个概率律不增加距离。因此反射两次给

```math
 d(\check Q,\check Q*D)\le
 d(\check Q,Q*R)+d(Q*R,\check Q*\check R*R)\le2A .
```

按三角不等式归纳，再由 (1) 的第二式在两端各换一次，

```math
           d(P*R,P*R*D^{*k})\le 2B+2kA .                       \tag{3}
```

这里的独立副本在三份价格边缘已经固定以后才引入，不在真实三元组上假设独立。

取函数 $`\varphi(x)=|x-2m|`$。增加独立的零均值噪声时，对任意固定起点，其期望不下降。写 $`P=\lambda R+(P-\lambda R)`$。因而 (3) 左边至少为

```math
  \lambda\big(
   E|Y_1+Y_2-2m+S_k|-E|Y_1+Y_2-2m|
             \big)\ge\lambda(E|S_k|-2L),
```

其中 $`Y_1,Y_2`$ 独立取自 $`R`$，$`L=E|Y_1-m|`$，且 $`S_k\sim D^{*k}`$ 独立于它们。最后一次对 $`Y_1,Y_2`$ 取条件均值。这一步保留了整端样本中确实来自大标记子分布的那份质量。

设 $`Z_i`$ 为独立的 $`D`$ 样本。由对称性，给它们的绝对值重新加上独立的均匀正负号 $`\epsilon_i`$，联合分布不变。给定整串符号后才对绝对值取条件均值，

```math
 E|S_k|\ge E|Z_1|\cdot E\left|\sum_{i=1}^k\epsilon_i\right|
         \ge L\cdot E\left|\sum_{i=1}^k\epsilon_i\right| .
```

取 $`k=25`$，直接按正号个数相加，

```math
          2^{-25}\sum_{j=0}^{25}\binom{25}j|2j-25|
            =25\binom{24}{12}/2^{24}>4.
```

所以 $`2\lambda L\le2B+50A`$。又令 $`q=\int x\,dQ`$，有
$`\lvert2q+m\rvert\le A,\ |p+q+m|\le B`$。后一式乘二减前一式，得到 (2)。

这里用到了两次完全不同的平均。由第一条近似卷积构造反射往返，确定一个与价格尺度无关的有限长度。之后固定正负号再对共同分布平均。若只比较第一步的绝对值增量，两个变量取独立均匀的 $`\pm1`$ 即可使加法之前、之后的绝对一阶矩同为一。

## 2　怎样从低段记录取得 (1)

在 $`I=(X/100,X]`$ 的奇层给实际价格 $`f`$，$`|f|\le1`$，记均匀概率为 $`M`$。令 $`U\subset(0,1/4)`$ 是保留的指数段，设

```math
 W_j(a)=\sum_{\substack{\ell\mid a,\ \ell\ {\rm prime}\\
                      \log_X\ell\in j/4+U}}\log_X\ell,
                   \qquad j=0,2 .
```

令 $`P`$ 为 $`M`$ 下的价格律，$`Q,R`$ 分别为 $`W_0/(MW_0), W_2/(MW_2)`$ 加权以后的价格律，假设分母均正。$`G=W_0/(MW_0)`$，$`D_0=1/(MW_0)`$，有 $`G\in[0,D_0]`$。因 $`W_2\le3/4`$，可用 $`\lambda=4MW_2/3`$。

取实际全奇低段的非负记录 $`\mathcal P`$，$`H,V,J`$ 为三名标签，按[二进分配](tensor/quantitative_dual.md)全奇格归一。写 $`M_2`$ 为 $`W_2/(MW_2)`$ 在标签上的概率。对任意模长不超过一的实函数，假设

```math
 \begin{split}
  &\left|\mathcal P[a(H)b(V)]-M(a)M_2(b)\right|\le\delta,\\
  &\left|\mathcal P[G_j(H)\psi(f(J))]-\int\psi\,dQ\right|
           \le\epsilon_j,\qquad G_1=1,\quad G_2=G,\\
  &\mathcal P|f(H)+f(V)+f(J)|\le\eta.
 \end{split}                                                    \tag{4}
```

这些都是有限盘的输入要求。第二行中带 $`G`$ 的估计须单独验证。无须 $`\mathcal P`$ 的总质量恰为一。

则 (1) 中可以用

```math
       A=\epsilon_2+D_0(\eta+3\delta),\qquad
       B=\epsilon_1+\eta+3\delta .                               \tag{5}
```

证明对实直线上每个 1-Lipschitz 测试 $`\varphi`$ 作差，归一为 $`\varphi(0)=0`$。$`\int\varphi\,d\check Q`$ 改用 $`\mathcal P[G_j(H)\varphi(-f(J))]`$ 时误差至多 $`\epsilon_j`$。再改为 $`\varphi(f(H)+f(V))`$，误差至多 $`\|G_j\|_\infty\eta`$。最后对 $`-1\le x,y\le1`$ 写

```math
 \varphi(x+y)=\varphi(x)+\int_{-1}^1
        \big(\mathbf1_{\{y>r\}}-\mathbf1_{\{0>r\}}\big)
                                      \varphi'(x+r)\,dr .
```

导数可取任意有界可测的几乎处处版本。右边的第一项和每个被积项都能拆成两个模长不超过一的测试相乘。用 (4) 第一行，一共支付 $`3\|G_j\|_\infty\delta`$。独立乘积中整端的律恰为 $`P`$ 或 $`Q`$，所以得到 (5)。在实直线上取这些测试的上确界等于一阶距离，亦可将上尾差的符号积分作原函数直接达到此上界。因而整项没有价格网格的张数损失。

## 3　同时读整端短测试

令 $`Z`$ 是任意整端测试，$`|Z|\le1,\ M Z=0`$。若

```math
             |\mathcal P[Z(H)\psi(f(J))]|\le\epsilon_Z
                           \qquad(|\psi|\le1),
```

则 $`\left|M(Z f)\right|\le\epsilon_Z+\eta+2\delta`$，只需将边和乘 $`Z(H)`$，对另外两个位置分别用假设和 (4)。若把 $`f`$ 换成 $`f_+`$，有

```math
 \left|M(Z f_+)\right|\le \epsilon_Z+\eta+2\delta+
           (25A+B)/\lambda+2|p|+2B+A .
```

确实 $`f(H)_+`$ 与 $`(-f(J))_+`$ 之差的绝对值至多为边和的绝对值加 $`|f(V)|`$。后者在 $`\mathcal P`$ 上的平均至多为 $`\int|y|\,dR+\delta`$。用 (2) 即可。

此处替代的是[低段直接法 §3](analytic/low_direct.md)由特征函数取等推出大标记端零律的一步。它可以给有限输入付一次方误差，并不自动代替该稿 §4 的实际中端投影。尤其 $`W_2`$ 只数一枚位于 $`1/2+U`$ 的素因子，不能由 $`V`$ 的小均值直接断言所有非巨素标签都有同样的界。
