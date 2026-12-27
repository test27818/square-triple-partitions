# 一个凸距离消去中段常数

这是[两次反射](reflection_dual.md)的短版。反射 $`z\mapsto-a-z`$ 交换 $`a`$ 和 $`-2a`$，因此保持到闭区间 $`[-2a,a]`$ 的距离。用这个距离同时检测上尾和下尾，可去掉子测度截取及第三份中段概率。

## 1　只要两个普通宽段概率

沿用两次反射稿 §1 的全部输入，取该稿 §6 已核的 $`\Delta\le\Gamma/50`$。从[一阶对偶稿](linear_dual.md)只用到 §2 及普通宽段的 $`R_D`$，不使用窄段检验。取

```math
 {\cal B}=\{x:\exists\text{ 素因子 }p,\ 
                                .25001\le\log_Xp\le.49999\}.
```

要求 $`M({\cal B}),M_0({\cal B})\ge.45`$，两次反射稿 §2 的两阶容斥即够。则

```math
                     \boxed{M|F|\le25000\Gamma+400r.}           \tag{D1}
```

若有相同的二进正格，按[凸函数传播](../referee/weighted_fourth.md) §4，

```math
              \max_u M_u |F|\le29(25000\Gamma+400r)+250\Delta.
                                                                  \tag{D2}
```

## 2　距离的三个均值

同时变号后设 $`a=M_1F\ge0`$。定义

```math
      f(z)=\max\{0,z-a,-2a-z\},\qquad
            T=M f(F),\quad T_j=M_j f(F),\quad I={\bf1}_{\cal B}.
```

$`f`$ 是凸的 1-Lipschitz 函数，$`f(-a-z)=f(z)`$，在 $`[-1,1]`$ 内介于零与一。$`M_1|F-a|\le180\Gamma`$ 给

```math
 \begin{split}
 T_1&\le180\Gamma,\qquad M(I|F-a|)\le180\Gamma,\\
                    M_0(I|F-a|)&\le543\Gamma .                  \tag{D3}
 \end{split}
```

确实在 $`\cal B`$ 内 $`Z_1\ge.25001>M Z_1`$，且 $`Z_0\le1-Z_1<.75`$，$`M Z_0\ge.249`$。

在 $`\mathcal S`$ 中，$`F(J)`$ 到 $`-a-F(c)`$ 的距离至多 $`|s|+|F(V)-a|`$，故

```math
       T_0\le M(R_D f(F))+184\Gamma\le1.36T+184\Gamma .
```

这里 $`T_0`$ 仅指第零标记段的均值。误差为 $`\Gamma/4+2\Gamma+180\Gamma+2\cdot\Gamma/4+\Gamma`$。在 $`\mathcal P'`$ 中同理用 $`F(V)`$ 到 $`-a-F(c)`$ 的距离，得到 $`T_3\le T+181\Gamma`$。由 $`0\le1-\sum_j Z_j`$，其平均至多 $`8r+4\delta`$，各 $`M Z_j\le.25`$，所以 $`4T\le\sum T_j+32r+16\delta`$。由此

```math
                  T_2\ge1.64T-546\Gamma-32r .                   \tag{D4}
```

## 3　一般位置用切线，中段用已知常数

取 $`d(z)`$ 为 $`f`$ 的任一次梯度，例如在区间内取零，左右分别取 $`-1,1`$。在 $`\mathcal P`$ 中写 $`z=F(c),y=F(V)`$。逐点有

```math
 \begin{split}
     f(z+y-a)\ge f(z)+I(c) f(y)-2I(c)|z-a|\\
                    {}+(1-I(c))d(z)(y-a).                       \tag{D5}
 \end{split}
```

$`I(c)=0`$ 是凸函数支撑线。$`I(c)=1`$ 时用 $`f(z+y-a)\ge f(y)-|z-a|`$ 和 $`f(z)\le |z-a|`$。每项是单端或两个真实标签的分离测试。

由反射不变性，左边与 $`f(F(J))`$ 相差至多 $`|s|`$。又
$`|M_2F-a|\le |a_2+a_0|+|a_0+a|\le3\Gamma`$。取 $`\mathcal P`$ 平均及双线性检验，得

```math
                  T_0\ge T+.45 T_2-364\Gamma .
```

实际误差至多 $`360\Gamma+3\Gamma+3\delta+\Delta+6\Delta/32`$。与 (D4) 合并即

```math
           .378T\le793.7\Gamma+14.4r,\qquad
                         T\le2100\Gamma+39r .                    \tag{D6}
```

关键余量为 $`.45\cdot1.64-(1.36-1)=.378`$。这里只用 $`\mathcal P`$ 的分离测试，未由弱的双线性估计假设任意非线性函数的乘积分布。

最后 $`F+2a\ge3a I-I|F-a|-f(F)`$。在 $`M_0`$ 中平均，用 $`a_0+a\le2\Gamma`$，得

```math
       1.35a-543\Gamma-T_0\le a+2\Gamma,\qquad
       .35a\le729\Gamma+1.36T .
```

于是

```math
       M|F|\le2M F_++4\Delta\le 2a+2T+4\Delta
                                 \le25000\Gamma+400r .
```

这证得 (D1)。没有用到三名成员同时落在特定素数带的记录。

## 4　只验对偶和截断时的参数例

按[子集平均](sparse_clipping.md) §1 用 $`A=3000,\ \beta=.49,\ \rho=200/49,\ q=1/1470`$。因 $`\sum f\ge-\lambda_0 X,\ \sum |f|=X`$，有 $`\sum f_-\le(1+\lambda_0)X/2`$。故原来的超水平集上限还可减半。将该文的截断起始值（本节记 $`T_{\rm start}`$）改为

```math
 T_{\rm start}=3.41\cdot10^{15},\qquad
 T_{\rm end}=\rho^4 T_{\rm start},\qquad
                  \varepsilon=1/(4 T_{\rm end}) .
```

因为 $`(1+e^{-200})/(2\beta T_{\rm start})<3000(10^{-19}-10^{-24})`$，原稿 §1 的平均合法。取

```math
   H=R=D=\lceil e^{78}\rceil,\quad
   \Gamma=\varepsilon/450000,\quad r=\varepsilon/10^6,\quad
   \eta=10^4/H,\quad\Delta=4096\eta,
```

其余 $`b,\xi,\delta`$ 和余尾参数按子集平均稿 (C4)，令 $`\delta=H^{-2}`$。保留该稿的实际稀疏前提、$`Y`$ 不等式、主族、双小素和普通宽段误差。第 46 篇的大周期比较只需 $`\log\log X\ge300`$，按子集平均稿 §3 将 $`H=\lceil e^{80}\rceil`$ 换成这里的数值，完整核上界仍小于 $`320`$。

具体地 $`\Delta/\Gamma<.00931`$，$`\min(\xi,r,\eta)>H^{-1}`$，$`224D\delta<\Gamma`$，$`2(3+\log D)/D<b`$。于是 (C7) 的费用小于 $`.501\Gamma`$，(D2) 小于 $`1.623\varepsilon`$。余尾 (C5) 在 $`T_{\rm end}`$ 的右侧小于 $`.175\eta T_{\rm end}`$，故 $`F=g_{T_{\rm end}}/(2T_{\rm end})`$ 仍将产生与 (D2) 矛盾的 $`>1.98\varepsilon`$ 绝对均值。上述有限系数可由有理数检查（另稿 `tensor/verify_interval.py`）复算。和子集平均稿相同，这里的数值只验证假设成立时的对偶和截断，并不单独给出原题的充分起点。
