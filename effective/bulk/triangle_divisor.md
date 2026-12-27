# 三角形附加点的稀疏阈值与根号尺度的分解数

这是 [原稀疏估计](../../bulk/triangle_sparse.md) 的加强。令 $`V=(X/100,X]`$，$`L=\log X,\ K=\sqrt X`$，仍取含

```math
                r d-s t=\pm2,\qquad r,s,dt\in V
```

的记录。给定全部参数与方向的合计权不超过 $`K^{-1}L^{o(1)}`$。这一点适用于 [逐点对称记录](../../referee/triangle_rows.md) 式 (3)，因为

```math
        \prod_{\substack{p\mid n\\p>2}}\frac{p-1}{p-2}
               \ll n/\varphi(n)\ll\log L\qquad (n\le X).
```

第一步分别与 $`p/(p-1)`$ 比较，额外乘积收敛，第二步对 $`p\le L`$ 用素数倒数和，其余至多 $`\log X/\log L`$ 枚。

**定理。** 固定 $`\delta>2\log2-1`$。若 $`S,T\subset V,\ |S|+|T|\le X L^{-\delta}`$，则对某个 $`c(\delta)>0`$，

```math
      \sum_{\text{记录}} \omega\,
                     \mathbf1_{r\in S,\ dt\in T}
           \ll (|S|+|T|)L^{-c(\delta)} .                          \tag{1}
```

同样适用于 $`s\in S`$。所以 [08 第 3 节](../../08_uniform_balance.md) 构造高尾余量时，可以取截断高度介于 $`L^{.41}`$ 和 $`L^{.45}`$ 之间。这里只涉及该稿第 2、3 节，无须其中的移位素数替换或长矩输入。

## 1　绝大多数参数对不会落在小集合

记录要求 $`d,t\asymp K`$。把两者的范围放宽到同一个固定倍长范围 $`cK\le d,t\le C K`$。设 $`\tau_K(n)`$ 为这个范围中正整数对 $`dt=n`$ 的个数。下面证明

```math
                \sum_{n\in T}\tau_K(n)
                         \ll X L^{-c_1},\qquad c_1=c_1(\delta)>0.
                                                                    \tag{2}
```

记 $`\Omega(n)`$ 为计重的素因子数。用两个初等平均界

```math
  \sum_{n\le Z}2^{-\Omega(n)}
       \ll \frac{Z}{\sqrt{\log(2Z)}},\qquad
  \sum_{n\le Z}z^{\Omega(n)}
       \ll_z Z(\log(2Z))^{z-1}\quad(1<z<2).                       \tag{3}
```

第一项只需把 $`p<Z^\eta`$ 处的整除权定为 $`1/2`$，忽略高次幂与更大素数，以 分块上筛（另稿 `bulk/farey_pentagon.md`） 第 3 节处理。理想乘积为 $`O_\eta((\log Z)^{-1/2})`$，取 $`\eta`$ 足够小使取整总误差 $`O(Z^{1/2})`$。第二项按正约数展开，素数幂 $`p^a`$ 的系数为 $`(z-1)z^{a-1}`$。用 $`Z/m`$ 控制倍数个数后得

```math
    Z\prod_{p\le Z}\left(1+\frac{z-1}{p-z}\right)
                         \ll_z Z(\log(2Z))^{z-1}.
```

取 $`\epsilon>0`$ 充分小，使 $`(2+\epsilon)\log2-1<\delta`$。由 (3)，满足 $`\Omega(dt)>(2+\epsilon)\log L`$ 的参数对数至多

```math
     O_z\left(X L^{2(z-1)-(2+\epsilon)\log z}\right).
```

取略大于 1 的固定 $`z`$，指数严格为负。

对其余数对，关键的加权二次矩为

```math
           \sum_{n\le C^2X}\tau_K(n)^2 2^{-\Omega(n)}
                               \ll X(\log L)/L.                   \tag{4}
```

给定 $`dt=d't'`$，写 $`d=ab,\ d'=ac,\ (b,c)=1,\ t=cu,\ t'=bu`$。这是取 $`a=(d,d')`$ 的唯一分解。若 $`b\asymp B`$，则 $`c\asymp B,\ a,u\asymp K/B`$。
忽略互素条件，由 $`2^{-\Omega}`$ 完全乘法性和 (3)，这一块至多

```math
                    \ll\frac{X}{\log(2+B)\log(2+K/B)} .
```

对 $`B=1,2,4,\ldots\ll K`$ 求和即得 (4)。在 $`\Omega(n)\le(2+\epsilon)\log L`$ 上按柯西，

```math
      \sum_{\substack{n\in T\\\Omega(n)\le(2+\epsilon)\log L}}\tau_K(n)
      \le\left(|T|L^{(2+\epsilon)\log2}
                \sum_n \tau_K(n)^2 2^{-\Omega(n)}\right)^{1/2}
                  \ll X L^{-c_1}.
```

减小 $`c_1`$ 以计入先前的大 $`\Omega`$ 数对，得到 (2)。

## 2　主点的同余类二次矩

令 $`\rho=(|S|+|T|)/X`$。当 $`\rho\le L^{-100}`$ 时，直接用原稿式 (1)。余下令 $`L^{-100}\le\rho\le L^{-\delta}`$。写 $`S_u(b)=\#\{r\in S:r\equiv b\bmod u\}`$。证明一致上界

```math
             \sum_{u\asymp K}\sum_{b\bmod u}S_u(b)^2
                              \le X^2 \rho^2 L^{o(1)} .           \tag{5}
```

以加法正交展开，频率 $`j/s`$ 的重复权 $`\sum_{u\asymp K,s\mid u}1/u\ll1/s`$。在 $`s>D=L^{110}`$ 时按倍长块应用 间距大筛（另稿 `bulk/lift_all.md`） 式 (8)，总贡献

```math
        \ll (X/D+K)|S|\ll X^2\rho^2 .
```

在 $`s\le D`$ 时补齐全部模 $`s`$ 的分子，用正交得到至多

```math
        O\left(D |S|+
                 \sum_{\substack{r,r'\in S\\r\ne r'}}
                      \sum_{s\le D,\ s\mid r-r'}1\right).
```

对任意固定正整数 $`j`$，

```math
  \sum_{n\le X}\left(\sum_{s\le D,\ s\mid n}1\right)^j
       \le X\prod_{p\le D}(1-1/p)^{-(2^j-1)}
       \ll_j X (\log D)^{2^j-1}.
```

事实上可把内和放大为只保留 $`p\le D`$ 的素因子部分的约数个数。局部权 $`(a+1)^j\le\binom{a+2^j-1}{2^j-1}`$，这由把 $`j`$ 个前缀的成员关系按 $`2^j`$ 种模式计数得到。扣除欧拉因子中的一份 $`(1-1/p)^{-1}`$，是因为乘积平均用的是各层权的逐次增量。固定 $`r`$，每种非零绝对差至多对应两个 $`r'`$。用赫尔德，总贡献至多

```math
             \ll_j X^2\rho^{2-1/j} (\log D)^{(2^j-1)/j}
                    +D |S| .
```

任取固定 $`j`$，$`(\log D)^{(2^j-1)/j}=L^{o(1)}`$。让 $`j`$ 任意大，用 $`\rho^{-1/j}\le L^{100/j}`$ 即为 (5)。

## 3　合并

如原稿，固定一对 $`d,t`$ 及符号后，令 $`g=(d,t)\mid2,\ u=t/g`$。主点 $`r`$ 落在模 $`u`$ 的一个类 $`b`$，并唯一确定 $`s`$。同一个 $`u,b`$ 只对应 $`O(1)`$ 对 $`d,t`$，因为 $`t=gu`$，而
$`b(d/g)\equiv\pm2/g\bmod u`$ 至多给两个模 $`u`$ 的类。于是 (2)、(5) 与柯西给 (1) 左边至多

```math
     K^{-1} L^{o(1)}
       (X L^{-c_1}\cdot X^2\rho^2)^{1/2}
          = X\rho L^{-c_1/2+o(1)} .
```

交换两个主点的角色可得同样估计。最后对实函数按高度积分，若两个函数的支撑合计不超过 $`X/L^\delta`$，对应的最小值和至多为 $`O(L^{-c(\delta)})`$ 乘两者的一范数之和。特别地，对 $`08`$ 的尾部 $`h_t=f-\min(t,\max(-2t,f))`$，$`\|f\|_1=X`$，当 $`t\ge L^{.41}`$ 时，两侧任一高度的正负支撑合计都符合 (1)。
