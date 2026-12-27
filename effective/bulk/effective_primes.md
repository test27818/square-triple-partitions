# 不用非有效常数的素数与粗糙数估计

本稿给出 [主弧核查](../../bulk/shift_review.md) 所需频率范围内的另一份证明，保留可能的例外实零。以下各个门槛是局部输入的充分条件，并非三元分组原题的最终起点。全部对数取自然对数。

## 1　可直接代入的界

给定 $`0<\delta\le 1/2,\ A,B\ge1`$，写

```math
 L=\log x,\quad Q=L^B,\quad
 D_*=10^5(A+B+30)/\delta,\quad
 \boxed{\ L\ge L_{\rm p}:=D_*^3(\log D_*)^4\ }.                    \tag{1}
```

对 $`x^\delta\le M\le x^2`$ 及任意实区间 $`I\subset[M,2M]`$，对全部模数 $`d\le Q`$ 的狄利克雷特征 $`\chi`$ 和 $`|t|\le x^4`$，同时成立

```math
 \left|\sum_{p\in I\ {\rm prime}}(\log p)\chi(p)p^{it}
  -\int_I u^{it}
          \left(\mathbf1_{\chi\ {\rm principal}}
                    -\epsilon_\chi u^{\beta-1}\right)du
       \right|\le M L^{-A}.                                      \tag{2}
```

全族或没有例外，此时 $`\epsilon_\chi=0`$，或仅有同一个实本原特征 $`\chi_*`$ 诱导的那些 $`\chi`$ 取 $`\epsilon_\chi=1`$，其余取零。例外本原导子 $`r`$ 和实零点 $`\beta`$ 满足

```math
                    L<r\le Q,\qquad 1-4\omega\le\beta<1,\qquad
       \omega=\frac{1}{400(7L)^{2/3}(\log(7L))^{1/3}} .            \tag{3}
```

特别地，在 $`d\le L`$ 上没有修正项。若 $`L^{A+2}\le |t|\le x^4`$，不论例外存在与否，(2) 左侧的素数和本身至多 $`2 M L^{-A}`$，因为两个可能的积分项不同时出现，且各自的模至多 $`4M/|t|`$。分部求和可得未带 $`\log p`$ 的和至多 $`4M L^{-A}/\log M`$，带 $`1/p`$ 的素数和至多 $`4L^{-A}/\log M`$。

对 $`(a,d)=1`$，用特征正交性得到

```math
 \left|\sum_{\substack{p\in I,\ p\ {\rm prime}\\p\equiv a\bmod d}}
                  (\log p)p^{it}
    -\frac1{\varphi(d)}\int_I u^{it}
          (1-\mathbf1_{r\mid d}\chi_*(a)u^{\beta-1})\,du\right|
                           \le M L^{-A}.                            \tag{4}
```

没有例外时，以后涉及 $`\chi_*`$ 的项一律取零。注意 (4) 中的误差为绝对误差，要在全部剩余类上求和时应另付因子 $`d`$。

## 2　显式零点区域和唯一性

本节用已发表或已给出具体常数的零点界。列出来源与实际使用的削弱值。

* [Khale，定理 1.1 式 (1.2)](https://arxiv.org/pdf/2210.06457#page=1) 对模数 $`d\ge3,\ |v|\ge10`$ 给出零点排除宽度

```math
 \left(10.5\log d+61.5(\log|v|)^{2/3}
                               (\log\log|v|)^{1/3}\right)^{-1}.
```

  不使用该文只在未明示的大高度起点后成立的第二组常数。
* [McCurley 的积函数零点界，见 Bordignon 定理 1.1](https://arxiv.org/pdf/1809.05226#page=1) 允许在宽度 $`1/(10\log\max(d,d|v|,10))`$ 内至多有一个例外零点，必为非主实特征的简单实零点。这里将原文分母常数向上放到 10。模数 1、2 的主特征在此右半带内与模 3 主特征有相同零点。
* [Bordignon，定理 1.3 及前文的小导子排除](https://arxiv.org/pdf/1809.05226#page=2) 对上述例外实零给出的界蕴含
$`1-\beta\ge 1/(\sqrt r\log^2 r)`$。
我们只用这一削弱值，不使用 Siegel 的任意小幂定理。

记 $`W=(7L)^{2/3}(\log(7L))^{1/3}`$。由 (1)，

```math
 L>e^{50},\qquad
 \delta L^{1/3}\ge10^4(A+B+30)(\log(7L))^{4/3},
 \qquad B\log L\le L^{2/3}.                                       \tag{5}
```

例如在端点有 $`\log(7L)\le 5\log D_*`$，$`10^5>10^4\cdot5^{4/3}`$，且各所需比值在端点后递增。于是对 $`|v|\le 3x^6`$，$`\Re s\ge 1-4\omega`$ 的带中，高于 10 时 Khale 的分母小于 $`100 W`$，其余用 McCurley。

若有两枚不同的本原特征，各自有这样一个实零点，把它们都诱导到导子最小公倍数 $`d'\le Q^2`$。转到诱导特征只多有限个在 $`\Re s>0`$ 非零的欧拉因子。两枚本原特征诱导后仍不同，而
$`10\log(10Q^2)<100W`$，与 McCurley 对模 $`d'`$ 全体特征乘积的唯一性矛盾。若 $`r\le L`$，则

```math
        1-\beta\ge \frac1{\sqrt L(\log L)^2}>\frac1{100W}=4\omega
```

亦矛盾。故 (3) 成立。这说明无需找出可能的 $`r`$ 或数值求根，以下的误差界同时覆盖有和没有例外两种情形。

## 3　移线前把两个可能的极点都减掉

本节以 $`\mathscr L(s,\chi)`$ 表示狄利克雷 $`L`$ 函数，避免与 $`L=\log x`$ 混淆。置

```math
 E_\chi(s)=-\frac{\mathscr L'}{\mathscr L}(s,\chi)
         -\frac{\mathbf1_{\chi\ {\rm principal}}}{s-1}
         +\frac{\epsilon_\chi}{s-\beta}.
```

约去可去奇点后，它在

```math
        1-\omega\le\Re s\le 1+1/L,\qquad |\Im s|\le2x^6
```

内全纯，且

```math
                        |E_\chi(s)|\le 10^6 L^2 .                  \tag{6}
```

特别地，哪怕 $`\beta`$ 正好落在准备移动的竖线上，(6) 也不变。

以下证明常数。固定 $`v=\Im s,\ s_0=2+iv`$，用
$`F(s)=(s-1)^{\mathbf1_{\chi\ {\rm principal}}}\mathscr L(s,\chi)`$。
在半径 $`7/4`$ 的闭圆盘内，

```math
            |F(s)|\le100d(|v|+5)^2,\qquad |F(s_0)|\ge1/2 .
```

非主特征由部分和界 $`d`$ 及分部求和直接得到。主特征用
$`\zeta(s)=s/(s-1)-s\int_1^\infty\{u\}u^{-s-1}du`$，再乘模数处删去的欧拉因子，其绝对值之积至多 $`2^{\omega(d)}\le d`$，这里 $`\omega(d)`$ 只在此式表示不同素因子个数。中心下界用欧拉乘积和 $`\zeta(2)<2`$。于是 $`\log|F(s)/F(s_0)|\le25L`$。由 Jensen 公式，距中心不超过 $`3/2`$ 的零点计重至多 $`25 L/\log(7/6)<163L`$。

写 $`z=s-s_0`$，半径 $`R=3/2`$。对每个 $`|a|<R`$ 的零点 $`s_0+a`$，除以 Blaschke 因子
$`R(z-a)/(R^2-\overline a z)`$。所得函数在盘内无零，边界上模不变，中心的模只会增大。取其除以中心值后的解析对数，令零点处的常数项为零，实部上界 $`25L`$。对数的第 $`n\ge1`$ 个泰勒系数模至多 $`50L/R^n`$，这是对实部与其上界之差作圆周傅里叶积分得到的。故在 $`|z|\le1.2`$ 内对数导数的模至多 $`50LR/(R-1.2)^2`$。补回每个因子在 $`1/(z-a)`$ 以外的部分至多再花 $`1/(R-1.2)`$。因此

```math
 \left|\frac{F'}F(s)-\sum_{|\rho-s_0|<R}\frac1{s-\rho}\right|
                          \le 2000L.
```

扣掉例外后，每一剩余零点距所需 $`s`$ 至少 $`3\omega`$。若例外在圆盘外，另付至多 $`1/(R-1.2)`$。因 $`\omega^{-1}=400W\le2800L`$，上述各界相加得到 (6)。

## 4　有效带权素数定理的证明

记 $`I=(a,b]`$，其他开闭约定仅影响两个端点。令 $`h=L^{-A-10}`$，在对数坐标中以

```math
     f=\mathbf1_{(\log a,\log b]}*
       (h^{-1}\mathbf1_{[-h/2,h/2]})*
       (h^{-1}\mathbf1_{[-h/2,h/2]})
```

代替区间指示。其双边拉普拉斯变换

```math
       \mathcal F(s)=\int_{\mathbb R} f(v)e^{sv}\,dv
       =\frac{b^s-a^s}{s}
              \left(\frac{\sinh(sh/2)}{sh/2}\right)^2 .
```

在 $`1-\omega\le\sigma\le1+1/L`$ 内有

```math
            |\mathcal F(\sigma+iu)|
              \le 100M^\sigma\min(1,(h|u|)^{-2}).                \tag{7}
```

第一因子可直接按长度积分取绝对值，后两个因子用积分界与端点评价界的较小者。

在 $`\sigma_0=1+1/L`$ 上对绝对收敛的狄利克雷级数逐项反演，有

```math
 \sum_n \Lambda(n)\chi(n)n^{it} f(\log n)
      =\frac1{2\pi i}\int_{(\sigma_0)}
          \mathcal F(s)\left(-\frac{\mathscr L'}{\mathscr L}
                                      (s-it,\chi)\right)\,ds .
```

对减出的两个有理项单独反演。对 $`\lambda=1`$ 或 $`\beta`$，用
$`(s-\lambda-it)^{-1}=\int_0^\infty e^{-(s-\lambda-it)v}dv`$，得到精确主项
$`\int_0^\infty f(v)e^{(\lambda+it)v}dv`$。故余下只需控制 $`\mathcal F(s)E_\chi(s-it)`$ 的积分。

截断到高度 $`x^6`$，移到实部 $`1-\omega`$。因 $`|t|\le x^4`$，矩形内的 (6) 可用。截去的尾部在原直线上用
$`\sum_{n\ge2}(\log n)n^{-1-1/L}\le4L^2`$
及有理项至多 $`2L`$ 的界。结合 (6)、(7) 并用 $`M^{1/L}\le e^2`$，尾部、两条横边及左边合计，除以 $`M`$ 后不超过

```math
           10^{11}L^2\left(h^{-2}x^{-6}+h^{-1}M^{-\omega}\right).
                                                                    \tag{8}
```

例如左边的 (7) 去掉 $`100M^\sigma`$ 后积分至多 $`4/h`$，横边长度各小于一。恢复锐区间，端点附近至多 $`20Mh+4`$ 个整数，每个 $`\Lambda(n)\le3L`$，积分端点损失至多 $`20Mh`$。删掉高次素数幂的代价小于 $`40\sqrt M L^2`$，按幂次数逐个取整即得。故可在 (8) 上加

```math
                     100hL+100L^2 M^{-1/2}.                       \tag{9}
```

由 (5)，$`\delta L\omega\ge 6(A+B+30)\log L`$。所以 (8)、(9) 之和不超过 $`L^{-A}`$。这证明 (2)。

**直接降低门槛。** 若要按给定尺度优化，可用下列逐项检查代替 (1)。取 $`L\ge e^{20}`$，$`Q`$ 为实际最大模数，令

```math
 \begin{split}
 \omega^{-1}=4\max\{&10\log(10Q^2),\
      10.5\log(\max(3,Q))+61.5(7L)^{2/3}(\log(7L))^{1/3}\}.
 \end{split}
```

要求 $`\log Q\le L^{2/3}`$，$`4\omega<1/(\sqrt L\log^2 L)`$，$`h\le10^{-2}`$，$`\log M\le2L`$。在 (8)、(9) 中用实际的 $`M`$ 下界比较所需精度即可。这里的 $`\omega^{-1}`$ 仍小于 $`2800L`$。若误差不要求是对数负幂，$`h`$ 可自由调节。为给全部更大 $`L`$ 保证需另核单调性，(1) 已经完成这一步。

## 5　怎样替代主弧中的非有效项

取 $`Z=\exp(L^{0.24}),\ V(Z)=\prod_{p\le Z}(1-1/p)`$。记

```math
      \nu(n)=\frac{\mathbf1_{P^-(n)>Z}}{V(Z)},\qquad
      \nu^\sharp(n)=\nu(n)\big(1-\chi_*(n)n^{\beta-1}\big).
```

若无例外直接取 $`\nu^\sharp=\nu`$。总有 $`0\le\nu^\sharp\le2\nu`$。此修正只在论证内部使用，最后的合法组三元组和权重不需要知道 $`\chi_*`$。

**定量替换。** 对 $`0<\delta\le1/2,\ A,B\ge1`$，在 (1) 之外再要求

```math
                 L^{0.24}\ge (B+1)\log L.                        \tag{10}
```

例如可把 $`L_{\rm p}`$ 与
$`[10(B+1)\log(10(B+1))]^{25/6}`$
取大值。则同一范围内

```math
 \left|\sum_{n\in I}
        \big((\log n)\mathbf1_{n\ {\rm prime}}-\nu^\sharp(n)\big)
                              \chi(n)n^{it}\right|\le 2M L^{-A}.
                                                                    \tag{11}
```

因此对 H 的长系数 $`\mathbf1_{n\ {\rm prime}}-\nu^\sharp(n)/\log n`$，除以 $`M`$ 后的梅林多项式至多 $`4L^{-A}`$。再乘 $`n^{iv}`$ 时只需核对 $`|t+v|\le x^4`$。

### 5.1　低频与粗糙指示

令 $`P_0=A+B+30,\ j=2\lceil 50P_0\log L\rceil`$。取相邻两阶容斥，保留至 $`j`$ 个不同筛素数。由 (5)，

```math
     j L^{0.24}+2B\log L\le \delta L/4.
```

用 $`s=1+1/\log Z`$ 时 $`\zeta(s)\le1+\log Z`$ 得
$`\sum_{p\le Z}1/p\le e\log(1+\log Z)\le0.8\log L`$。又
$`\sum_{p}\sum_{v\ge2}1/(v p^v)\le1`$，故 $`V(Z)^{-1}\le L`$。每个容斥多项式的绝对系数倒数和也至多 $`L`$。

对任意模 $`d'\le L^{2B}`$ 且所有素因子至多 $`Z`$ 的特征 $`\chi'`$，任意子区间 $`I'\subset[M,2M]`$ 上有

```math
 \left|\sum_{n\in I'} \nu(n)\chi'(n)
            -\mathbf1_{\chi'\ {\rm principal}}|I'|\right|
                         \le M L^{-10P_0}.                        \tag{12}
```

对主特征，粗糙数都是单位，直接数整数。对非主特征，写 $`n=d''m`$ 后，每个容斥项用完整周期消去，余项至多 $`2d'`$。两种情况下的总误差除以 $`M`$ 不超过

```math
         4 L\left(\frac{(0.8\log L)^j}{j!}
                         +\frac{(1+d')Z^j}{M}\right)\le L^{-10P_0}.
```

这个上界同时控制容斥多项式乘 $`V(Z)^{-1}`$ 后与真实 $`\nu`$ 的绝对误差均值。用到 $`j!\ge(j/e)^j`$。

分别取 $`\chi'=\chi,\chi\chi_*`$。模数可取 $`d,\operatorname{lcm}(d,r)`$。其素因子均不超过 $`L^B\le Z`$。由本原性，$`\chi\chi_*`$ 为主特征当且仅当 $`\epsilon_\chi=1`$。在 $`|t|\le L^{A+10}`$ 时，两次分部求和的总费用至多 $`10(1+|t|)`$，因为各自乘子的模及总变差分别至多 1 和 $`2+2|t|`$。所以 $`\nu^\sharp`$ 的两项给出与 (2) 完全相同的两个积分，额外误差小于 $`M L^{-A}/2`$。

### 5.2　高频用显式整数和

使用 [Ford，Vinogradov's integral and bounds for the Riemann zeta function](https://doi.org/10.1112/S0024611502013655) 中的指数和界。对 $`2\le N\le T,\ 0<u\le1`$，以削弱的常数书写为

```math
    \max_{N<R\le2N}
       \left|\sum_{N<n\le R}(n+u)^{-iT}\right|
       \le 10 N\exp\left(-\frac{(\log N)^3}{134(\log T)^2}\right).
```

这一步只引用已有的显式整数和，不使用无常数的增长阶差分估计。

设 $`H\ge x^{\delta/2}`$，$`I''\subset[H-1,2H]`$，$`0<u\le1`$，$`1\le T\le x^4`$。有

```math
  H^{-1}\left|\sum_{n\in I''}(n+u)^{\pm iT}\right|
     \le 200\left(T^{-1}+\exp(-\delta^3 L/10^5)\right).           \tag{13}
```

若 $`T\ge H`$，取 $`N=\lfloor H\rfloor`$ 用两个前缀相减，另补至多五个端点，因 $`\log N\ge\delta L/3`$ 给出上界。若 $`T<H`$，相邻相位差 $`T\log(1+1/(n+u))`$ 单调且在 $`[T/(4H),2T/H]`$ 内。把指数写成相邻差除以 $`e^{iv}-1`$ 作望远镜，$`1/(e^{iv}-1)`$ 在这个区间的上确界及总变差之和小于 $`100H/T`$，得 (13)。

在 $`|t|> L^{A+10}`$ 时，将粗糙指示替换为上节的容斥多项式，按 $`n=d''m`$ 及 $`m\bmod d'`$ 的剩余类写成 (13)，尺度是 $`H=M/(d'd'')\ge x^{\delta/2}`$。乘 $`n^{\beta-1}`$ 只需再付两倍的分部求和因子。对所有类求和时 $`d'`$ 与尺度分母抵消，再用 $`V(Z)^{-1}\le L`$ 和绝对系数倒数和至多 $`L`$，故两个粗糙数多项式总和除以 $`M`$ 后至多

```math
             2L^{-10P_0}+1000 L^2
               \left(|t|^{-1}+\exp(-\delta^3 L/10^5)\right).
```

由 (1)，$`\delta^3 L\ge10^6 P_0\log L`$。将此式和 (2) 的积分上界 $`4/|t|`$ 相加，仍小于 $`L^{-A}`$。结合 (2) 得到 (11)。

**说明。** (12) 对所有粗糙数同时平均的版本可把 $`\nu`$ 换成 $`\nu^\sharp`$，但这时若测试恰好是 $`\chi_*`$，就必须保留第二个积分。只对无特征测试时，$`\nu^\sharp`$ 的区间均值仍是一，且 $`\nu^\sharp`$ 与

```math
    \frac{1-\chi_*(n)n^{\beta-1}}{V(Z)}
       \sum_{\substack{e\mid n,\ e\mid\prod_{p\le Z}p\\ \omega(e)\le j}}\mu(e)
```

的绝对误差均值至多 $`2L^{-10P_0}`$。在此式 $`\omega(e)`$ 表不同素因子个数。使用上式做高频估计时，特征投影会使模数再乘至多 $`r`$，须在分母界中计入。
