# 定理 H 的均方加强，外加数上限接近二次

沿用 [typical_external.md](typical_external.md) 全部记号。把其 (1) 的上界加强为

```math
 \boxed{\quad O\left(\frac X T\,\log X\,(\log\log X)^9\right)
                       +X^{1/2+o(1)} .\quad}                      \tag{1}
```

这个版本的意义在 $`T=Y/\sqrt X`$ 接近对数尺度时尤为明显。以下只重算该文第 3 节，其余步骤保持不变。下文任意固定的倍数常数不影响结论。

## 1. 分三段控制既约分母

仍记 $`D=\sqrt X,\ L=\log X,\ h\le D/L^2,\ M=|\mathcal T_h|\asymp hT`$。写

```math
 B(d,q)=\sum_{u\in(\mathbb Z/q)^\times}
       \left|N_{d,q}(u)-\frac{M\varphi(d)}{d\varphi(q)}\right|^2,
       \qquad q\mid d .
```

由定理 H 证明中的正交性和柯西，

```math
 \sum_{q}\sum_{j\bmod q}^* |E_q(j)|^2
       \ll \sum_{d\in\mathcal D_h}\frac1d\sum_{q\mid d} B(d,q).     \tag{2}
```

对每一个 $`q`$，同余计数时只需容斥 $`d`$ 中不整除 $`q`$ 的素数，它们均整除 $`d/q`$。因此有三个上界

```math
 B(d,q)\le q\tau(d/q)^2,\qquad
 B(d,q)\le 2M\tau(d/q),\qquad
 B(d,q)\le2M\quad(q\ge M).
```

最后一条使用 $`N_{d,q}(u)\le1`$ 和 $`M\varphi(d)/(d\varphi(q))\le M/q\le1`$。对 $`q\ge M`$ 用这条，(2) 的对应部分至多

```math
 \ll M\sum_{d\in\mathcal D_h}\tau(d)/d
          \ll (M/h)\tau(h)L .
```

对 $`q<M/L^8`$ 用第一条，得到至多

```math
 \ll (M/L^8)\sum_{d\in\mathcal D_h}\tau(d)^3/d
 \ll (M/h)\tau(h)^3 /L .
```

这里用 $`\tau(n)^3\le\tau_8(n)`$，按 $`d=hv,\ v\asymp D/h`$ 计调和质量。若分母范围为空直接略过。

其余 $`M/L^8\le q<M`$ 分成 $`O(1+\log L)`$ 个倍长块，最下块必要时从 $`q=1`$ 开始。对 $`R\le q<2R`$，写 $`g=(h,q)`$，原分母必为 $`d=qh w/g`$。于是

```math
 \sum_{\substack{d\in\mathcal D_h\\q\mid d}}\frac{\tau(d/q)}d
 \le \frac{g\,\tau(h)}{qh}
          \sum_{w\asymp Dg/(qh)}\frac{\tau(w)}w
 \ll \frac{g\,\tau(h)}{qh} L.
```

当 $`Dg/(qh)`$ 小于常数时，若有项则这个量有固定正下界，故同样成立。又

```math
 \sum_{R\le q<2R}\frac{(h,q)}q
      \le\sum_{\ell\mid h}\ell\sum_{\substack{R\le q<2R\\\ell\mid q}}1/q
      \ll\tau(h).
```

后一界即使 $`\ell`$ 与 $`R`$ 同阶也成立。用 $`B(d,q)`$ 的第二条，得全部中段至多
$`O((M/h)\tau(h)^2 L\log L)`$。合并有

```math
           \sum_{q,j}^* |E_q(j)|^2
                        \ll T\tau(h)^3 L\log L.                  \tag{3}
```

## 2. 用三角权去掉间距估计中的对数

置 $`K=\lceil4 X/h\rceil`$，$`a`$ 为 $`3X/(2h)`$ 的最近整数。权 $`w_n=(1-|n-a|/K)_+`$ 在原 $`n`$ 区间上至少 $`1/2`$。对任何频率差 $`\alpha`$，

```math
 \left|\sum_{n\in\mathbb Z} w_n e(n\alpha)\right|
    =K^{-1}\left|\sum_{v=0}^{K-1}e(v\alpha)\right|^2
    \le\min\{K,1/(4K\|\alpha\|^2)\}.
```

频率间距 $`\gg h/X\gg1/K`$。按圆周距离排序，非对角行和现为 $`O(K\sum_{j\ge1}j^{-2})=O(K)`$。在完整整数线上用上述非负权放大原区间上平方和，展开并用 (3)，得到

```math
 \sum_{n\in[X/h,2X/h]}|R_h(n)-R_h^0(n)|^2
              \ll (X/h) T\tau(h)^3 L\log L .
```

这是对定理 H 的 (4) 的替代。切比雪夫以后对光滑的 $`h`$ 求和，按

```math
 \sum_{h:\ P^+(h)\le L}\frac{\tau(h)^3}{h}
       \le\prod_{p\le L}(1-1/p)^{-8}\ll(\log L)^8
```

支付。由此得到新的主误差 $`(X/T)L(\log L)^9`$。左成员冲突的 $`O(DL\log L)`$ 仍由 $`D\le X/T`$ 吸收，故 (1) 成立。

## 3. 两个应用

1. 对任一固定 $`1<\lambda<2`$，定理 H 推论的例外集可缩为

```math
              O_\lambda\big(N^{3\lambda/2-1}\log N(\log\log N)^9\big).
```

修改预算仍有 $`c_* N^{1-\lambda/2}`$。第一部分解析估计只需初等方法，匹配结论保持 09 的全部输入。
2. 令 $`M_N`$ 为任意一列整数，满足

```math
  2N<M_N\le N^2,\qquad
  \frac{N/\sqrt{M_N}}{\log N(\log\log N)^9}\longrightarrow\infty .
```

在 $`(2N,M_N]`$ 删去至多

```math
  O\left(\frac{M_N^{3/2}}{N}\log N(\log\log N)^9\right)
                        +M_N^{1/2+o(1)}=o(M_N)
```

个可能的外加数，其余全部外加数均有 $`\gg N/\sqrt{M_N}`$ 个两两不交的搭档对在 $`[N]`$ 内。证明为按二分尺度应用 (1)，第一项按几何级数求和，第二项的 $`o(1)`$ 在全部尺度上一致。若另有 $`M_N\ge N^{1+\delta}`$ 对某固定 $`\delta>0`$，则临界修改预算 $`c_*N/\sqrt{M_N}`$ 仍在 09 的某个固定根号以下指数内。于是同一份解的 $`kN^{o(1)}`$ 局部修改保证与计数推论一同成立。例如可取 $`M_N=\lfloor N^2/(\log N)^{2+\epsilon}\rfloor`$ 及任意固定 $`\epsilon>0`$。

**有限回归。** [check_external.py](check_external.py) 在三个合数分母族上逐项比较直接计数与合并的既约频率，检查了公共因子间距；又在八组规模下检查 458,372 个候选，最后两组特意取 $`d=3\cdot61,\ d'=3\cdot67,\ t=67,\ t'=61`$ 以产生重合。两组分别出现 10 与 6 次不同解共用同一左成员，均满足定理 H 证明中的同余及最小公倍数限制。这一检查不用于替代均方渐近界。
