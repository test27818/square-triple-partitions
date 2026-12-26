# 解析输入与复核范围

本仓库给出研究稿中的论证。下列外部结果按所引版本使用。引用集中在论文证明中的估计，不能仅凭论文摘要或最终主定理推出本稿的结论。

## 外部文献

1. OpenAI, [The Poisson–Dirichlet law for prime predecessors](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/paper.pdf), 2026-09-24。重点为引理 2.2、2.3，第 3 节的行列式配对，命题 4.1 的小弧算子矩及第 5 节主弧分析。原文的 Type II 估计使用移位 $`-1`$。
2. Guangwei Hu、Guangshi Lü、Zhiwei Wang、Jie Wu，[On the higher-order Titchmarsh divisor problem](https://arxiv.org/pdf/2611.12756v1#page=11)，第 4.1 节引理 4.1 的证明。这里使用其固定非零移位的处理，特别是行列式条件、辅助表及主弧相位。本文用到 $`+2`$ 与 $`-2`$ 两种符号。
3. [Improved bounds for the binary Chowla conjecture](https://arxiv.org/pdf/2611.28392#page=23) 第 9 节用于对照第二个因子没有粗糙性限制时的本原性处理。本文所用支撑推广另有论证。

## 证明依赖

三元分组的起点是 $`abc=(m-1)(m+1)`$。取 $`Py=pqc+2`$，$`a=pP`$、$`b=qy`$，便有 $`abc+1=(Py-1)^2`$。

| 所需步骤 | 本仓库中的推导 |
| --- | --- |
| 从带标记的行列式估计到任意有界整端测试 | [替换引理](analytic/replacement.md)和[无支撑限制的小弧估计](analytic/unrestricted_minor.md) |
| 主族、双大素数族和双小素数族的边缘与相关估计 | [主族](analytic/near-perfect.md)、[两个拆端](bulk/double_large.md)、[整端](analytic/large_center.md)、[双小素数的模展开](tensor/bounded_dual.md)和[两端估计](absorb/odd_kernel.md) |
| 极限中的正负抵消 | [奇偶条件分布](tensor/parity_propagation.md)和[弱极限消失](tensor/unbounded_dual.md) |
| 两个稀疏范围 | [三种重组](07_three_choices.md)、[六素数供给](absorb/six_primes.md)、[辅助估计](absorb/mixing.md)、[三角权](referee/triangle_rows.md)、[倒数和](referee/triangle_inverse.md)和[交数](bulk/triangle_sparse.md) |
| 从分数配平到整数分组 | [统一配平](08_uniform_balance.md)、[同时交换](01_routing.md)、[跨层搭档](structural/partners.md)和[逐层覆盖](structural/01_halving.md) |

## 复核说明

- 核对了调用处的支撑、本原性、移位符号、归一化和参数选择顺序。将第二个因子放宽到非单位剩余类，以及把因子权换成分段投影余项，都需要在原文的证明内部重新检查。
- 对六素数构造，先固定同一族权，再对不同的坏集检验。分格求和时保留六个素数各自的原始区间。在主弧分离处，连续变量与行列式 $`Bkn-Ars`$ 的顺序一致。
- 统一配平中，先用水平集控制可能逃向无穷的绝对质量，再在已经取得的弱极限上比较矩。不同层的余项通过逐点共度控制。
- 以上属于研究稿的内部复核。本文未独立认证外部预印本的全部高阶矩证明，未作形式化验证，也未给出排除有限初段例外所需的有效起点。

## 可复算的有限检查

在仓库根目录用 Python 3 运行以下命令，无需第三方包。

~~~sh
python structural/audit.py
~~~

脚本用有理数核对分层的部分幂次关系，并枚举 $`X=200,201,202,203`$ 时半区间内的边。对应边数为 524、532、531、545，给定测试向量下正边和的边数分别为 0、0、0、2。这只检验特定参数和有限例子，不能代替渐近证明。
