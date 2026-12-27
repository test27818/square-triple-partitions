# 解析输入与复核范围

本仓库给出研究稿中的论证。下列外部结果按所引版本使用。引用集中在论文证明中的估计，不能仅凭论文摘要或最终主定理推出本稿的结论。

## 显式上界的核查范围

[第 85 篇](effective/85_threshold.md)中的 $`\log\log n\ge101`$ 是在所列输入下的充分条件。[阅读指南](effective/README.md)给出具体起点和证明路线。下列内部审读按各自列出的前提展开。

| 环节 | 复核记录 |
| --- | --- |
| 核直线、矩形与长矩 | [直线矩形](effective/referee/line_cross.md) · [长矩](effective/tensor/line_81.md) |
| 两列成功率和双边缩放 | [第 82 篇审读](effective/referee/review82.md) |
| 高段真素数替换 | [第 83 篇逐项核查](effective/analytic/selected83_review.md) |
| 稀疏表和两高度矛盾 | [第 84、85 篇复算](effective/referee/review8485.md) |
| 最终区间及整数拼接 | [分层与预留再核](effective/structural/179_review85.md) |

在仓库根目录运行 `python -B effective/verify.py` 可重跑 [17 项有限检查](effective/CHECKS.txt)。脚本不验证上游定理。第 85 篇将记忆展开和边缘比较分开处理，具体调用见[对应分篇](effective/INDEX.md)。以下保留原定性证明的文献和审读说明。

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

## 如何复核长矩估计

v1.0.0 补入了下列专题复证。它们既核对原文中的中间推理，也记录了在本题中放宽条件所需的额外工作。表中使用 O 表示第 1 项，H 表示第 2 项。

| 对照位置 | 复核稿 | 有限检验 |
| --- | --- | --- |
| O §3.4–3.5、§4.9 | [根平均、投影及共享辅助表](absorb/root_review.md) | [根和剩余类](absorb/verify_roots.py) |
| O §4.4–4.7、H §4.1 | [记忆算子、行界和转移素数](bulk/operator_review.md) | [算子](bulk/operator_checks.py)和[路径](bulk/path_checks.py) |
| O 命题 4.1 | [重复访问、符号组合和闭路长矩](tensor/moment_review.md) | [组合检验](tensor/verify_moment.py) |
| O §5、H §4.1 | [固定移位的主弧核查](bulk/shift_review.md)、[主弧的两条替代推导](absorb/major_review.md) | [小弧交叉条件与相位](analytic/verify_minor.py) |
| 本题的标记抽取与筛权 | [解析核对](analytic/audit.md)和[近满覆盖复核](tensor/coverage_audit.md) | [约分及标记](analytic/verify.py)和[双大素整端](analytic/verify_large_center.py) |

**一处需要限定的表述。** O 第 24 页 (4.25) 后，在把某个新素数的原子质量提到算子外时，使用沿当前求和方向的行界。对同一个固定值的算子直接声称同样的反向列界，依据并不充分。[算子复核第 7 节](bulk/operator_review.md)和[长矩复核第 6 节](tensor/moment_review.md)解释了为何实际推导只需较弱的说法。当前核查未发现这一点会影响本题采用的估计。

## 三元分组本身的交叉检查

- [路径与重号](referee/routing_review.md)检查了同一端点被多次请求、圆周条件分布和删闭路的次序。
- [六素数合并审读](tensor/coverage7_audit.md)与[主证明审读](referee/final_review.md)核对了分格、投影、尾部质量和逐层恢复。
- [定理 9 的接口审读](tensor/partition_review.md)核对了统一预留集与外部匹配同时选定的条件。局部修改的新增论证见[按实际修改量计费](referee/local_repair.md)。
- [实位与同余模型的审读](referee/factor_review.md)发现库存量少乘一个 $`\mu(i)`$。本版[因子阵稿](tensor/factor_array.md)已将该项改为 $`Nr(i)\mu(i)`$。该模型单独不能推出行积之差恰为 2。
- [预装与局部核检验](absorb/verification.md)和[交换与容量的自审](referee/audit.md)提供其他路线的复算方法。

复核稿中的源文件指纹、行号和修订建议保留了审读时的版本信息。GitHub 版调整了公式定界符、交叉链接和少量勘误。定位时以节号和公式编号为准，指纹不能用作新版 Markdown 的文件摘要。压缩证书的精确摘要另见 [SHA256SUMS](finite/SHA256SUMS)。

## 复核边界

- 核对了调用处的支撑、本原性、移位符号、归一化和参数选择顺序。将第二个因子放宽到非单位剩余类，以及把因子权换成分段投影余项，都需要在原文的证明内部重新检查。
- 对六素数构造，先固定同一族权，再对不同的坏集检验。分格求和时保留六个素数各自的原始区间。在主弧分离处，连续变量与行列式 $`Bkn-Ars`$ 的顺序一致。
- 统一配平中，先用水平集控制可能逃向无穷的绝对质量，再在已经取得的弱极限上比较矩。不同层的余项通过逐点共度控制。
- 以上属于研究稿的内部复核。相关长矩步骤已分段重推。上述材料不构成对整篇外部预印本的完整认证或外部同行评审。本稿也未作形式化验证，显式上界以下仍可能有尚未排除的例外。

## 可复算的有限检查

在仓库根目录用 Python 3.10 或更高版本运行。第一条命令单独核对分层参数，第二条运行原有的 20 个不依赖附件的有限脚本。

~~~sh
python -B structural/audit.py
python -B verify.py
~~~

第一项用有理数核对分层的部分幂次关系，并枚举 $`X=200,201,202,203`$ 时半区间内的边。对应边数为 524、532、531、545，给定测试向量下正边和的边数分别为 0、0、0、2。这只检验特定参数和有限例子，不能代替渐近证明。

另见[逐项输出](checks/regression-output.txt)与[证书复算指南](finite/README.md)。普通问题的范围是 $`2\le n\le50\,000`$，双行素数加强版的分类只覆盖 $`1\le n\le1\,000`$。两套检验不能混用。
