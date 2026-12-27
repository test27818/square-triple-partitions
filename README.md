# 乘积加一为完全平方数的三元分组

**Partitions into Triples Whose Product Plus One Is a Perfect Square**

[English overview](README.en.md) · [显式上界](effective/README.md) · [主定理](THEOREM.md) · [完整分组与局部修复](09_partition.md) · [方法来源](METHODS.md) · [复核材料](REVIEW.md) · [有限证书](finite/README.md) · [v1.0.0](https://github.com/test27818/square-triple-partitions/releases/tag/v1.0.0)

给定 $`n\ge2`$，能否把 $`1,2,\ldots,3n`$ 全部分成 $`n`$ 组，每组三个不同的数 $`a,b,c`$，使 $`abc+1`$ 是完全平方数？

例如 $`n=2`$ 时可取 $`\{1,3,5\}`$ 和 $`\{2,4,6\}`$。两个乘积加一分别是 $`16`$ 和 $`49`$。而 $`n=1`$ 时唯一候选只得到 $`7`$。

## 目前做到哪一步

| 问题 | 本版结果 | 依据 |
| --- | --- | --- |
| 大整数段 | 在列明的解析输入下，$`\log\log n\ge101`$ 足以保证完整分组 | [精确起点与证明](effective/85_threshold.md) |
| v1.0.0 证书 | 从 2 到 50,000 逐例有证书，共 49,999 份完整分组 | [独立验算器与压缩文件](finite/README.md) |
| 所有 $`n\ge2`$ | **仍未解决**。显式起点与有限验证之间仍有缺口 | [证明范围](effective/README.md) |

令 $`X_*=\lceil\exp(\exp 100)\rceil`$。目前的研究稿给出更精确的充分起点

```math
n_*=\left\lceil\frac{(101X_*)^{8/3}}3\right\rceil,\qquad \log\log n_*<100.981.
```

每个整数 $`n\ge n_*`$ 都满足存在性结论。若有例外，最后一个例外至多为 $`n_*-1`$。[显式上界导读](effective/README.md)列出长矩、双边缩放、稀疏集检验和整数分层之间的依赖，附[两套参数的独立复算](effective/referee/review8485.md)。下文的计数与修复另有各自的适用条件。

记 $`N=3n`$，$`M(N)`$ 为最多可选出的不交合法组数，$`\mathcal N([N])`$ 为完整分组数，组内和组间均不计次序。研究稿得到

```math
M(3n)=n\quad(n\ \text{充分大}),\qquad
\log\mathcal N([N])=\left(\frac16+o(1)\right)N\log N .
```

**改动后能否沿用旧解？** 固定 $`0<\theta<1/2`$。先选定一份具有修复性质的完整分组，再在 $`[2N]`$ 内任意增删标签，也可指定互不相交的合法组。以 $`k`$ 记增删数加上指定组所含的标签数。若 $`k\le C N^\theta`$ 且新集合大小被 3 整除，[局部修复稿](referee/local_repair.md)给出只撤销 $`k N^{o(1)}`$ 个原组的上界。这里针对同一初始解的任意一次改动，不保证换出的新解仍可无限递推。

## 怎样读证明

[第 85 篇](effective/85_threshold.md)给出上述显式界。[分篇目录](effective/INDEX.md)可按主题查看推导与审读记录。若只想了解充分大时的存在性与计数，可按下面的顺序阅读早期定性证明。

1. **先看最后一步。** [统一配平](08_uniform_balance.md)让每个点的目标度数都可在一个区间内变化。[分层覆盖](structural/01_halving.md)利用这份余量逐层转成不交的整数分组，[交换路径](01_routing.md)接纳最后的余数。
2. **再查配平的来源。** [近满覆盖](analytic/near-perfect.md)给出平均度估计。[弱极限检验](tensor/unbounded_dual.md)排除分散的对偶障碍。[六素数的三种重组](07_three_choices.md)和[对称三角形](referee/triangle_rows.md)分别控制两个密度范围的集中误差。
3. **最后核对关键输入。** [复核索引](REVIEW.md)列出外部预印本的具体估计、独立重推、修订和复算脚本。[专题目录](INDEX.md)另列同余及实位模型、容量上下界和加强版。

[从有限步平均到三元分组](METHODS.md)单独讨论 $`(1,6,21)/28`$ 的条件耦合与后缀预算，及上帝之数研究中实位、局部算术、张量积和原位构造在本题中的运用。文章列有四项 Zenodo 版本引用，并区分方法来源和证明依赖。

## 重复验证

使用 Python 3.10 或以上版本，无需第三方包。第一条命令运行显式上界的 [17 项检查](effective/CHECKS.txt)，第二条运行早期证明的 20 项回归检查。第三条还需要把 [v1.0.0](https://github.com/test27818/square-triple-partitions/releases/tag/v1.0.0) 的三个压缩附件放入 assets 目录。

~~~sh
python -B effective/verify.py
python -B verify.py
python -B verify.py --certificates assets
~~~

有限脚本检查参数、恒等式、局部核、反例和证书。渐近结果以[解析输入](REVIEW.md)成立为前提。文稿采用 AI 辅助研究和内部交叉复核，尚未经过外部同行评审或形式化证明验证。v1.0.0 保留早期研究稿及其证书。新增的显式上界收录在主分支。
