# 专题目录

[中文首页](README.md) · [English](README.en.md) · [复核入口](REVIEW.md) · [脚本清单](verify.py)

按证明中的作用编排。先读[充分大情形](THEOREM.md)可直接定位最短论证。研究过程中得到的独立下界、可选证明、受限模型与方法边界分别保留，均以各篇开头列明的前提为准。部分早期文稿仅说明该篇本身能达到的范围。目录名 referee 指内部审读资料。

## 显式起点

- [证明导读与精确界](effective/README.md) · [第 85 篇](effective/85_threshold.md)
- [前置引理、内部审读与脚本目录](effective/INDEX.md)
- [17 项复算入口](effective/verify.py) · [逐项输出](effective/CHECKS.txt)

## 主证明与加强结论

- [充分大时的完整分组与计数](THEOREM.md)
- [01　同时交换任意指定的端点](01_routing.md)
- [03　任意位置增删的容量上界](03_capacity.md)
- [04　短约数配权的刚性](04_rigidity.md)
- [07　六个素数的三种重组与稀疏集上的扩张](07_three_choices.md)
- [08　从分散误差到任意误差的统一配平](08_uniform_balance.md)
- [09　完整分组、分法数与可以局部修改的同一份解](09_partition.md)
- [同一份分法同时按实际修改量收费](referee/local_repair.md)
- [从有限步平均到乘积加一为平方的三元分组](METHODS.md)

## 预印本估计的调用与复核

- [大素数的替换与整端的任意有界测试](analytic/replacement.md)
- [第二个因子无支撑限制时的行列式小弧替换](analytic/unrestricted_minor.md)
- [行列式矩的根平均、投影与辅助表核查](absorb/root_review.md)
- [带记忆的行列式算子逐步核查](bulk/operator_review.md)
- [带标记行列式长矩的组合复证](tensor/moment_review.md)
- [固定移位的完整主弧核查](bulk/shift_review.md)
- [主弧的独立核对与两条替代证明](absorb/major_review.md)
- [复核记录与反例尝试](analytic/audit.md)
- [对近满覆盖中替换引理与三个边缘的核对](tensor/coverage_audit.md)

## 覆盖、频率和对偶

- [乘积加一为平方的三元组可以渐近覆盖整个区间](analytic/near-perfect.md)
- [一整两拆三元组的主覆盖](bulk/bulk.md)
- [双大素数族的局部权和两个拆端的次数](bulk/double_large.md)
- [双大素数族的整端度数](analytic/large_center.md)
- [双大素数族两个拆端的任意测试与小集估计](bulk/double_large_pair.md)
- [单大素数族及双小素数族的拆端小集估计](bulk/split_pair.md)
- [中间指数的拆端与整端之间的小集估计](bulk/middle_center.md)
- [粗糙数替换后整端的频率估计](bulk/rough-transfer.md)
- [一整两拆参数的局部配平](tensor/r1local.md)
- [从奇数传播到所有剩余类](tensor/parity_propagation.md)
- [有界对偶检验的短证](tensor/bounded_dual.md)
- [弱极限上的对偶消失定理](tensor/unbounded_dual.md)
- [一致可积的单向对偶检验](analytic/ui_dual.md)
- [恰有一名成员整除一侧的加强版，大区间的带余量配平](tensor/r1_balance.md)
- [两个小素数标记的奇数族没有近似加性核](absorb/odd_kernel.md)
- [双小素数奇数族的弱极限版](absorb/odd_weak.md)
- [随机预留、稀疏抽边与近满分组的数量](analytic/reservoir.md)

## 稀疏集、预留与分层

- [六素数参数族的逐点下界和大端去集中](absorb/six_primes.md)
- [六素数构造和三种重组的合并审读](tensor/coverage7_audit.md)
- [平方根长度的初等倒数和估计](referee/triangle_inverse.md)
- [三角法的逐点对称权](referee/triangle_rows.md)
- [三角行里可同时控制的标签](referee/triangle_moments.md)
- [三角附加点的对数稀疏集估计](bulk/triangle_sparse.md)
- [原始行的附加点交数，直到对数负幂密度](referee/triangle_sparse.md)
- [从固定比例区间的分数匹配到完全覆盖、计数和任意位置的小改动](structural/01_halving.md)
- [跨区间的搭档引理](structural/partners.md)
- [标准半区间上的集中误差与有符号修正](structural/02_spread.md)
- [三个主点同时比较，排除幂次稀疏的单向对偶障碍](structural/03_triangles.md)
- [从任意标号到分散的搭档分布](absorb/mixing.md)
- [按首次可用尺度挑选端口，减小统一预留集](absorb/compact_reserve.md)

## 搭档量级、交换高度与修改范围

- [联合平均频率与素数，将搭档引理的比例指数降到 45/46](referee/frequency.md)
- [每个点的不交搭档数及允许外加大标号时的尖锐量级](analytic/link_order.md)
- [高位任意增删与全区间分数匹配](analytic/high_deletions.md)
- [几乎所有二次以下的外加数，临界数量的互不相交搭档](referee/typical_external.md)
- [定理 H 的均方加强，外加数上限接近二次](referee/external_variance.md)
- [把任意指定交换降为几乎所有端点对的平均问题](referee/average_to_all.md)
- [平衡升步及任意端点向短区间的转移](referee/balanced_lift.md)
- [低于二次高度时，原升步的全部公共数对](referee/lift_rigidity.md)
- [所有满足 xz+1 为平方的交换边都有一个共同容量门槛](referee/capacity.md)

## 因子阵、复核和计算

- [三元分组的真实因子阵，实位与任意小幂模数同时配平](tensor/factor_array.md)
- [两行各有一个素因子的精确分组](tensor/balanced.md)
- [对实位和同余因子阵稿的独立审读](referee/factor_review.md)
- [对同时交换稿的独立审读](referee/routing_review.md)
- [自审、反例和复核入口](referee/audit.md)
- [主证 07、08 及分层接口的独立审读](referee/final_review.md)
- [完整分组与统一局部修改的接口审读](tensor/partition_review.md)
- [复核说明](absorb/verification.md)
- [有限分组证书与独立复算](finite/README.md)
- [解析输入与复核范围](REVIEW.md)
