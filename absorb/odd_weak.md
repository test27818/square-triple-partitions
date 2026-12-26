# 双小素数奇数族的弱极限版

用 [奇数族稿](odd_kernel.md) 的符号，实区间可为任一固定 $`0<c_0<c_1\le1`$ 的 $`(c_0,c_1]`$。记 $`\langle u\rangle=N^{-1}\sum_{v\in I_N}u(v)`$，只取奇数。以下允许有限测度。

**结论。** 设 $`F_N`$ 的单点经验测度弱收敛到 $`\mu`$，且 $`\int|t|\,d\mu(t)<\infty`$。若在双小素数全奇边测度 $`\mathcal E`$ 下，$`(F_N(A),F_N(B),F_N(C))`$ 的所有联合弱极限均支撑在 $`a+b+c=0`$，则 $`\mu`$ 支撑在 $`0`$。不要求原序列一阶矩一致可积。

仅需该稿一个固定素数窗口 $`\log_N k\in[\alpha,\gamma]=[.25001,.49999]`$。若已知的条件对 $`\log_N d`$ 在 $`(0,1/4)`$ 中的每个固定闭子区间成立，则取一个严格包含 $`[1/2-\gamma,1/2-\alpha]`$ 的窗口即可，因为 $`kd\asymp\sqrt N`$。若原边权另乘有统一正下界的实因子，则非负有界连续测试把支撑条件传给这里的子族。

## 1　截断高度无关的估计

固定 $`T<\infty`$，设 $`|g_N|\le T`$，记 $`D=\limsup_N \mathcal E(|g_N(A)+g_N(B)+g_N(C)|)`$。我们证明

```math
 \limsup_N\langle{\bf1}_S|g_N|\rangle\ll D,\qquad
 \limsup_N\langle\mathcal R|g_N|\rangle\ll D,\qquad
 \limsup_N\langle\min(1,|g_N|)\rangle\ll\sqrt D .
\tag{1}
```

常数与 $`T`$ 无关。$`S`$ 是含上述素因子的奇标签集，$`\mathcal R`$ 是奇数族稿式 (8) 的整端密度。

**一阶投影。** 在该稿第 4 节仍按 $`1/B`$ 加权取每个 $`(k,J,r)`$ 格的均值 $`h_{k,J,r}`$，改用 $`F(k,z)=v(B)-\overline v_{k,J,r}`$ 乘边和，其中 $`v(B)=\operatorname{sgn}(g_N(B)-h_{k,J,r})`$，横线是同样的加权均值。于是 $`|F|\le2`$，而每个格上

```math
 \sum_B F(k,z)g_N(B)/B=\sum_B |g_N(B)-h_{k,J,r}|/B .
```

整端及另一拆端的交叉项仍用该稿式 (4)、(5)，合计误差在取上极限后为 $`O(T\rho)+O_{\rho,T}(M^{-1/3})`$，其中 $`\rho`$ 为网格宽度，$`M`$ 为分母界。消去 $`k`$ 时用
$`|h_{k,J,r}-h_{J,r}|\le V^{-1}\sum_{k'}|h_{k,J,r}-h_{k',J,r}|/k'`$，
再对共同倍数用三角不等式。故给定 $`\epsilon>0`$，依 $`T,\epsilon`$ 先选小 $`\rho`$ 再选大 $`M`$，得到只看实网格和模 $`q`$ 奇数类的 $`|h_N|\le T`$，满足

```math
 \limsup_N \langle{\bf1}_S|g_N-h_N|\rangle\ll D+\epsilon .
\tag{2}
```

$`D`$ 的系数不依赖 $`T`$，因为乘边和的 $`F`$ 的界是 2。

**地方核的一阶估计。** 用该稿第 5 节的均匀概率 $`U`$、条件算子 $`P`$ 和可逆概率 $`\sigma`$。除 $`\sigma\ll U`$ 外，还有

```math
 P^2(b,\cdot)\ge c\,\sigma(\cdot),\qquad UP\ll\sigma.
\tag{3}
```

事实上奇素数的转移矩阵为 $`\left(\begin{smallmatrix}1-1/\ell&1/\ell\\1&0\end{smallmatrix}\right)`$，可逆概率为 $`(\ell,1)/(\ell+1)`$。两步后从任一类出发，相对可逆概率的密度至少 $`1-\ell^{-2}`$。均匀输入一步后的两个密度分别为 $`1+\ell^{-3}`$ 和 $`1-\ell^{-2}`$。实位置和 2 部分都是均匀平均，故可取 $`c=\prod_{\ell\ge3}(1-\ell^{-2})>0`$，乘积只取素数。

令 $`r=(I+P)h+Uh`$，这是地方边和给定 $`B`$ 后的条件均值。写 $`m=\sigma h,\ h_0=h-m`$。由 (3)，$`\|P^2h_0\|_{L^1(\sigma)}\le(1-c)\|h_0\|_{L^1(\sigma)}`$，因为 $`P^2-c\sigma`$ 非负且对 $`\sigma`$ 平均为 $`(1-c)\sigma`$。又 $`(I-P^2)h_0=(I-P)r`$，故

```math
 \|h_0\|_{L^1(\sigma)}\le2c^{-1}\|r\|_{L^1(\sigma)}\ll\|r\|_{L^1(U)}.
```

由 (3)，$`UPh=m+O(\|r\|_{L^1(U)})`$。联立 $`\sigma r=2m+Uh`$ 与 $`Ur=2Uh+UPh`$，得到 $`|m|+|Uh|\ll\|r\|_{L^1(U)}`$。最后由 $`h=r-Ph-Uh`$ 和 $`U|Ph|\le UP|h|\ll\sigma|h|`$ 可知

```math
 U|h|\ll U|r|\le\mathbb E_q |h_A+h_B+h_C|,
\tag{4}
```

常数统一于模数和实网格。

**传播。** 在该稿式 (12) 中取 $`\Phi=|h_A+h_B+h_C|/(3T)`$，$`T=0`$ 时平凡。用 (2)、两个拆端的逐点度上界、整端式 (8)、(9)，再用 (4)，得 $`\limsup_N U|h_N|\ll D+\epsilon`$。固定网格上实际计数比例趋于均匀比例，故由 (2) 再令 $`\epsilon\downarrow0`$ 得 (1) 第一项。对 $`\Gamma`$ 族能出现的每个 $`C`$，该稿第 6 节给出 $`A,B\in S`$ 的统一正权下界。由三角不等式，$`\limsup_N\langle{\bf1}_{\mathcal C_\Gamma}|g_N|\rangle\ll D`$。回到 $`\Gamma`$ 族，两拆端贡献均为 $`O(D)`$，整端贡献也为 $`O(D)`$，故由整端式 (8) 得 (1) 第二项。最后用
$`\langle\min(1,|g_N|)\rangle^2\le\langle\mathcal R |g_N|\rangle\langle1/\mathcal R\rangle`$
即可。

## 2　只对极限测度截断

三个边缘在任意弱极限中均受 $`C\mu`$ 支配。两个拆端用逐点度上界，整端用该稿式 (8)、(9) 测非负有界连续函数即可。对连续尾部截断的同一估计也保证联合测度紧。令 $`T_R(t)=\max(-R,\min(t,R))`$，$`R\ge1`$。在任意取上极限的子列上再取联合弱极限。因 $`R`$ 固定，截断后的边和绝对值是原三元值的有界连续函数。极限中 $`a+b+c=0`$，故对 $`g_N=T_R(F_N)`$ 有

```math
 D_R=\limsup_N\mathcal E(|g_N(A)+g_N(B)+g_N(C)|)
 \le3C\int (|t|-R)_+\,d\mu(t).
```

没有在未截断的原序列上交换一阶矩与极限。由 (1)，
$`\int\min(1,|t|)\,d\mu(t)\ll\sqrt{D_R}`$，左边与 $`R`$ 无关，右边在 $`R\to\infty`$ 时趋零。故 $`\mu`$ 只支撑在零点。此结论本身不排除原序列将绝对质量移向无穷，后者仍需稀疏集估计。
