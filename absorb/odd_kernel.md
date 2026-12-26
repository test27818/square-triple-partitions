# 双小素数族的两端估计

本节给出[弱极限对偶检验](../tensor/unbounded_dual.md)第 6 节所用的式 (4)。设 $`Q=N^{1/2}`$，$`k,d`$ 是素数，$`1/4<\alpha<\gamma<1/2`$ 为固定常数。$`z,y`$ 为正整数。大筛的记号及证明见[辅助估计](mixing.md)第 2.1 节。

## 2　尺度和测试

把 $`k,d,z,y`$ 的尺度分别记作

```math
 K=N^\kappa,\quad D=Q/K,\quad Z=N/K,\quad Y=N/D,\qquad \alpha\le\kappa\le\gamma.
```

以下变量可各自限制在一个对应尺度的固定比例范围的任意子区间。估计均对这些选择一致。$`K,D`$ 也可偏离上述范围固定倍数。计数先不除 $`NQ\log N`$，在每个固定比例的 $`k`$ 块上以 $`NQ`$ 为主尺度。$`\log k`$ 和 $`\log d`$ 始终计入。

### 2.1　$`B`$ 与 $`C`$

对任意 $`|F(k,z)|,|G(d,y)|\le1`$，有

```math
\begin{split}
&\sum_{k,d}(\log k)(\log d)\sum_{z,y}
 F(k,z)G(d,y){\bf1}_{zy\equiv 2\ (kd)}\\
&\quad=\sum_{k,d}\frac{(\log k)(\log d)}{kd}
       \left(\sum_z F(k,z)\right)\left(\sum_y G(d,y)\right)+o(NQ).
\end{split}
\tag{4}
```

各自的区间和模类可以并入 $`F,G`$。

固定 $`k`$ 和 $`z\bmod k=r`$，其中 $`r`$ 是单位。$`y\bmod k=s=2\bar r`$。令 $`z=r+kn`$，则 $`n`$ 的区间长度 $`O(Z/K)=O(D^2)`$。对模 $`d`$ 的 $`z`$ 剩余类和，先以 $`d^{-1}\sum_{z\equiv r(k)}F(k,z)`$ 为均值。因 $`d`$ 为素数，余项的平方和对 $`d\asymp D`$ 和所有剩余类求和，由辅助估计式 (8) 至多

```math
 N^{o(1)}D\sum_{z\equiv r(k)}|F(k,z)|^2 .
```

对 $`k,r`$ 求和至多为 $`N^{1+o(1)}D`$。另一侧的 $`y`$ 满足模 $`k,d`$ 各一个剩余类，每类至多 $`O(Y/(kd)+1)=O(K)`$ 个。对 $`k,d,s`$ 和模 $`d`$ 的类求和总次数至多 $`O(K D Y)=O(KN)`$，故平方和为 $`O(K^2N)`$。由于 $`zy\equiv2\pmod d`$ 在单位中给出置换，柯西不等式证明余项贡献至多 $`N^{1+o(1)} K\sqrt D=o(NQ)`$，已将对数损失计入 $`N^{o(1)}`$。

只剩均值项。对每个 $`d`$ 把 $`G(d,y){\bf1}_{d\nmid y}`$ 在模 $`k`$ 的各类和再换成总和除以 $`k`$。由同一估计，$`k`$ 为素数，全部余项的平方和至多

```math
 N^{o(1)} (Y/K+K) D Y \ll N^{1+o(1)}Q.
```

相乘的 $`F`$ 的各模 $`k`$ 类和按 $`k,r,d`$ 的平方和至多 $`O(ND^3)`$，因为每类长 $`O(D^2)`$ 并对 $`d`$ 重复 $`O(D)`$ 次。计入原均值因子 $`1/d`$ 后，误差至多 $`N^{1+o(1)}\sqrt{D Q}=o(NQ)`$。最后恢复 $`k\mid z`$ 或 $`d\mid y`$ 的均值项，损失 $`O(NQ(1/K+1/D))`$。这就证明 (4)。
