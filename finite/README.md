# 有限分组证书与独立复算

## 原题的连续范围

对每个整数 $`2\le n\le50\,000`$，文件中都记录了一份 $`[3n]`$ 的完整分组。相邻尺寸共用部分记录。两个文件各自从一份完整分组开始，互不依赖。

| 证书下载 | 分组份数 | 逐条验过的换入组数 | 压缩字节数 |
| --- | ---: | ---: | ---: |
| [2 至 20,000](https://github.com/test27818/square-triple-partitions/releases/download/v1.0.0/part_2_20000.gz) | 19,999 | 11,055,116 | 65,961,723 |
| [20,001 至 50,000](https://github.com/test27818/square-triple-partitions/releases/download/v1.0.0/part_20001_50000.gz) | 30,000 | 27,035,379 | 170,567,386 |
| 合计 | 49,999 | 38,090,495 | 236,529,109 |

这给出前缀区间内的存在性证明。换入组数包括每段首例的全部组。搜索会重新安排许多旧组，最大撤组数分别为 19,435 和 47,696，本次证书不主张任何最短修改界。有限计算与[渐近证明](../THEOREM.md)仍有未衔接的范围。

## 怎么复算

下载 [v1.0.0 附件](https://github.com/test27818/square-triple-partitions/releases/tag/v1.0.0)，保留压缩格式。以下假设附件均放在仓库根目录下的 assets 文件夹中。验证器仅使用 Python 3.10 或更高版本的标准库。直接验原题只需前两个文件。

~~~sh
python -B finite/verify_ranges.py assets/part_2_20000.gz assets/part_20001_50000.gz
~~~

只验证第二段并输出某一例完整分组时，可用

~~~sh
python -B finite/verify_ranges.py assets/part_20001_50000.gz --start 20001 --show 25000
~~~

每组输出四个整数，依次为 $`a,b,c,\sqrt{abc+1}`$。查看首例时，可只对第一段运行并指定 --show 2。验证器会继续检查该段后面的所有尺寸。

## 验证器为什么足够

[验证器](verify_ranges.py)按大端字节序读取，先检验文件头的三个 32 位无符号整数，分别为魔数 0x53513331、起点和终点。随后每个尺寸先读 32 位组数 $`k`$，再读 $`k`$ 个 64 位整数，每个按三个 21 位域存放 $`a,b,c`$，最高一位留空。

每次换入前，检查 $`1\le a<b<c\le3n`$、当次的新组之间互不相交，以及以整数平方根重算的等式。设这些标签碰到了 $`d`$ 个不同的旧组。首例要求 $`k=n`$。此后新标签只能来自被碰到的旧组或新增的三个整数，候选并集大小恰为 $`3d+3`$。检查 $`k-d=1`$ 后，$`3k`$ 个互异标签已占满该并集。未碰到的组保持原样。归纳就得到每个尺寸的精确覆盖。还需检查文件尾无多余数据、两个文件的尺寸连续。

[Finite.java](Finite.java) 是搜索程序，适用 Java 17 及以上版本。检验证书不需要运行搜索，也不依赖随机搜索总能成功。只想尝试一次小搜索可在空的输出位置使用如下命令。最后一个参数是新文件名，请勿把搜索结果写回发布附件。

~~~sh
javac finite/Finite.java
java -cp finite Finite 2 100 4 610 24 692612 example-2-100.gz
python -B finite/verify_ranges.py example-2-100.gz
~~~

## 加强条件另验

[两行各有一枚奇素数的版本](../tensor/balanced.md)另加列因子互素、非平凡拆分等要求。它在 $`1\le n\le1000`$ 中的成功范围为 $`[140,242]\cup[251,1000]`$。失败例只针对这些附加条件。

下载[加强版正例](https://github.com/test27818/square-triple-partitions/releases/download/v1.0.0/balanced-140-1000.txt.gz)，配合仓库内的[整数对偶证书](../tensor/balanced_dual.txt)，可重算 853 份正例及所有负例。它的文本格式与上面两个二进制文件不同。

~~~sh
python -B tensor/verify_balanced.py assets/balanced-140-1000.txt.gz
~~~

三份压缩文件的摘要见 [SHA256SUMS](SHA256SUMS)。一次运行全部回归脚本、核验摘要和三份附件可使用

~~~sh
python -B verify.py --certificates assets
~~~

单独运行 python -B verify.py 只需仓库内文件，执行 20 项有限回归脚本。[本次输出摘录](../checks/regression-output.txt)记录了分批执行的结果。所有这些计算均不能代替对渐近不等式的证明。
