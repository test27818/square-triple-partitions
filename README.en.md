# Partitions into Triples Whose Product Plus One Is a Perfect Square

[中文首页](README.md) · [Explicit bound](effective/README.md) · [Proof](THEOREM.md) · [Methods](METHODS.md) · [Review](REVIEW.md) · [Certificates](finite/README.md) · [Release](https://github.com/test27818/square-triple-partitions/releases/tag/v1.0.0)

For every integer $`n\ge2`$, can one partition $`\{1,\ldots,3n\}`$ into triples $`\{a,b,c\}`$ with $`abc+1`$ a perfect square? At $`n=2`$, the triples $`\{1,3,5\}`$ and $`\{2,4,6\}`$ give $`16`$ and $`49`$.

## Explicit sufficient threshold

The [effective proof](effective/85_threshold.md) gives the following bound for existence, subject to the stated analytic inputs. All logarithms are natural.

```math
X_*=\left\lceil\exp(\exp 100)\right\rceil,\qquad
n_*=\left\lceil\frac{(101X_*)^{8/3}}{3}\right\rceil.
```

Every integer $`n\ge n_*`$ admits a partition. Since $`\log\log n_*<100.981`$, the simpler condition **$`\log\log n\ge101`$** suffices. The argument does not locate the first successful integer. The [proof guide](effective/README.md) and [independent calculation](effective/referee/review8485.md) explain the two sets of parameters that yield a contradiction. The asymptotic counting and repair results below have separate hypotheses.

## Scope of this research draft

* **Asymptotic result.** Subject to the [analytic estimates used in the proof](REVIEW.md), the argument gives a perfect matching for all sufficiently large $`n`$. If $`N=3n`$, the number of unordered partitions is $`N^{N/6+o(N)}`$.
* **Finite certificates in v1.0.0.** Two independent files cover every integer $`2\le n\le50,000`$. The checker reconstructs 49,999 partitions and tests 38,090,495 newly recorded triples using integer arithmetic.
* **Remaining question.** The explicit bound still leaves a gap above the verified finite range. The assertion for every $`n\ge2`$ remains open in this work.

A further result concerns local changes. Fix $`0<\theta<1/2`$. There are initial partitions that, for any single admissible change of size $`k\le C N^\theta`$ within $`[2N]`$, can be repaired by removing at most $`kN^{o(1)}`$ old triples. The size counts all changed labels and the three labels of each prescribed disjoint triple. The final set must have cardinality divisible by three. See [the precise quantifiers](referee/local_repair.md).

## Proof map

The proof manuscripts are in Chinese. Regard a valid triple as an edge of a three-uniform hypergraph. A near-regular fractional weighting controls the average error. The [dual argument](08_uniform_balance.md) also treats errors concentrated on sparse sets and yields room to prescribe individual vertex degrees. This permits [rounding on successive intervals](structural/01_halving.md) while keeping enough choices for the next interval. A family of [disjoint switching paths](01_routing.md) handles the remaining labels.

The [methods essay](METHODS.md) explains connections to finite weighted averaging, conditional coupling, and products of local operators. The local arithmetic tests have to hold on the same integer labels. Approximate balance at the real place and congruence conditions alone do not give an integer square.

## Reproduce the finite checks

Use Python 3.10 or later, with the standard library. Run the first command for the [17 checks of the explicit bound](effective/CHECKS.txt) and the second for the original regression suite. For the third, place all three unmodified gzip files from [v1.0.0](https://github.com/test27818/square-triple-partitions/releases/tag/v1.0.0) in an assets directory. The runner checks their SHA-256 digests before reading the certificates.

~~~sh
python -B effective/verify.py
python -B verify.py
python -B verify.py --certificates assets
~~~

The additional two-row factor-array problem imposes stricter conditions. Its failures are not counterexamples to the original question. Finite checks do not certify the asymptotic arguments. This AI-assisted research draft has undergone internal cross-checks. It has not been externally peer-reviewed or formally verified.
