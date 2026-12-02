# 11 · 双侧高斯 Simes 猜想 / Two-sided Gaussian Simes conjecture

多重检验 · 英文工作稿第二版 · 2026-12-02  
Multiple testing · English working paper, version 2 · 2 December 2026

设 $Z\sim N_m(0,R)$，记双侧 $p_i=2\Phi(-|Z_i|)$。一般猜想问，对于任意半正定相关矩阵、检验数和显著性水平，全部零假设同时成立时，是否有 $F_R(\alpha)=\Pr(\exists k:\ p_{(k)}\le k\alpha/m)\le\alpha$。

**本版的主要结论**是三个独立高斯组均值的全部两两比较。三个估计量的方差可以取任意已知正数。用各差值自己的标准误进行标准化后，普通双侧 Simes 检验对每个 $0<\alpha<1$ 严格控制误报。论文第 7 节给出解析证明和有限证书。一般猜想仍然开放。

| Proved covariance family | Testing levels | Manuscript |
| --- | --- | --- |
| Three independent Gaussian estimates, common mean, arbitrary known positive variances, all three standardized contrasts | Strict at every level | §7, Corollary 7.2 |
| Three distinct planar projection lines with $R_{12}R_{13}R_{23}\le 0$ | Strict at every level. The limiting perpendicular pair with a duplicate gives equality. | §7, Theorem 7.1 |
| Every trivariate equicorrelation matrix, $-1/2\le r\le1$ | Every level. Equality occurs exactly at $r=0$ and $r=1$. | §9 |
| Full-dimensional trivariate box with $\lvert R_{12}\rvert\le0.01$, $\lvert R_{13}-7/9\rvert\le0.01$, $\lvert R_{23}-4/9\rvert\le0.01$ | Strict at every level | §10 |
| Fixed dimension, neighborhoods of independent groups of copies and of the closed class with sign-adjusted attractive precision | Every level, with existential neighborhood sizes | §§2–3, 6, 8 |
| All trivariate covariances, and a neighborhood of the rank-at-most-two locus in each fixed dimension | A common upper interval for each stated family | §§4, 6 |

[English paper (PDF)](gaussian-simes.pdf) · [LaTeX source](paper/gaussian-simes.tex) · [Certified parameter ranges and rational margins](verification/projective-output.txt) · [Verification transcript](verification/run-output.txt)

## 复算 / Reproduction

From this directory, run the following command with Python 3.9+ and NumPy. The C++ checks require a C++17 GCC/Clang compiler with signed 128-bit integer support, IEEE binary64 arithmetic, MPFR, GMP, and pkg-config.

```sh
python3 verification/run_all.py
```

To reproduce just the planar certificate, run `python3 verification/projective_gaps.py`. It covers six angular bands, with 1,277 geometry boxes in total. Each of the 5,143 level intervals is certified for all geometry boxes in its band. No random sampling enters the certificates. The conditional Gaussian cubatures for the positive-definite box and the covariance-derivative integrals for equicorrelation have separate verifiers.

To build the English paper, use a LaTeX installation with latexmk and TikZ.

```sh
(cd paper && latexmk -pdf -interaction=nonstopmode -halt-on-error gaussian-simes.tex)
```

The all-level results for the stated subfamilies leave arbitrary trivariate positive-definite dependence and unrestricted higher-dimensional dependence open. The working paper cites Zhang for the fixed-dimensional uniform small-level theorem used in several neighborhood arguments. [Zhang (2026)](https://arxiv.org/abs/2611.02513v1)
