# The sharp one-mode Wigner entropy bound is computable

Zirun Nie · Qiuzhen College, Tsinghua University · 12 December 2026 · Version 1.0

[Paper (PDF)](paper.pdf) · [Paper page](https://ghoulrabbit.github.io/sharp-wigner-entropy/) · [TeX source](paper.tex)

## What is the optimal lower bound on Wigner entropy for Wigner-positive states?

For one bosonic mode with ℏ = 1, the sharp lower bound c* for Shannon differential entropy is a computable real, without any bound on energy. Given n, a terminating algorithm encloses c* between rationals less than 2⁻ⁿ apart.

The paper proves log(2π) + 0.004 ≤ c* < 1 + log π − 0.00388. An explicit state combines a cubic phase with a rare, randomly delayed momentum displacement. The computed interval comes from direct estimates. The general algorithm is expensive and has not been run at high precision.

Every minimizing sequence, after linear symplectic changes, displacements and passage to a subsequence, has a limit against compact operators of trace greater than 7/8. A finite collection of separated profiles must reduce to a single attaining state. Attainment in the general case is open.

## 非负维格纳函数的熵最小是多少？维格纳熵下确界能计算吗？

在单模、ℏ = 1 的约定下，无需限制能量，维格纳熵的最优下界是可计算实数。输入精度 n，算法会停下并给出宽度小于 2⁻ⁿ 的有理区间。直接估计给出 log(2π) + 0.004 ≤ c* < 1 + log π − 0.00388。对任意趋近下确界的序列，作线性正则变换和平移后，可以抽出一列，使其在紧算子上的极限保留超过 7/8 的迹。若分离的非零部分有限，则极小值一定取到。无穷多部分的情形仍开放。

## Relation to earlier work

Van Herstraeten and Cerf proposed the vacuum lower bound. He, Liu and Qiao, and Van Herstraeten, Cerf and Chabaud found violations in September 2026. The last authors asked for the sharp bound and its attainment in their Discussion and outlook. This is also the value problem in Wagner et al., Problem II, and is catalogued as F16 in Open Quantum Problems. The paper gives two-sided certificates and improves the general purity-based bound of Dias and Prata by a uniform additive constant.

[Original conjecture](https://arxiv.org/abs/2105.12843) · [Dias and Prata](https://arxiv.org/abs/2303.10531) · [He](https://arxiv.org/abs/2609.13312) · [Liu and Qiao](https://arxiv.org/abs/2609.23277) · [Van Herstraeten, Cerf and Chabaud](https://arxiv.org/abs/2609.24670) · [Problem II](https://arxiv.org/abs/2612.13799) · [F16](https://openquantumproblems.com/p/F16)

## Verification and scope

The script checks the Airy comparison and 480-bin relative entropy bound using 192-bit ball arithmetic, verifies the scalar and localization constants, checks 72 ordered character frequencies and tests the integrated inequality on 16,384 finite mass tables. The infinite-dimensional arguments and the proof of termination are in the paper. The code checks the finite certificates only.

Run `python verify.py` with Python 3 and python-flint 0.9.0. [Verification code](verify.py) · [Recorded output](verification.txt). To build the paper, run XeLaTeX twice on `paper.tex` with Times New Roman and TeX Gyre Termes Math installed.

Astra, a GPT-6-family assistant in OpenAI Codex, developed the mathematical arguments, wrote the manuscript and ran the checks as detailed in the Acknowledgment. This is a preprint. Independent peer review and formal verification are pending.

PDF SHA-256 `596837a4ec01dc6120087a3f412fda0a87af6f861890d9f182ac4e5b8a8a88a6`.

## Citation

Zirun Nie. The sharp one-mode Wigner entropy bound is computable. Preprint, version 1.0, 12 December 2026. https://ghoulrabbit.github.io/sharp-wigner-entropy/
