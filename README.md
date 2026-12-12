# Packing coloring of hypercubes · 超立方体打包着色

[中文证明 v2.1 / Manuscript in Chinese](proof-v2.1.md) · [Python verification](audit_cube_packing.py)

This AI-assisted manuscript proposes a proof of [Conjecture 9 of Gregor, Kranjc, Lužar and Štorgel](https://arxiv.org/pdf/2312.14576#page=10). It argues that in **every** optimal packing coloring of a binary hypercube, all vertices of color 1 have the same Hamming-weight parity. The manuscript has not undergone formal peer review. No priority claim is made.

在超立方体中，同为第 $i$ 色的两个不同顶点必须至少有 $i+1$ 个坐标不同。本文提出一个适用于全部维数的奇偶性证明，并给出九至十六维的显式构造与相应下界。稿件由 AI 辅助完成，尚未经正式同行评议，不主张首创。

## Proposed exact values / 稿件推得的精确值

| Dimension | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Packing chromatic number | 211 | 421 | 857 | 1707 | 3515 | 7025 | 14045 | 28091 |

## Verification / 复现

Run with Python 3.10 or later, using only the standard library. Keep assertions enabled.

```sh
python audit_cube_packing.py
```

A successful run ends with `PASS`. The script checks finite estimates and constructions, searches for counterexamples in small dimensions and tests local recolorings. The all-dimensional argument is in Section 5. Dimensions 11 and 12 use the published bound [A(10,3) ≤ 72](https://doi.org/10.1109/18.761273).

主程序只依赖 Python 标准库，请勿使用优化选项 `-O`。程序检查有限计算，全部维数的论证见正文第 5 节。[初稿脚本](verify_cube_packing.py)可用于交叉核对第 3 节的整数递推，其高维部分采用初稿的估计。

Corrections and references to related work are welcome via GitHub Issues. 欢迎通过 Issues 指出证明中的问题或补充相关文献。
