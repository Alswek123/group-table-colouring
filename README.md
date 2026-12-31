# Optimal colourings of finite group tables in every order

[Read the preprint (PDF)](paper.pdf) · [Markdown](paper.md) · [Check one certificate](#check-one-certificate) · [中文摘要](#中文摘要)

**Working preprint, 1 January 2027.** Colour the cells of a group multiplication table so that no colour appears twice in a row, column or product class. How many colours are necessary?

For a group of order $n$ this paper proposes an all-orders proof of the following formula.

| Sylow 2-subgroup | Minimum | Source of the upper bound |
|---|---:|---|
| Trivial or noncyclic | $n$ | Hall–Paige theorem |
| Nontrivial cyclic | $n+2$ | Construction in §§1–7 |

In the second case the partition has $n$ classes of size $n-1$ and two of size $n/2$. The proof builds two-colour blocks with one exceptional cycle in each. Two cells per block can be removed and assigned to two shared colours. Controlling the conflicts among those removed cells is the main difficulty.

[Vine, Theorem B and §11.5](https://hexagonmath.org/pdf/2612.08730v1#page=24) proves the equality for sufficiently large orders and asks about all orders. [Goddyn, Halasz and Mahmoodian](https://arxiv.org/abs/1805.06979) and [Shokri and Akbari](https://arxiv.org/abs/2611.13274) give important special cases. We address the chromatic number for group tables only. The asymptotic enumeration in Vine's paper and the conjecture for arbitrary Latin squares are outside this paper's scope.

## Check one certificate

The examples use only the Python standard library. Tested with CPython 3.12. Run from this directory.

```text
python -I -B -S -O verify.py example.json colours.json
```

[The example](example.json) has order 42. [Its colouring](colours.json) uses 44 colours. The [stand-alone checker](verify.py) verifies the group axioms, the cyclic Sylow condition, the three types of conflicts, and every class size, without importing the construction. It still checks when Python assertions are disabled.

## Construct and test

```text
python -B -S solve.py example.json fresh.json
python -B -S verify.py example.json fresh.json
python -B -S cases.py
python -B -S check146.py
python -B -S transport146.py
python -B -S mat146.py
```

The solver takes a JSON array of rows. Use the same numbering $0,\ldots,n-1$ for the rows, columns and products. The output path must be new. A colour is an integer from $0$ to $n+1$. The solver covers the nontrivial cyclic Sylow case only. Its exhaustive matrix search is intended for small inputs. The faster theoretical algorithm is described separately in §8.

| Test | Saved output |
|---|---|
| Arbitrarily numbered tables, including negative controls | [236 inputs and 5 rejections](cases.run) |
| Given odd-part decompositions, Sylow order two | [29 inputs](check146.run) |
| Given decompositions, higher Sylow orders | [19 inputs](transport146.run) |
| Four translates over the two-dimensional ternary space | [82,160 normalized sets](mat146.run) |

Inputs include repeated isomorphism types. These finite checks do not establish the theorem in general. [SHA-256 checksums](SHA256SUMS) cover the manuscript, programs and test data.

## 中文摘要

给有限群乘法表的每个格子染色，同一行、同一列或乘积相同的格子不能同色。这份预印本给出一份覆盖所有阶数的候选证明。当 Sylow 2-子群非平凡且循环时，$n$ 阶群表恰需 $n+2$ 色。其余情形由已知 Hall–Paige 定理得到 $n$ 色。代码可以直接读入前一种情形的小规模乘法表，并输出可单独检查的染色。结论限于群表。

## Research disclosure

Alswek directed the project. OpenAI Codex developed the argument, wrote the manuscript and code, and performed the internal checks. The preprint has no independent human review or Lean verification. We make no claim of priority. Corrections and counterexamples are welcome.
