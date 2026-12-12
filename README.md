# Finite field multiplication with one full Frobenius orbit

[Article (PDF)](paper.pdf) · [TeX source](paper.tex) · [Claims and scope](claims.json) · [Verification record](VERIFICATION-RECORD.md) · [日本語](#日本語)

Tatsuhiko Takimoto · Independent researcher · Version 1.0.0

Suppose we measure the product of two field elements by applying the same linear form to each input and multiplying the two readings. We want to recover the field product by taking a linear combination of these measurements. How far can we get with just one full orbit of forms under Frobenius?

Let $K=\mathbb{F}_q$ and $L=\mathbb{F}_{q^n}$, where $q$ is a prime power, $n\geq 2$ and $n\mid(q-1)$. We choose a set of distinct projective $K$-linear forms on $L$, closed under precomposition by $x\mapsto x^q$. Exactly one orbit has length $n$. Shorter orbits may be added freely. Each selected point costs one product, including points with zero weight. The decoder weights are arbitrary elements of $L$.

**Such a set can recover every product precisely in degrees 2, 3 and 6.** In degree six the minimum cost is **14 points for $q=7$** and **13 points for $q>7$** under the same divisibility condition.

Short-orbit measurements vanish on pairs of basis elements whose indices differ by an integer coprime to the degree. Comparing these entries at equal index sums modulo the degree forces the degree to divide six. For a concrete example, Section 5 gives two different products over a cubic extension of the seven-element field that become indistinguishable as soon as one specific fixed point is removed.

The degree-two example already occurs in the proof of [Randriambololona and Rousseau, Proposition 1](https://perso.telecom-paristech.fr/randriam/maths/tri-sym.pdf). The [quadratic hull and span criteria](https://arxiv.org/abs/1912.06627v3) explain how to test a prescribed support. Section 1 compares the cost here with [equivariant block complexity](https://arxiv.org/abs/2110.13763v2) and [unrestricted symmetric rank](https://arxiv.org/abs/2605.12295v1).

## Reproduce the finite checks

Use Python 3.10 or later. All scripts use the standard library and run offline. In a fresh copy run

```sh
python3 -B reproduce.py --output build/witnesses
python3 -B replay.py build/witnesses
python3 -B -m unittest -q
python3 -B check_packet.py
```

The generator requires a new output directory. For a repeat run, choose another directory or use `python3 -B reproduce.py` for the summaries only. A single group can be selected with `python3 -B reproduce.py degree`, `python3 -B reproduce.py sextic` or `python3 -B reproduce.py cubic`.

| Output | What to expect |
| --- | --- |
| `degree.json` | Three positive examples, and no compatible normalized tuple among 64 in degree four over $\mathbb{F}_5$ or 10,000 in degree five over $\mathbb{F}_{11}$. |
| `sextic.json` | Twelve cases in the obstruction table over $\mathbb{F}_7$. Costs 14, 13 and 13 in the three explicit formulae over fields of orders 7, 13 and 25. |
| `cubic.json` | 18 feasible sets among 144. Of 216 labelled deletions, 6 preserve feasibility, 42 destroy it, none create it and 168 leave the set infeasible. |

[Witness format and limitations](VERIFICATION-RECORD.md) describe what the two programs check. The proofs for arbitrary fields and degrees are in the paper. The results concern the split case and the specified orbit condition. We make no claim about the other degrees and fields outside this scope, unrestricted optimal rank or external peer review.

## Article and citation

The supplied PDF can be read without TeX. To rebuild it in a separate directory containing `paper.tex`, use `tectonic --untrusted paper.tex` with a populated TeX cache or a network connection for TeX resources. The PDF metadata and binary representation may differ across builds. The Python checks need no TeX installation.

Cite the article and software version using [CITATION.cff](CITATION.cff). The [change record](changes.md) describes the scope of this version. AI systems assisted with mathematical work, checks, literature searches and writing. The author is responsible for the article and software.

Research contact · research@tatsuhikotakimoto.com

## 日本語

**有限体の乗算にフロベニウスの全長軌道は一本で足りるか**

二つの入力に同じ線形形式を適用し、得られた二つの値を掛けます。測定に使う線形形式を定数倍の違いを除いて数え、フロベニウス写像を作用させても測定点の集合が変わらないように選びます。

基礎体の元の個数を素数冪 $q$、拡大次数を $n\geq 2$ とし、$n$ が $q-1$ を割り切る場合を扱います。長さ $n$ の軌道をちょうど一本とし、短い軌道を自由に加えたとき、測定値の線形結合で常に積を復元できる集合があるのは **二次、三次、六次** です。選んだ点は出力の重みが零でも一つと数えます。六次の最小点数は、$q=7$ で **14点**、同じ条件を満たす $q>7$ で **13点** です。

第5節では、七元体上の三次拡大を例に、固定点を一つ取り除くと別の積を区別できなくなる理由を示します。測定点の集合144通りと、固定点を指定して外す216通りを全数で確かめられます。上の手順で再現できるのは有限例です。一般の結論は論文の証明で示します。分裂条件を外した場合や、軌道を指定しない乗算の最小費用は対象外です。

著者は滝本竜彦です。数学的な導出、検算、文献調査、執筆にAIを利用しました。内容の責任は著者が負います。

## Licenses

Code and CI are under [Apache-2.0](Apache-2.0.txt). Original text, the article and generated data are under [CC BY 4.0](CC-BY-4.0.txt). See [LICENSE](LICENSE).
