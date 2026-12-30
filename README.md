# Strongly polynomial linear programming with low-degree predicates

Shuming Chang · changsm@buaa.edu.cn

[Read the paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Lean proof guide](lean/README.md) · [Exact examples](examples/README.md) · [Citation](CITATION.cff)

For an explicit linear program with $m$ constraints and $p$ free variables, put $d=m+p+2$. The paper gives a deterministic algorithm returning a strictly complementary primal–dual optimum, an infeasibility certificate, or a feasible point and an improving ray.

For every fixed $\varepsilon>0$, the algorithm uses $d^{O_\varepsilon(1)}$ operations. Each sign test has total degree $O_\varepsilon(d^{4+\varepsilon})$ in the original real data. The corresponding bound in the entries of unreduced numerator–denominator pairs is $O_\varepsilon(d^{5+\varepsilon})$. Rational intermediates have polynomial bit length.

## The key comparison

An incorrect sign at a trial price yields an alternating path through a scaled row basis. After shortening, its two matchings select two minors of the original input. The logarithm of their absolute ratio, shifted by an integer multiple of one quarter, supplies a strict price bound. The search stores sums of such bounds and uses earlier prices to select which sums to retain.

[Example 3.3](paper/main.pdf#page=8) has two inputs with the same rounded basis. Their exact minors force different grid choices. Run the following from the repository root to reproduce the calculation.

```sh
python examples/predicates.py
```

## Reading the proof

| Paper | Question | Supporting material |
| --- | --- | --- |
| §2 | How does a support query give all three LP certificates? | [General LP](lean/src/GeneralLP.lean) · [Examples](examples/certificates.py) |
| §3 | Why do two minors suffice for an endpoint? | [Alternating paths](lean/src/ShortcutPrice.lean) · [Rounded basis](lean/src/GradedBox.lean) · [Path checks](examples/shortcuts.py) |
| §4 | How do strict inequalities pass from one level to the next? | [Composition](lean/src/GradeScreen.lean) · [Rational checks](examples/graded.py) |
| §§5–6 | How do the markets clear and why is the vote correct? | [Residual paths](lean/src/OneAnchor.lean) · [History](lean/src/GradeHistory.lean) · [Market checks](examples/market.py) |
| §7 | How many factors enter one predicate? | [Term counts](lean/src/GradeLength.lean) · [Exponents](lean/src/GradeDegree.lean) · [Comparison polynomial](lean/src/ProductDegree.lean) |

The manuscript gives the proof of Theorem 1.1. The Lean development covers the LP certificate relation for the original pricing schedule, a bounded integer circuit for the rounded box tests, and individual results used in the degree analysis. The [proof guide](lean/README.md) specifies the hypotheses and scope of each part. The Python files are exact small-instance checks of selected constructions.

## Reproduce the paper

The figure is included as a vector PDF. With Tectonic, run

```sh
cd paper
tectonic main.tex
```

The bibliography is included in the source. To redraw the figure, run `python alternation.py` in the same directory with Matplotlib installed. The arithmetic examples and Lean verification scripts use the Python standard library.
