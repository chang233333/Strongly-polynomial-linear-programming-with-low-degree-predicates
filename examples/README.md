# Exact arithmetic examples

Use Python 3.10 or newer with assertions enabled. The scripts use the standard library and fixed seeds. Run them in this directory.

```sh
python certificates.py
python shortcuts.py
python predicates.py
python graded.py
python market.py
```

[Expected output](results.txt) · [Paper](../paper/main.pdf)

## What each example computes

- [certificates.py](certificates.py) implements the skew-symmetric lift, a zero scan and the final decoding from §2. On seven small LPs it checks the original equations, inequalities and strict complementarity or the appropriate Farkas or ray conditions. It obtains support answers by exhaustive enumeration of isolated normalized solutions. This exercises the reduction independently of the market.
- [shortcuts.py](shortcuts.py) compares the two path metrics of §3, performs alternating replacements and checks the matching determinants, common denominator and strict endpoint window. The inputs have integral negative binary logarithms of the scaled magnitudes. The ceiling operation is exact on this family. Some tests use smaller cutoffs so that a reverse chord can be accepted.
- [predicates.py](predicates.py) reproduces Example 3.3 at the manuscript precision and checks the division-free recurrence of §7 against the permutation formula on unreduced integer pairs. It includes empty and singular determinants.
- [graded.py](graded.py) checks §4 for local path bounds from two through five. It enumerates the candidate sums for each tested threshold using exact fractions. In the equality cases the strict predecessor must skip the sum equal to the threshold.
- [market.py](market.py) implements the scaling and shortest path construction of §5. It verifies complementary slackness, the path expression with at most one inherited anchor, and all feedback sign vectors at the selected prices. The test inputs give each expert its anchor and local distances.

These finite computations exercise the indicated subroutines. The proof of the running time and correctness for arbitrary real input is in the manuscript.
