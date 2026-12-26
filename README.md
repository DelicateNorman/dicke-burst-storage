# Storing a Dicke burst

A fully inverted ensemble emits exactly N photons into a common ideal channel. How many temporal modes must a receiver preselect to have probability at least one half of collecting **every** photon in those modes? The [note](proof.pdf) derives the two logarithmic terms with bounded error and asks for a sharp multiplicative ensemble scale.

![Delay distribution and kernel approximation](nodes.png)

## Checks

Run in this directory with Python 3.12.3 and python-flint 0.9.0 and mpmath.

```sh
sh run.sh > results.txt
diff -u output.txt results.txt
```

- [constant.py](constant.py) uses outward balls for the width and endpoint checks, the elliptic integral ratio and the leading coefficient. Formatting may vary by version.
- [capture.py](capture.py) verifies strict probability intervals for [eleven examples](examples.json) by exact rational contraction. Each row is `[N, denominator, [numerators], lower, upper]`. The rates of the exponential functions are numerators divided by the common denominator. Probability bounds are in millionths. For a different list use `python3 -B capture.py other.json`. Rates must be distinct and positive. The code accepts one to three modes, with N up to 24 at dimension three and 64 otherwise. The denominator and numerators are limited to 100000 and at most 30 rows are accepted to keep the checks small.
- [direct.py](direct.py) checks small photon counts using all permutations and a full tensor contraction and tests 31 false or malformed rows. These checks and the expected [results](output.txt) are separate from the asymptotic proof.
- [width.py](width.py) uses 105-digit arithmetic to check the pulse distances and the weighted Gram comparison on intervals and pairs of intervals with a gap. The trace bound column gives the reciprocal trace divided by the predicted exponential scale. These are floating diagnostics.
- [figure.py](figure.py) uses NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. Run `python3 -B figure.py` to regenerate the figure and evaluate five interior potentials by ordinary quadrature. Compile [proof.tex](proof.tex) with latexmk and TeX Live including newtx.

See the [audit](audit.md), [development record](log.md) and [30 selected technical excerpts](actions.jsonl).

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, computation, verification, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
