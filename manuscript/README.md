# Bifurcation and sharp local stability at Gaussian Strichartz thresholds

Felix Dongting Fei and Rafał Wrona

[Manuscript](strichartz_bifurcation_d1234.pdf) · [LaTeX source](strichartz_bifurcation_d1234.tex)

## Reading guide

Section 1 states the local results for dimensions 1–4. Table 1 lists the leading branch amplitudes and gains for the normalized quotient raised to the time exponent. In dimension 2, the chiral branches maximize the quotient locally and the standing wave is a saddle.

Lemma 2.2 gives the differentiated expansion used throughout. Section 3 constructs the branches. Sections 4–6 prove sharp stability in a fixed neighborhood and compute the first correction to the limiting ratio of four. Sections 7–8 describe the crossover and other normalizations. Section 9 specifies the scope of the computations.

## Build the paper

Run twice for cross-references.

```sh
pdflatex -no-shell-escape -halt-on-error strichartz_bifurcation_d1234.tex
pdflatex -no-shell-escape -halt-on-error strichartz_bifurcation_d1234.tex
```

## Reproduce the sextic calculation

Run with Node.js. The script has no package dependencies.

```sh
node strichartz-all-four-sextic-exact-replay.js > computed.json
node -e 'require("node:assert/strict").deepEqual(require("./computed.json"), require("./strichartz-all-four-sextic-exact-replay.json"))'
```

In the [output](strichartz-all-four-sextic-exact-replay.json), `sqrt` denotes the square root of 7 in dimension 3 and of 15 in dimension 4. Its coefficient is zero in dimensions 1 and 2. The sign checks use exact arithmetic. The field `deltaApprox` gives a decimal approximation for display.

## Lean checks at the threshold

The two projects have separate dependency locks. They verify selected ingredients of the threshold calculations. The reduction, orbital distance estimates and post-bifurcation theorems are proved in the manuscript.

**Dimension 1.** In the [one-dimensional project](https://github.com/rafalwronapl/strichartz-threshold-lean) with Lean 4.30.0, run `python verify.py --fetch-cache`. The modules cover the sharp algebraic quartic bound and its attainment, a Hermite moment inequality and scalar Taylor estimates.

**Dimensions 2–4.** The [Lean files](lean/) use Lean 4.24.0. They cover the quartic for all complex polarizations in dimension 2 and the radial quartics in dimensions 3 and 4. Section numbers in source comments refer to the [threshold paper](https://github.com/felixfei-research/Research/tree/main/mathematics/analysis/schrodinger-strichartz-gaussian-all-five-thresholds).

```sh
cd lean
sha256sum -c SHA256SUMS
lake exe cache get
lake env lean -j 1 StrichartzDim2AllPolarizations.lean
lake env lean -j 1 StrichartzDim3Quartic.lean
lake env lean -j 1 StrichartzDim4Quartic.lean
```
