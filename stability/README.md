# Sharp local stability after Gaussian bifurcation

[Read the 15-page supplement](Strichartz-bifurcation-sharp-stability-supplement-v2.pdf) · [TeX source](Strichartz-bifurcation-sharp-stability-supplement-v2.tex)

**Theorems 1.2–1.3 (pp. 2–3).** Just above the threshold, the Gaussian still attains the sharp stability constant $B_r$ in a fixed neighborhood of the Gaussian cone. The infinitesimal constant $L_r$ along the new branches satisfies

$$
\frac{L_r}{B_r}=4+\kappa_d\delta+o(\delta),\qquad \delta=r-\rho_d\downarrow0,\quad \kappa_d<0\quad(d=1,2,3,4).
$$

Lemma 2.2 gives the differentiated estimates used in dimension four. Section 4.3 proves exact attainment at the Gaussian. Section 5.3 explains how the normal projection enters the first correction.

## Reproduce the results

The [Node.js script](strichartz-all-four-sextic-exact-replay.js) checks the algebra in Section 6 against the [reference coefficients](strichartz-all-four-sextic-exact-replay.json) when run with the comparison below. The field `deltaCoeff` gives $\kappa_d$.

```sh
tectonic Strichartz-bifurcation-sharp-stability-supplement-v2.tex
node strichartz-all-four-sextic-exact-replay.js > computed.json
node -e 'require("node:assert/strict").deepEqual(require("./computed.json"), require("./strichartz-all-four-sextic-exact-replay.json"))'
```
