# Choosing a dielectric when the grids disagree

**A reproducible worst-case decision on two stored projections, with ten new three-dimensional checks**

A dielectric optimized on one mesh changed by four decibels under [grid refinement](08-grid.md). At the target frequency of 25.8569304676 GHz, we therefore asked for one material that works on both meshes even if the material setting misses its target. The candidate changes relative permittivity in the same 96 patterned columns from 2.705322265625 to **2.83930249005**. We assume a common error of up to **±0.1** in those columns. This is a sensitivity scenario we chose, without fabrication data or a probability model.

Among six field measurements per design, the worst reflected power fraction falls from 6.364% to 5.957%. The design loses ground on the original mesh. Across a continuous range of applied values, we establish a stronger conclusion only for the two small matrix models. Within those models, no admissible center improves worst-case reflected power by as much as three parts in a billion of incident power. The numerical meshes are alternative discretizations of the same design. They do not bracket the continuum solution.

## One decision with three distinct sources of uncertainty

The [input](../examples/patterned.json) fixes the metal, feed, substrate and column mask. In a marked column the relative permittivity is $3.5-2.5t$ with $0\le t\le 1$. Let $c$ be the intended strength. The unknown applied strength lies in $[c-e,c+e]$ with $e=1/25$. Restrict centers to $[e,1-e]$ to avoid clipping the interval. Let $R_i$ be reflected power divided by incident power for mesh model $i$. We minimize

$$
V = \min_{e\le c\le 1-e}\ \max_{i\in\{1,2\}}\ \max_{|d|\le e} R_i(c+d).
$$

The conversion from the imposed error in relative permittivity gives $e=0.1/2.5$. Changing the tolerance changes the mathematical question. Changing the mesh changes the field equations. Replacing those field equations by small projected systems introduces a third source of uncertainty, which can be sampled against the large system. A verified answer to the small problem resolves only the optimization error on those coefficients.

The [first model](../results/material.json) has rank 12 and the [second](../results/refined.json) has rank 6. We use the bilinear Galerkin response from [the material paper](06-material.md), with a transpose rather than a conjugate transpose in the output. For each mesh, write

$$
 Z(t)=Z_0+ k t b^T(G-tH)^{-1}b,\qquad R(t)=\left|\frac{Z(t)-50}{Z(t)+50}\right|^2.
$$

Here $Z$ is input impedance in ohms, $G$ and $H$ are the small matrices, $b$ is the projected drive and $k$ converts it to an impedance. This rational transfer differs from the residual-minimizing screening estimator. We interpret the published binary64 coordinates as exact inputs. We treat all powers as dimensionless fractions unless a percent sign appears.

## A finite witness for all possible centers

The [proposal code](../lightcone/robust.py) samples 1,025 strengths and narrows the search by evaluating window endpoints and sampled interior peaks. It suggests $c=0.26427900398$. The acceptance code uses none of its floating-point root estimates. The [integer checker](../tools/verify_robust.py) builds ratios $P_i/D_i$ from bordered determinants evaluated over Gaussian integers. It interpolates polynomials of degree at most twice the matrix dimension, audits another value, and excludes roots of the squared determinant and scattering denominator on the full unit interval.

For a claimed upper bound $U$, check $U D_i-P_i>0$ on the entire applied interval around the chosen center for **each** model. For a claimed lower bound $L$, it suffices that **every** center has an allowed applied strength and mesh with $P_i-LD_i>0$. In this instance the two possible offsets $\pm e$ suffice. This use of endpoints to disprove a competing design requires no assumption that the maximum is at an endpoint. The upper bound still covers the interior.

For an interval $[a,b]$, test a polynomial $p$ of degree at most $n$ by forming the coefficients of

$$
 (1+u)^n p\!\left(\frac{a+bu}{1+u}\right).
$$

Positive coefficients imply strict positivity throughout, including the limiting endpoint at $b$ when the leading coefficient is positive. Otherwise subdivision can resolve a sign, or a root-count test can exclude zeros. The lower-bound checker repeatedly bisects the center interval until one of four mesh and offset choices defeats the threshold on a whole subinterval. **25 closed intervals** cover the domain. The [record](../results/robust.json) gives

$$
 0.059571094 < V \le \max_{i, |d|\le e}R_i(c+d)<0.059571097.
$$

The [Lean theorem](../proofs/Robust.lean) proves that the consecutive-interval test and positive integer coefficients imply coverage with a positive homogeneous polynomial for every rational point in a rescaled domain. A [separate conversion](../tools/robust_proof.py) regenerates coefficients directly at each leaf. Lean checked the 25 lower intervals and one upper interval per mesh and rejected a negative leading coefficient. The [kernel record](../results/lean-robust.txt) identifies its input. Polynomial construction, the map from coefficients to physical inequalities, determinant algebra, real-number extension and the field calculation lie outside that formal proof. The analytical sign argument applies to real points as well.

## Inverting the specification

Suppose the buyer can specify a ceiling $T$ on reflected power. What is the largest symmetric tolerance the two models allow? A manufacturing interval is admissible exactly when it lies inside one connected component of

$$
 \{t\in[0,1]: T D_i(t)-P_i(t)\ge0\ \text{for all }i\}.
$$

The [subdivision algorithm](../tools/levelset.py) builds an inner set of intervals where all signs are nonnegative and an outer set by deleting only intervals where one constraint fails strictly. Cells still uncertain at the depth limit enter the outer set only. Half the longest inner length gives an achievable tolerance. Half the longest outer length bounds **any** tolerance. This handles disconnected bands, equality, and peaks inside a candidate window. If there are only undecided cells, a positive tolerance remains unresolved. If every cell fails, the specification is impossible. The same procedure can bisect the power ceiling for a prescribed tolerance without sampling the impedance curve. It gives a second route to the minimax result.

| Power ceiling | Five-decimal relative permittivity | Safe five-decimal half-width in the projections |
|---:|---:|---:|
| 5.0% | No feasible point | None |
| 5.9% | 2.84334 | 0.07623 |
| 6.0% | 2.83625 | 0.11484 |
| 6.3% | 2.81452 | 0.19130 |
| 7.0% | 2.76111 | 0.31480 |
| 10.0% | 2.50413 | 0.70840 |

Each pair of decimals is checked as written against the [exact inner intervals](../results/tolerance.json). Rounding the center and radius independently can fail. On the 6% row, increasing the printed half-width to 0.11485 would yield 0.06000019954 at one endpoint of the fine projection. The checker rounds the center first and then rounds down the smaller distance to a certified boundary. For example, the maximum half-width at 6% lies between 0.11484685214448 and 0.11484685214463. This precision expresses a statement about stored coefficients. The physical material may be dispersive, spatially nonuniform or correlated with other defects. None of these effects is represented here.

## Field checks and a loss

We ran five new full solves on each grid. They cover the new center and both extremes and the earlier design's two extremes. Two center measurements for the earlier design come from the [frozen paired study](../results/mesh.json). The table reports percent reflected power. The left endpoint is the lower strength and thus the **higher** relative permittivity.

| Mesh | Center choice | Left endpoint | Center | Right endpoint | Largest of three |
|---|---|---:|---:|---:|---:|
| Reference | Earlier | 2.4915 | 2.3826 | 2.4574 | 2.4915 |
| Reference | New | 3.1791 | 2.5922 | 2.3937 | 3.1791 |
| All axes refined | Earlier | 5.8438 | 6.0422 | 6.3637 | 6.3637 |
| All axes refined | New | 5.9571 | 5.8205 | 5.9571 | 5.9571 |

The worst of the six drops by 0.407 percentage points, about 6.39% relative. The worst on the reference grid **increases** by about 0.688 percentage points. Among the ten fresh measurements the largest power discrepancy from the projected model is below $1.43\times10^{-11}$. The largest real-space check ratio is below $1.58\times10^{-9}$. Neither number bounds the untested continuum of large solves. Directivity was recorded but not optimized. The same result cannot be assumed at another frequency.

## Cost and independent replay

The fine-grid basis took 5,378.67 seconds of wall time, 217.32 CPU seconds and about 88.79 process joules after obtaining the starting field. The earlier grid cost is in the [material study](../results/material.json). The proposal took 1.31 seconds wall and 0.043 CPU seconds. Deriving and replaying both inequalities took 28.10 seconds wall and 0.576 CPU seconds. The ten new complete field checks took 5,893.11 wall seconds, 227.64 CPU seconds and about 79.72 process joules in total, excluding setup. The process peaked at 2,148,288,552 bytes of physical footprint. The machine was shared, and wall times differ substantially from CPU times. The proof conversion, additional consistency replay and tolerance table are separate work.

Run the following from a source checkout with Python 3.11 or later. The first three commands need only the standard library. The second gives exact intervals for the saved tolerances. The third solves by power-level subdivision. The final two query the numerical engine and independently check a new proposed center for half the assumed uncertainty.

```sh
python3 tools/verify_robust.py results/robust.json
python3 tools/verify_tolerance.py --verify results/tolerance.json
python3 tools/verify_tolerance.py --allowance 1/25
./lc robust results/material.json results/refined.json --allowance 1/50 -o build/proposal.json
python3 tools/verify_robust.py build/proposal.json
```

See the [reproduction instructions](../docs/reproduction.md) for the full solver run and [API guide](../docs/api.md) for executable experiments. An independent checker can recompute the exact inequalities and audit saved field summaries for consistency. Fresh Maxwell checks require rerunning the solver.
