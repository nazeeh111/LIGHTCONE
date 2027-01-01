# Before the field solve, how fragile is the winner?

**Prospective test 1. Equal-volume dielectric patterns, fixed conductor, one frequency.**

We will select 16 new material masks, freeze the complex reflection forecasts in Git, then run the full three-dimensional simulations. The difficult question is whether the better layout on a coarse grid will still be the better layout on a finer grid. The file history separates this prediction from its field tests. This study uses simulations throughout.

## What the model has already seen

The [conductor](../examples/patterned.json), 96-column support and two mesh resolutions are known. The 24 field samples per mesh were collected with **all 96 columns changing together**. Neither the proposed dielectric layouts nor the test frequency occur in this training set. The earlier 44-column search, its two refined point checks, and the failure of a 96-column design at 25 GHz were known before this protocol. None of their new field values are used as training rows.

At each training frequency retain the complex electric field only on edges touched by a material edit. With the normalization of the [two-parameter model](10-pencil.md), let $H$ hold one weighted trace per row. If edge $e$ has $n$ marked adjacent cells and $n_g$ belong to group $g$, the group contributes

$$
D_g = H \operatorname{diag}(n_g/n) H^T .
$$

The transpose has no conjugation. Unmarked edges are absent. Grouping includes all mirror copies. The fractions sum to one, even at a shared boundary. For edits on a subset, sum the selected matrices and retain the original mass, stiffness and port. This is exactly how the new material acts **within the fixed basis** in exact arithmetic. The field outside that basis may differ substantially. Even agreement between several basis sizes need not detect that bias.

The [source](../tools/blind_pairs.py) draws 512 layouts with fixed seed, each retaining ten of the twenty four-column groups and four of the eight two-column groups. The material therefore occupies 48 columns in each case. All use strength 0.58, hence relative permittivity 2.05 there and 3.5 elsewhere. The observable is reflected power at 25.46 GHz for a 50 ohm reference port. A winner has lower reflected power. This criterion ignores gain, bandwidth, manufacturability and uncertainty in the constitutive law.

The first four layouts make two controls in draw order. Among remaining disjoint pairs select two predicted changes in ranking and two predicted unchanged rankings, giving priority to large minimum absolute power gaps across all three forecasts. Select two further pairs with small predicted gaps on the middle grid and an unchanged predicted ordering between the first two grids. This is a deliberate stress test. Its success fraction cannot estimate prevalence in a population of antennas.

## A third grid with no training solves

Grid labels refer to lateral cells per 0.5 mm tile. The grids use 3, 5 and 7 such cells with 25, 41 and 57 depth layers respectively. The final grid has 17,827,968 electric components. Use the same physical dimensions, port sheet width and exterior spacing rule as [the grid experiment](08-grid.md).

For complex reflection $S_p$ at pitch $p$, predict the third response by

$$
 \widehat S_7 = S_5 + \frac{5^{-1}-7^{-1}}{3^{-1}-5^{-1}}(S_5-S_3).
$$

This is a first-order extrapolation to a **finite** third grid. We have no demonstrated asymptotic order for this open system. A quadratic extrapolation and prefixes of ranks 16 and 20 give alternative forecasts. All three grids are estimates, including the two trained resolutions. Agreement with the third grid would still leave model uncertainty and continuum error open.

## The smallest perturbation that can erase the lead

For two predicted complex amplitudes $a,b$, set $m=(a+b)/2$, $d=(b-a)/2$. Think of these complex numbers as two-dimensional vectors. The power gap is $4m\cdot d$. Suppose the true amplitudes are $a+c-h,b+c+h$ where $|c|\le r$ and $|h|\le s$. This separates common drift from a change in the contrast between the layouts.

**Conditional theorem.** A strict ordering holds throughout these two closed error disks exactly when

$$
 (m\cdot d)^2 > r^2 |d|^2 + s^2 |m|^2 + 2rs |\det(m,d)|.
$$

For sufficiency, orient the difference so $m\cdot d>0$ and put $w=m+c$. The inequality forces $w\cdot d>0$ by Cauchy–Schwarz. If the order could be lost then $Y=w\cdot d\le |w|s$, and $X=\det(w,m)$ has magnitude at most $|w|r$. The exact identity

$$
 |w|^2(m\cdot d)^2=X^2 |d|^2+Y^2 |m|^2+2XY\det(m,d)
$$

would contradict the inequality. [Lean](../proofs/Pair.lean) checks this strict implication over rational coordinates.

For necessity, if either disk contains zero it permits a tie. Otherwise each disk lets its center direction rotate through every angle up to the tangent angle, respectively $\arcsin(r/|m|)$ and $\arcsin(s/|d|)$. Let $\theta$ be the acute or right angle between the two vectors after orienting them with nonnegative dot product. A tie is possible exactly when the sum of these three angles reaches $\pi/2$. Taking the cosine of the sum of the first two terms and squaring the positive comparison yields the displayed condition. This sharpness argument is over the reals. When a denominator is nonzero, the ratio of the absolute dot product to the square root of the right side is the exact factor by which both budgets can be scaled up or down to the first tie. The stored factor is rounded down to eight decimals. A zero budget in both directions allows no finite tie for a strict leader.

The [integer checker](../tools/verify_pair.py) recomputes the sign and the scale directly from the two amplitudes. The theorem proves no error budget. For this experiment use $r=0.006$ plus the largest displacement of the predicted midpoint across the lower ranks, and $s=0.0015+0.1|d|$ plus the largest displacement of the half-difference. For grid 7 include the second-order forecast in the alternatives. Round budgets up to millionths. These are hypotheses chosen for a first challenge, with no statistical coverage claim.

## Falsification rule

Report every pair on every mesh, including unresolved cases. Count the raw winner, the winner when the inequality passes, and whether **both** hypothesized budgets actually enclosed the error. A correct call outside its budgets is still a failed uncertainty model. Also count changes relative to the nominal grid, including a baseline that always predicts no change. Use no tolerance to convert a wrong sign into a tie. Report numerical power gaps to expose fragile comparisons.

The [challenger](../tools/pair_challenge.py) reads the frozen input masks and solves each new polarization problem from zero. Only the air and metal operators are shared. No reduced matrix, warm start or predicted field is used. This is independent of the ranking computation. It shares the Maxwell discretization and the numerical solver family used to generate the older training fields. A separate real-space curl implementation checks reconstructed fields. These are numerical solutions. A residual alone does not certify forward error.

To reproduce the forecast and the checks, use new destinations. The two small column tables include all split coefficients. Regenerating those tables from scratch needs the retained traces from the two pencil studies.

```sh
python -m tools.blind_pairs --output build/pairs.json
python3 tools/score_pairs.py build/pairs.json
for grid in nominal all seven
do
    python -m tools.pair_challenge build/pairs.json "$grid" --save "build/pairs-$grid.json"
done
python3 tools/score_pairs.py build/pairs.json build/pairs-{nominal,all,seven}.json
```

Use a shell with brace expansion for the final line. The field jobs checkpoint each completed design. Starting again with an unchanged input verifies the saved prefix and skips completed solves.

## Calls sealed before the tests

[The forecast](../results/pairs.json) binds the complete 16 masks, two column tables, predictions for three meshes and individual risk budgets. For the shift from 3 to 7 cells per tile, **24 versus 98 should reverse**. Pairs 218 versus 431 and 94 versus 450 should retain their ordering. The budget rule declines the other five comparisons. From 3 to 5 it only calls the two retained pairs. The less cautious raw predictions anticipate two reversals at 5 and four at 7. All calls are conditional on the proposed errors. The [score program](../tools/score_pairs.py) will also evaluate the declined comparisons.
