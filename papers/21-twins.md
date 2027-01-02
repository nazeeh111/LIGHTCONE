# Two worlds with identical coarse Maxwell operators require opposite decisions

## Which measurement is missing?

An engineer has every entry of the electromagnetic system on a sequence of coarse grids. Can the engineer certify that the better of two materials will remain better? Here the answer can depend on a **single bit of geometric information** absent from every one of those matrices. For this constructed pair of worlds the missing bit tells which design has the fast grating along x. The coarse information can include every allowable low-frequency right-hand side and its response, all derivatives computed from the same matrices, and exact arithmetic.

The [protocol](20-discovery-protocol.md) fixes the tests. The first search predicted a stable decision for an unfamiliar pair, [weave](../examples/weave.json). To test whether an apparently stable result is identifiable, we constructed two further worlds, [A](../examples/twin-a.json) and [B](../examples/twin-b.json), and froze predictions for both before running the independent challenge.

### The construction

On the three-dimensional periodic cube of side $2\pi$, compare the normalized power dissipated by two electric fields. They solve

$$
 (\mathrm{curl}\,\mathrm{curl}-\epsilon+i\,0.24) E=b,
 \qquad P=-\mathrm{Im}\langle b,E\rangle = 0.24\lVert E\rVert^2.
$$

The inner product uses mean volume and conjugates the first input. The drive is

$$
 b=(3,-3/2,1/4)\cos(x+2y)+(1/4,1,-1/2)\cos(2x+z).
$$

Write $s=0.18\cos(x-z)+0.13\cos(y+z)$. Write $X=1.86\cos(Kx+2y-z)$ and $Z=1.86\cos(2x-y+Kz)$. The integer $K$ can be any value at least 113. Choose the larger $P$.

| World | Left permittivity | Right permittivity |
|---|---|---|
| A | $4.92+s+X$ | $4.82+s+Z$ |
| B | $4.92+s+Z$ | $4.82+s+X$ |

Both comparisons allow a common real spatial error bounded pointwise in magnitude by 0.004, plus two independent real spatial errors bounded by 0.002 each. The loss is fixed. A cutoff $N$ retains all Fourier modes with each coordinate between $-N$ and $N$ inclusive, using exact Galerkin projection of the multiplication operator. In particular, sampling the material on an aliased point grid is a different experiment.

### A lower bound on the information required

**Theorem.** For every such $K$, every cutoff with $2\le N$ and $2N<K$ gives identical left operators in A and B and identical right operators in A and B, for identical choices of the offsets across worlds. Yet the following decisions hold throughout each world's entire error class.

| Region | A | B |
|---|---|---|
| $2\le N\le K-2$ | Left | Left |
| $N\ge K-1$ | Right | Left |
| Unprojected equations | Right by more than 1.02534 | Left by more than 7.54703 |

**Proof of invisibility.** Matrix entries of multiplication by a grating can only connect indices whose difference equals its positive or negative wave vector. A coordinate difference cannot exceed $2N$ in magnitude. One coordinate must reach $K$ for either grating. Both disappear exactly. The lower-frequency coefficients, losses, offsets and curl operator match separately for each design. The same argument applies to any low-frequency cross-measurements, provided both trial and test functions have support in the stated cubes. The matrices are invertible by the strictly positive constant loss.

**Proof of the decisions.** The [two exact certificates](../tools/verify_twins.py) use the [complementary bounds](14-periodic.md) with [moving Fourier trials](18-any-scale.md). Six inequalities per world cover all $K$ and $N$, including the unprojected case. Both the direct polynomial and interpolation checkers verify every margin. The smallest lead across all regions exceeds 0.2814 in A and 1.3014 in B. The proof uses the actual fast constitutive terms. They are information unavailable to the coarse operator oracle.

For every finite highest queried cutoff $M$, choosing $K\ge\max(113,2M+1)$ makes the entire coarse transcript identical. Adaptive queries within that budget cannot distinguish the two worlds. Any rule forced to choose must err on at least one. For a randomized rule the probability of each answer is the same in the two worlds, so its worst-case probability of error is at least one half. Abstention is an appropriate answer for this information set. For the real signed observable $P_R-P_L$, **any common estimate incurs absolute error above 4.28619 in at least one world** by the triangle inequality. This argument excludes methods supplied with the true orientation, fine residuals, a homogenized tensor or independent measurements. It is a lower bound on information, with no lower bound on the runtime of a method given the full material law.

[Lean](../proofs/Twins.lean) checks the difference inequality, unbounded choice of carrier, incompatible answers from identical evidence, randomized decision arithmetic and numerical gap argument. The functional analysis, certificate program and correspondence of its input with these equations remain outside the Lean kernel.

## Finding the diagram without supplying the transitions

The [engine](../lightcone/atlas.py) receives a material pair, mode and search budgets, and the convention that coordinates ±113 in the material move to ±K. It proposes sparse real trials at a representative reciprocal frequency. When a bound succeeds, the trial extent fixes the **lower** mesh endpoint. The verified residual supplies the **upper** endpoint, initially the continuum. Continue with the next smaller mesh. If the trials fail to establish a bound throughout a range of pattern frequencies, split that range and retry. Exhausted regions remain unresolved. A separate [verifier](../tools/verify_atlas.py) checks the split tree, including all cutoffs between endpoints, every neighboring boundary and the infinite tail. Search times and operation counts are reported diagnostics.

For the earlier [moving pair](../examples/moving.json), this procedure recovered the additional transition between $K=178$ and $179$ and all three changes at $K=113$. The [result](../results/moving.json) used 32 certified regions. A change in the direction of a power difference does not imply a monotone change in either power.

## Prospective challenge

The [input and scoring rule](https://github.com/nazeeh111/LIGHTCONE/commit/c95235aa420912adca0fa570a9bcaadd5e12074c), [first prediction and twins](https://github.com/nazeeh111/LIGHTCONE/commit/d66a9054368c7fcac88f85d3bac539d7949938a5) and [twin predictions](https://github.com/nazeeh111/LIGHTCONE/commit/06e2fcebb35443a7fa2e33358200941a77f1a8ed) precede the respective field checks. At each of two frequencies 113 and 3253 we checked ten positions, one of them the unprojected problem. All 60 comparisons were resolved. The [complex solver](../tools/periodic_oracle.py) uses translated reciprocal lattices, padded FFT multiplication and complex GMRES, with up to 40,500 complex scalar components per solve. In all 120 fields its largest truncated relative defect was below $4.91\times10^{-12}$. Enclosures recomputed from the emitted fields include the omitted terms. The checker shares the variational power theorem with the predictor. The numerical solves share no trial coefficients or mesh schedule inferred from them.

| New pair and saved fields | Predictions agreeing | Errors holding cutoff 2 fixed | Largest signed trial | Search CPU / elapsed, s | Challenge CPU / elapsed, s |
|---|---:|---:|---:|---:|---:|
| [Weave](../results/weave-fields.json) | 20/20 | 0 | 40 | 0.73 / 21.95 | 5.99 / 146.35 |
| [A](../results/twin-a-fields.json) | 20/20 | 12 | 40 | 0.40 / 12.43 | 7.98 / 182.61 |
| [B](../results/twin-b-fields.json) | 20/20 | 0 | 20 | 0.30 / 8.57 | 7.81 / 176.75 |

Holding cutoff 4 fixed also gets both continuum choices wrong in A and the other four continuum choices right. None of the requested independent upper bounds contradicted a predicted lower bound. At $K=3253$ the independently bounded nominal continuum difference lies in $[7.29825,7.29827]$ in A and $[-14.79791,-14.79789]$ in B. These are deterministic constructed cases. The repeated checks are correlated. The scores provide no generalization rate for new geometries.

Times are on the M4 under concurrent workloads. Search costs include numerical proposal and construction, challenge costs include the separate solves and per-point interval checks. They exclude import, checkpoint writes, protocol development and subsequent replays. The outputs differ in scope and precision. The challenger resolves individual powers tightly while the search needs only a sign and a lower bound across a whole family. The timings do not measure a matched-accuracy speed ratio. The constant coarse rule is much cheaper and just as successful on weave and B.

## Replay

Use Python 3.11 or later with just its standard library for the checks.

```sh
python3 tools/verify_twins.py
python3 tools/verify_atlas.py examples/twin-a.json results/twin-a.json --pattern 3253 --cutoff 3252
for name in weave twin-a twin-b
do
  python3 tools/verify_atlas_fields.py examples/$name.json results/$name.json results/$name-fields.json
done
```

To run the search and independent challenger again, use new paths with the engine dependencies installed.

```sh
./lc run examples/twin-a.json -o build/twin-a.json
python -m tools.atlas_fields examples/twin-a.json --save build/twin-a-fields.json
python3 tools/verify_atlas_fields.py examples/twin-a.json build/twin-a.json build/twin-a-fields.json
```

These results hold for this periodic Maxwell model. No conclusion about infinite free space, absorbing layers, conductors, experimental noise, or which open antenna to manufacture follows from this theorem.
