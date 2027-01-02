# How long can successive grids agree on the wrong design?

**An unbounded family of three-dimensional Maxwell comparisons**

For every positive integer $m$, there is a smooth pair of positive periodic dielectrics for which the first $m$ cubic Fourier discretizations containing the drive all prefer the same material, and the continuous equations prefer the other. Both preferences survive bounded, spatially varying real errors. One finite calculation checks all $m$.

The family also has a sharper transition. For one particular grid relative to the pattern frequency, the nominal ordering switches between pattern frequencies **178 and 179**. Very small, admissible changes to the two materials can favor either design at that relative grid size, throughout the family.

This result changes the material as the length of the misleading sequence grows. It does not exhibit failure of convergence on one fixed material. It concerns a comparison based on absorbed power. No conclusion here requires or implies a universal limit on electromagnetic simulation.

## 1. The family and the complete nominal answer

Start from [the periodic experiment](14-periodic.md). Keep the drive, loss 0.18 and slow spatial variations fixed. Replace the integer 113 in the two fast cosine terms by an integer $K\\ge113$. In a cube with side $2\\pi$, use

$$
\\begin{aligned}
 f &=0.12\\cos(x+z)-0.09\\cos(y+z),\\\\
 \\epsilon_L &= 4.96+f+1.45\\cos(Kx+y),\\\\
 \\epsilon_R &= 4.90+f+1.45\\cos(x+Ky+2z).
\\end{aligned}
$$

All nominal permittivities lie between 3.24 and 6.62 by the triangle inequality. These bounds are uniform in $K$. The magnitudes of the spatial derivatives grow with $K$. Let $N$ index the cubic Galerkin space of vector Fourier modes whose wave-vector coordinates have absolute value at most $N$. The drive fits from $N=2$ onward. Let $N=\\infty$ denote the full periodic equations.

**Theorem.** For the larger normalized dissipated power, the [integer certificate](../results/period-family.json) yields the following diagram.

| Spatial cutoff | $113\\le K\\le178$ | $K\\ge179$ | Robustness established |
|---|---|---|---|
| $2\\le N\\le K-2$ | Left | Left | Lead above 1.02 under the full error class |
| $N=K-1$ | Right | Left | Both preferences attainable with small constant errors |
| $N=K$ | Left | Left | Nominal lead above 0.3445 |
| $K+1\\le N\\le\\infty$ | Right | Right | Lead above 0.5859 under the full error class |

The full error class allows one arbitrary real permittivity offset function common to both designs with magnitude at most 0.02, and one independent function per design with magnitude at most 0.001. It leaves the positive loss fixed. At $N=K-1$, adding 0.001 to the left material and subtracting 0.001 from the right gives the left a lead above 0.0548. Reversing these offsets gives the right a lead above 0.0273. At $N=K$ the table makes no all-scale robustness claim for arbitrary spatial errors.

For the corollary in the opening paragraph choose $K\\ge\\max(113,m+3)$. The inclusive range from 2 to $K-2$ contains $K-3$ discretizations. Each chooses left, while the untruncated comparison chooses right. A stronger indistinguishability argument applies when $2N<K$. In that range multiplication by either fast cosine has zero projection between retained modes. Even exact knowledge of every entry of those coarse operators cannot reveal these two fast terms. An algorithm with access to the material law can look outside those operators.

This is an example of why length scales belong in a decision contract. [Heterogeneous multiscale Maxwell methods](https://arxiv.org/abs/1509.03172) and [localized numerical homogenization](https://epubs.siam.org/doi/abs/10.1137/19M1293818) already use fine-scale information to correct coarse descriptions. Our construction targets the sign of one observable across a family with sparse Fourier data. It does not require a homogenized material law.

## 2. A trial field whose frequencies move

For the loser use a real trial $u$ in the upper variational bound. For the winner use a real trial $v$ in the lower bound. With $r=b-H_{\\rm loser}u$, $h=H_{\\rm winner}v$, $g=0.18$ and $W=\\|u\\|^2+\\|v\\|^2$, the nominal lower bound on the advantage is

$$
2\\langle b,v\\rangle-gW-(\\|r\\|^2+\\|h\\|^2)/g .
$$

[The fixed-grid argument](14-periodic.md) proves this bound for any trials, including coverage of all intermediate grids if the trials fit in the smallest grid and the squared norms are evaluated on the largest one. The same proof permits the entire mode space as the largest grid.

Each Fourier label moves as $n(K)=pK+q$. Decode its coordinates at $K=113$ by balanced division, with remainders in $[-56,56]$. Distinct labels stay disjoint. The ordering of any two coordinates is fixed because their remainder difference has magnitude at most 112. This also applies to their negatives, and therefore to comparison with moving absolute cutoffs. The checker requires every shift by a material frequency to have a sum of remainders inside the same interval. Consequently multiplication, the drive and restriction to a cube have fixed incidence relations. A carry, changed support or coordinate collision invalidates this proof route.

Set $d=K/113$. For a low mode, keep the coefficient constant. For $p\\ne0$, continue a vector coefficient $X$ at scale 113 as

$$
 X(K)= d^{-1} n(K)c + d^{-2}e,\\qquad e=X-n(113)c.
$$

The scalar $c$ is selected by rounding a coordinate ratio in the integer trial representation. Its optimality is immaterial. The first part is longitudinal, so the curl-curl symbol annihilates it exactly. For the second part,

$$
 (|n(K)|^2I-n(K)n(K)^T)X(K)
 =d^{-2}(|n(K)|^2I-n(K)n(K)^T)e.
$$

Multiplication by $d^2$ now makes every trial and residual coefficient a polynomial of degree at most two. A fixed physical-component continuation without this separation could give an unbounded curl cost. The envelope can move to arbitrarily high wave numbers without storing the intervening modes.

## 3. Turn the entire tail into a quartic inequality

Reuse the rational common-error majorant from the fixed-grid proof, holding it constant on each scale interval. For the two separate error products use $2xy\\le c x^2+y^2/c$ with positive rational weights fixed throughout the interval. Every charge is then linear in the Gram entries of $(u,r,v,h)$ or the linear drive term. Denote the resulting guaranteed lead by $B(d)$. Then $d^4 B(d)$ is polynomial of degree at most four. The compact variable $z=1-1/d$ maps the full tail to $[0,1)$.

The [first checker](../tools/verify_family_scale.py) evaluates the scaled polynomial at $d=1,2,3,4,5$, reconstructs it exactly, and checks $d=6$ as a redundancy test. If its coefficients in ascending powers of $d-1$ are $a_j$, then

$$
 B(d)=\\sum_{j=0}^4 a_j z^j(1-z)^{4-j}.
$$

The Bernstein controls are $a_j/\\binom{4}{j}$. On the requested subinterval a rational de Casteljau restriction yields five controls. Their minimum is a valid lower bound, including at the compactified endpoint 1.

The [second calculation](../tools/symbolic_scale.py) constructs the polynomial coefficients of the moving fields and their full images directly. It scatters the material shifts, multiplies the Gram polynomials and changes variables by expansion. No frequency samples enter that calculation. Its resulting minimum must equal the first one **exactly**. The checks share the input parser and comparison theorem. The coefficient construction and positivity tests for the four by four matrix use separate implementations.

The [builder](../tools/scale_study.py) trains a sparse support, chooses an anchor inside a proposed interval, then refits the real trials. When an inequality fails, it tries shorter intervals. The near-tie at $N=K-1$ needs nine pieces for the nominal setting. The other statements take one each, for 20 pieces in total. The hardest numerical trial uses 192 signed wave vectors per field. The schedule tests the displayed transition. The proof excludes missed integer exceptions.

## 4. Scope of the check

The [Lean file](../proofs/Scale.lean) checks label ordering, collision exclusion, longitudinal cancellation in a cross component, the separate quadratic charge and the quartic control implication. The [earlier inequalities](../proofs/Periodic.lean) address the complementary power bounds. The full Hilbert-space argument, array implementations, reconstruction and case coverage are not a single formal Lean theorem. The mathematical result depends on the stated derivation and the exact computational checks.

The proof file is about 128 kB. A measured build cost 4.75 CPU seconds and 108.92 wall seconds. Replay by both coefficient routes cost another 1.93 CPU seconds and 49.75 wall seconds. The process footprint peaked at 83.2 MB. These figures exclude prior exploration, the Python environment and native toolchain setup. There is no claim of a speedup over an optimized homogenization or reciprocal-lattice method.

```sh
python3 tools/verify_family_scale.py examples/periodic.json results/period-family.json
python3 tools/verify_family_scale.py examples/periodic.json results/period-family.json --pattern 4019 --cutoff 4018
python -m tools.scale_study examples/periodic.json --save build/scales.json
```

The cutoff endpoints printed in the full table are labels at 113. The query form substitutes an actual pattern frequency into the checked range. Omit the cutoff for the continuum. A query returns conservative lower bounds rounded down, with one result per applicable scenario.

## 5. Further tests fixed before the complex-field calculation

At $(K,N)=(178,177)$ the right design should lead, and at $(179,178)$ the left should lead. The separate complex solver will also check the previously untrained pattern $K=4019$ at $N=4017,4018,4019,4020$ and without a physical cutoff. The nominal winners should be left, left, left, right and right. At $N=4018$ the individual ±0.001 shifts should demonstrate both preferences. These are tests of an implementation against a mathematical prediction.

A literal component array at cutoff 4018 would have 1,557,410,719,959 complex slots, just under 25 TB in complex binary64. That is a counting comparison. No such array should be built. The independent field computation exploits a translated reciprocal lattice, a substantially better numerical baseline than literal storage.
