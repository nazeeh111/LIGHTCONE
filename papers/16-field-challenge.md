# Separating a missing calculation from an undecidable preference

**Independent field checks and a fabrication-tolerance experiment**

The [prediction frozen in Git](https://github.com/nazeeh111/LIGHTCONE/blob/51226514a4ddc42ed895cb2cbd1b7e2a295c32c8/papers/14-periodic.md) called three consecutive changes of winner in a deliberately multiscale periodic medium. We challenged it in two ways. First, solve the complex field equations in another representation. Second, find actual admissible material changes that would invalidate a choice, or prove the choice for a more specific error class.

## A second computation

For one material let the three cosine wave vectors be the rows of a nonsingular integer matrix $D$. Starting with drive wave vector $k$, multiplication by the material can only move the wave vector to $k+jD$ with $j$ integral. This partitions Fourier space. Each of the four signed source vectors in this experiment generates a different translated lattice. The original representation uses a physical cutoff on the coordinates of $k+jD$. The [new solver](../tools/periodic_oracle.py) adds an independent phase cutoff on $j$ and solves the complex vector equation with GMRES.

We use phase coordinates from −6 to 6 along each of the three lattice directions and one additional layer per face for multiplication by the cosine law. Multiplication in phase space uses padded three-dimensional Fourier transforms. The uniform part of the operator has separate analytic inverses along and perpendicular to the wave vector. For the final comparison we remove the physical cutoff, keeping this finite phase calculation. Both materials then require 26,364 complex component slots each. The solver receives the two material laws and the drive. It never receives the earlier trial fields or predictions.

The finite numerical solution alone cannot validate the continuum claim. For each run we extract the real and negative imaginary parts as two new trials. Average inversion partners, retain large coefficients, quantize on a lattice of step $2^{-58}$ and bound each power **separately**. The [independent replay](../tools/verify_oracle.py) checks omitted components by exact convolution on physical wave vectors. Its proof uses the same variational identities and integer gather code as [the first experiment](14-periodic.md). The two numerical methods are independent. The mathematical foundation and part of the checker are shared.

| Cutoff | Left power, simulated | Right power, simulated | Enclosure of right minus left | Higher power |
|---|---:|---:|---|---|
| 111 | 13.178246 | 10.186445 | [−2.991801, −2.991800] | Left |
| 112 | 9.930363 | 9.942849 | [0.01248631, 0.01248633] | Right |
| 113 | 10.316273 | 9.942764 | [−0.373509, −0.373508] | Left |
| 114 | 7.027518 | 9.794247 | [2.766728, 2.766731] | Right |
| Continuum | 6.907402 | 8.833704 | [1.92630229, 1.92630284] | Right |

All five intervals exclude zero. The [field evidence](../results/periodic-fields.json) contains signed coefficients and measured solve costs. The truncated complex residual and the agreement of heating with input power are floating-point checks. The enclosures use exact arithmetic after quantizing the trials. A reciprocal-lattice solve is an effective competitor for this particular three-cosine model. It obtains much more accurate individual powers than the first comparison needed. No general speed advantage is claimed.

![The two nominal loss density slices and the power gap through all three switches](../docs/resolution.png)

The fields show a one by 0.625 radian patch of each periodic cell at zero depth coordinate. Color encodes local loss density. The numbers compare volume averages from the independent calculation. The continuum row uses its finite trial field for visualization. The decision covers the full equations.

## Did uncertainty defeat the algorithm?

For arbitrary spatial material errors, the first test left two cutoffs unresolved. Here we ask a narrower physical question. Suppose the offset is constant in space for each material, with a common process error $0.02a$ and independent contributions $0.001d_A,0.001d_B$. Each of $a,d_A,d_B$ lies in $[-t,t]$. Full tolerance is $t=1$.

For fixed real trial fields $u,v$, the previous lower bound on the difference is

$$
 2\\langle b,v\\rangle-g(\\|u\\|^2+\\|v\\|^2)-
 \\frac{\\|r+\\delta_A u\\|^2+\\|h-\\delta_B v\\|^2}{g},
$$

where $r=b-H_Au$, $h=H_Bv$ and the offsets are $\\delta_i=0.02a+0.001d_i$. This is a concave quadratic function of the three scalar errors. Every point in a box is a convex combination of its vertices, so the minimum occurs at a vertex. The [solver](../lightcone/offsets.py) can refit trials at an adverse corner and use them over a whole box. The [checker](../tools/verify_offsets.py) reconstructs the residuals, substitutes every corner directly and verifies exact coverage.

**At 112 the sign genuinely changes.** The nominal right lead is small. It stays positive throughout the entire cube at $t=0.0928$. At $t=0.0929$, set $(a,d_A,d_B)=(-t,t,-t)$, with A denoting left and B right. The left material wins. The actual permittivity offsets are −0.0017651 and −0.0019509. Thus the infimum scale at which the original preference can be reversed lies in **[0.0928, 0.0929]**. This is a [strict sign test](../results/bias-112.json), independent of the requested lead of 0.1. It also defeats any universal ranking at this cutoff under the larger spatial error class.

**At 113 the constant-error model has a stable winner.** Two sets of trials cover the common ranges [−1,0] and [0,1] with the full independent offsets in both. The left lead is [at least 0.16655](../results/bias-113.json), greater than 0.1. The result for arbitrary spatial variation at this cutoff is still unresolved. No experimental data indicate which class better represents fabrication. A claim about an actual device requires an error model supported by measurements.

For the continuous equations, the original right lead above 0.1244 holds even under the larger uncertainty class. The apparently stable left lead at 113 gives the wrong recommendation for that target. Numerical accuracy on the chosen grid, robustness to material error and adequacy of the grid are three distinct questions.

## Recheck

```sh
python3 tools/verify_oracle.py examples/periodic.json results/periodic-fields.json
python3 tools/verify.py results/bias-112.json
python3 tools/verify.py results/bias-113.json
python -m tools.periodic_oracle examples/periodic.json --radius 6 --save build/periodic-fields.json
python -m tools.offset_study examples/periodic.json results/cutoffs.json --output build
```

The two bias files carry embedded questions with their respective physical cutoffs. For a separately supplied input, set the cutoff in a copy of the experiment and pass its filename with the verifier's `--world` flag. [The automated tests](../tests/test_offsets.py) perform this binding and deliberately damage coefficients, intervals, coverage and bias coordinates.
