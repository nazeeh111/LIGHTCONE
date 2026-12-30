# When a converging mesh solves the wrong material

LIGHTCONE technical report 4 · A continuum observation and derivative certificate · December 2026

## Abstract

Point sampling can erase small-scale structure. We specify the coefficients of a continuous elliptic equation analytically and bound a sensor and its material derivative with finite rational tests. On a deliberately aliased example, the finest of four nested finite-difference problems has 3,856,863 unknowns and an absolute maximum residual below 7.2 × 10⁻¹¹. Its sensor differs by about 1.19% from the continuum result. An adaptive series of 43 terms encloses the requested point with radius 6.95 × 10⁻¹¹. The experiment also shows why differentiating an optimization of the observation can be unsafe. A forcing term that vanishes at the sensor contributes to the requested derivative.

## Problem and prior work

On the rectangular box with side lengths Lᵢ, set tᵢ = xᵢ / Lᵢ. Prescribe zero Dirichlet values and positive constant diagonal conductivity K. Let sₖ(t) = ∏ sin(π kᵢ tᵢ) with strictly positive integer indices. Let cₕ(t) = ∏ cos(π hᵢ tᵢ) with nonnegative indices. Solve

    −div(K grad u) + (a + ∑ bₕ cₕ) u = ∑ fₖ sₖ.

The inputs are finite rational descriptions. Encode noninteger values as quoted decimal strings or fractions. Bare JSON decimals are rejected to prevent rounding a probe onto a node before checking. The quantity is u(p) in relative coordinates or its derivative with respect to a cosine amplitude. The source and coefficients are exact descriptions of this continuum problem. Converting a measured field to these data needs its own error budget.

[Adaptive Fourier-Galerkin methods](https://arxiv.org/abs/1201.5648) and [dynamic marking](https://arxiv.org/abs/1511.00233) motivate selecting new basis functions by residual. Here the special structure is a sparse, signed shift graph, an observation-dependent invariant subspace and an a posteriori coefficient-sum bound. This implementation does not require quadrature, a sampled coefficient field, or a dense box of modes through the largest index.

## 1. A certificate for an infinite system

The diagonal D has entries dₖ = a + π² ∑ Kᵢ kᵢ²/Lᵢ². Denote by B multiplication by the nonconstant coefficient terms. Each cosine times a sine is the average of the sum and difference sine shifts. A negative index changes the sign. A zero index gives the zero function. In three dimensions this yields at most eight outputs per input pair, including multiplicities. In the absolute coefficient sum norm, ‖B‖ ≤ β = ∑|bₕ| by the triangle inequality. Absorb constant terms into a.

Let α be a rational lower bound on min dₖ obtained using a lower bound for π. Require δ = α−β > 0. Then D⁻¹ B has norm at most β/α < 1. The geometric inverse series converges and ‖(D+B)⁻¹‖ ≤ 1/δ. In particular the coefficients of u are absolutely summable. Since Du = f−Bu, their sum weighted by the Laplace eigenvalues is finite too. The represented function solves the equation with the stated boundary data and its value at any point has magnitude at most its coefficient norm. Positivity of the lowest quadratic-form bound gives uniqueness.

For an arbitrary finite vector v supplied as hexadecimal binary64 numbers, evaluate r = (D+B)v−f. The support of r lies in the union of the input, retained modes and their first shifts. This **finite** set covers the residual in the **infinite** system. With S the retained set, define

    E_num  = (α/δ) ∑_{k in S}     |rₖ| / dₖ,
    E_disc = (α/δ) ∑_{k outside S} |rₖ| / dₖ.

Since u−v = −(I+D⁻¹B)⁻¹ D⁻¹r, the two contributions together bound the point error before evaluating sₖ(p). Off-support residual covers all omitted modes, including their possible feedback. For each component bound the numerator by the larger endpoint magnitude and the denominator from below. The checker obtains a 36-decimal bracket for π by two alternating arctangent series and Machin's identity. Nonnegative quotients round up to multiples of 10⁻²⁸. This arithmetic precision can become a limit for tighter tolerances.

For a rational probe, reduce the arguments to the first quadrant. Use exact signs and zeros on integer half-periods. Else use the sine polynomial through degree 39 at the lower endpoint of π and truncate to 25 decimal places. The alternating remainder and argument perturbation together are below 10⁻²⁵. Project the result to [0,1] before restoring signs. Each absolute error is at most 2 × 10⁻²⁵. Telescoping the three-factor product adds at most 6 × 10⁻²⁵ ∑|vₖ|, with zero charge for fully exact factors. The final radius includes this observation term. The standard-library verifier enumerates all eight shifts even for a zero component and evaluates the trigonometric polynomial by a separate expression.

## 2. A derivative can see a hidden source

If pᵢ has reduced denominator d and every nonzero cosine amplitude shifts the ith component by a multiple of d, the subspace with kᵢ divisible by d is invariant under B, D⁻¹ and the inverse series. Every mode in that subspace is zero at p. An entire source component in that subspace may be deleted when evaluating u(p). The bound in Section 1 then concerns the solution with these invisible components removed. The original solution has the same value at the probe, though its field may be very different.

For the derivative with respect to bₕ, set C to multiplication by cₕ. The tangent w satisfies (D+B)w = −Cu. The present test can safely discard a source sector when **the derivative shift also preserves its node**. This condition is sufficient. Other cancellations can also remove a contribution, for example when every surviving shifted term vanishes on a different axis. Apply the first test to v, then to a candidate z for w with right-hand side −Cv. An additional (E_num + E_disc)/δ bounds the use of v in place of u because ‖C‖ ≤ 1. This separates the tangent algebra and tail errors while preserving their provenance.

A new query first rechecks the prior vector. If the new bound fails, the proposal may reuse a factorization only when the operator and kept index set agree. Otherwise an unconstrained sparse LU solve proposes coefficients. Missing neighbours are added in order of decreasing preconditioned residual, with a target of 80% of the current frontier mass and a growth cap. An exhausted mode budget or attainable precision can leave an unresolved result. A failed dominance test raises ArithmeticError in Python. The CLI reports this as unresolved and exits with code 2.

## 3. Uncertainty outside the computation

The continuum scope concerns the equation as supplied. To request a physical result supply a source error bound dF in sine coefficient sum, a reaction error bound da in cosine coefficient sum, and additive measurement and model bounds for the requested quantity. Require da < δ. Let U = ∑|fₖ|/δ using the full source **before** dropping invisible modes. Let γ = δ−da. Subtract the two equations. Additional error terms are dF/γ and da U/γ. The corresponding tangent contributions are dF/γ² and (da U/γ + da U/δ)/γ if the perturbations are held fixed while differentiating. A parameter-dependent perturbation requires an extra derivative bound and is outside the contract. Add the user-supplied measurement and model bounds. A missing contribution prevents a physical certificate. Certificates in physical scope are conditional on these input bounds, which are illustrative here.

## 4. Test designed to fail

The [input](../examples/crystal.json) uses L = (1, 3/2, 1), K = (1, 6/5, 3/4), a = 6 and three cosine terms. The fastest has amplitude 1/3 at (4096,0,0). The source has amplitudes 10, −1 and 50 at (1,1,1), (3,3,1) and (2,1,1). The probe is (1/2, 2/5, 1/3). The large even-x drive is invisible for this value. Changing its amplitude from 50 to 5000 passes by rechecking the same witness. Changing the first amplitude to 9 requires fresh coefficients and reuses the existing factorization. Differentiating in the (1,0,0) direction brings the even drive back.

| Question | Modes | Center | Radius |
|---|---:|---:|---:|
| Point | 43 | 0.2934529030497218 | 6.946 × 10⁻¹¹ |
| Derivative, new odd harmonic | 81 | −0.009365137228692848 | 2.108 × 10⁻¹¹ |
| Physical point, illustrative assumptions | 6 | 0.29345594503044226 | 3.540 × 10⁻⁴ |

Radii in this table are rounded up to the displayed precision. A centered perturbation of size 10⁻⁴, using point enclosures below 10⁻¹³, differed from the derivative center by 2.98 × 10⁻¹². This compares centers only. Dividing the two point radii by the span gives a combined uncertainty near 9.14 × 10⁻¹⁰ before accounting for the secant approximation. The calculation under physical assumptions resolved a tolerance of 4 × 10⁻⁴ and declined 10⁻¹⁰. The [exact value witness](../results/crystal-proof.json), [derivative witness](../results/tangent-proof.json) and [timings](../results/crystal.json) are available.

| x intervals | Interior unknowns | Grid probe | After second-order extrapolation |
|---:|---:|---:|---:|
| 16 | 6,555 | 0.290469199 | — |
| 32 | 56,823 | 0.290080620 | 0.289951094 |
| 64 | 472,815 | 0.289983499 | 0.289951126 |
| 128 | 3,856,863 | 0.289959221 | 0.289951128 |

Each nodal x coordinate j/N gives cos(4096πj/N) = 1 on these meshes. The algorithm solves a different sampled material with the fast term replaced by an added constant. A separate series solve of exactly that aliased law gives 0.2899511279643. The last extrapolate is within 1.3 × 10⁻¹⁰ of this wrong center and 0.00350 away from the desired center. The comparison diagnoses a failure mode of nodal sampling. A cell average, an incommensurate grid or adequate resolution would change this comparison. It is not a general speed test against finite differences.

## Reproduction and limits

Run [the benchmark](../tools/spectral_bench.py) and [the independent verifier](../tools/verify_spectral.py). [Lean](../proofs/Spectral.lean) checks the scalar tail inequalities, the perturbation inequality and the divisibility of signed shifts. Fourier convergence, the solver, the checker implementation and its connection to Lean remain mathematical or implementation assumptions. This route applies to the stated cosine reaction field, constant diagonal conductivity and rectangular grounded domain. It gives no continuum certificate for the electromagnetic antenna.
