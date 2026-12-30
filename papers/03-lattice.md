# A local certificate for an unscreened thermal lattice with unknown remote losses

LIGHTCONE technical report 3 · Mathematical method and numerical experiment · December 2026

## Abstract

A single observation of a three-dimensional elliptic equation normally depends on the whole domain. We give a protocol that can certify that observation while leaving part of the operator unspecified. It uses infinite cubic lattice Green functions, grounded images, a reduced system on the known sinks and a cancellation bound on the omitted environment. For two point sources and two known losses on a finite 1,000,000³ grid, the certificate bounds the probe temperature by 0.4008170808 ± 0.0000000174 in lattice units. An entire 150,000-cell-wide slab may take arbitrary nonnegative diagonal losses. We obtain this result without storing the box. The problem is deliberately sparse. It does not represent a generic run on a trillion triangles, resolve a continuum limit or compute a field at all 10¹⁸ sites.

## The question

Let Ω be the integer sites in a rectangular box with side counts N₁, N₂ and N₃. Its immediate exterior neighbours are held at zero. Set

    (D u)(x) = 6u(x) − ∑ u(y),     y one step from x.
    (D + m + z) u = f.

The coefficient m is known, diagonal, nonnegative and supported on a finite set S. The coefficient z can be **any** finite nonnegative diagonal on the declared zones and is zero elsewhere. It can overlap sources and known sinks. The source f is a signed sum of point loads. We request one interior value u(p) with absolute tolerance τ. This is a grounded resistor or thermal network with unit face conductances in nondimensional units. The finite operator is positive definite by the sum of squared edge differences to ground. At m = z = 0 it has no uniform mass gap as the domain grows.

Work on lattice Green functions and return probabilities provides the starting point. See [Guttmann, Lattice Green functions in all dimensions](https://arxiv.org/abs/1004.1435). The concrete contribution evaluated here combines an eight-state exact recurrence, tail enclosures, optional images and a bound for arbitrary exterior losses in one checkable sensor query. We make no priority claim for the individual identities.

## 1. Reduce to a finite witness

Let G be the positive fundamental solution of D on the infinite cubic lattice, decaying at infinity. Propose rational temperatures a at the known sinks. Form q = f − ma. Add a reflected copy of opposite sign across any chosen immediate exterior plane. Choose at most one of the two planes on each axis. Repeat for each chosen axis, including images of earlier images. The result is a finite list of signed point loads Q. A point with coordinate i is reflected to −2−i or 2N−i. All images are exterior.

    v(x) = ∑ Qⱼ G(x−xⱼ).

The trial satisfies Dv = q throughout Ω. By reflection v vanishes identically on each selected plane. On all remaining exterior neighbours and every site of every unknown zone suppose |v| ≤ B. At known sink sites suppose |a−v| ≤ C. Then

    |u(x)−v(x)| ≤ max(B,C)  throughout Ω.

**Proof.** Set e = u−v. In the interior, (D + m + z)e = m(a−v) − zv. Its right-hand side has magnitude bounded by (m+z) max(B,C). On exterior neighbours |e| ≤ B. Compare both e and −e with the constant max(B,C). The discrete maximum principle applies even where m+z vanishes. A strictly positive interior maximum in a zero-loss component would propagate to all its neighbours until reaching a strict row or the exterior, a contradiction. Equivalently add an arbitrarily small positive multiple of the strict barrier (i+1)(N−i)/2 along one axis. Its discrete second difference is one, with additional nonnegative contributions at transverse walls. This also proves uniqueness. ∎

This proof accommodates a poor predictor or a different computational device. Accuracy depends on the *checked defect*, without multiplying it by the largest sink conductance. In the fast proposal, evaluate the imaged Green matrix at just the sinks and solve (I + G_SS m)a = G_SF f, where F denotes the driven sites. Round this candidate to multiples of 2⁻⁵⁶. The certificate verifier never solves this linear system. It can accept any proposed dyadic vector satisfying the same test.

## 2. Green function and a short-time recurrence

For t ≥ 0 define the one-dimensional heat kernel

    Hₙ(t) = (1/π) ∫₀^π exp[−2t(1−cos θ)] cos(nθ) dθ
          = exp(−2t) ∑_{j≥0} t^(2j+n) / [j! (j+n)!],   n ≥ 0.

Expanding exp(t exp(iθ)) exp(t exp(−iθ)) and taking one Fourier coefficient gives the series. In particular Hₙ ≥ 0 and Hₙ ≤ H₀ ≤ 1. With r the three absolute offsets, the integral of the product of the three heat kernels over positive t is G(r). Indeed the factors solve the independent one-dimensional heat equations and start at a unit impulse. Integrating their time derivative yields DG = δ. Convergence, the limit at infinity and decay in space follow from the bounds in Section 4.

Write Yₙ = exp(2t) Hₙ and E = t d/dt. The series gives E Yₙ = nYₙ + 2tYₙ₊₁ and E Yₙ₊₁ = 2tYₙ − (n+1)Yₙ₊₁. For a three-bit mask s set

    A(s,k) = k! [t^k] ∏ᵢ Y_{rᵢ+sᵢ}(t),
    c(s)   = ∑ᵢ (rᵢ if sᵢ=0, else −rᵢ−1).

At d = ∑rᵢ only A(0,d) = d! / ∏rᵢ! is nonzero. All lower orders vanish. For k > d the product rule gives

    (k−c(s)) A(s,k) = 2k ∑ᵢ A(s xor 2ⁱ,k−1).

All divisors are positive. A(0,k) counts k-step paths from the origin to r. The runtime evaluates four masks of the appropriate parity per order with exact divisibility checks. The verifier instead interleaves k−j steps in the plane with j steps along the third axis. Under (x,y) ↦ (x+y,x−y), a planar step changes these two coordinates by independent signs. The planar count for h steps is the product of the binomial coefficients with lower indices (h+x+y)/2 and (h+x−y)/2. Multiply by the binomial coefficient for the axial signed walk and the number of ways to place its steps. Invalid indices give zero.

Let J have a Poisson distribution with mean λ = 6T, T = 64. Termwise integration of nonnegative coefficients on [0,T] gives

    G_early = (1/6) E [∑_{0≤k<J} A(0,k)/6^k].

Use N = 640 and exact unnormalized weights wⱼ = N! λʲ / j! through order N. Set W = ∑_{j=0}^N wⱼ. The omitted mass is at most δ = ceil(w_N λ/(N+1−λ)) by the decreasing geometric ratio. Let U be the unnormalized weighted sum including the factor 1/6 through J = N. Each walk probability lies in [0,1]. The omitted numerator is at most ∑_{j>N} j wⱼ/6 = T ∑_{j≥N} wⱼ ≤ T(w_N + δ). Hence

    U/(W+δ) ≤ G_early ≤ [U + T(w_N+δ)]/W.

## 3. Bound the infinite time interval

Put s = sin(θ/2). The heat kernel is (2/π) times the integral from 0 to 1 of exp(−4ts²) Tₙ(1−2s²)/sqrt(1−s²), where Tₙ is the Chebyshev polynomial. For K = 18 define

    Pₙ(x) = Tₙ(1−2x) ∑_{j=0}^{K−1} binom(2j,j) xʲ / 4ʲ.
    bₙₖ   = [xᵏ]Pₙ(x) (2k−1)!! / (8T)ᵏ,
    Lₙ(u) = ∑ₖ bₙₖ uᵏ,     C(t) = 1/(2 sqrt(πt)).

The double factorial is the product of the odd integers through 2k−1 and equals one at k = 0. Replacing the polynomial factor and integrating the Gaussian moments over [0,∞) gives C(t) Lₙ(T/t). For every t ≥ T, the error divided by C(t) is bounded by

    εₙ = 2(2K−1)!!/(8T)^K + 4 sqrt(T) a² + 2a ∑ₖ |bₙₖ| 2ᵏ,
    a = (3/8)^T.

On s² ≤ 1/2 the binomial remainder has magnitude at most 2s^(2K) since its coefficients are bounded by one and |Tₙ| ≤ 1 there. Integrating this monomial gives the first term. On s² > 1/2 the true integral is at most exp(−2t), by integrating the full arcsine weight. Divide by C(t), use π < 4 and monotonicity of sqrt(t) exp(−2t). For the added polynomial tail, reserve half the Gaussian as exp(−t) and integrate the other half against absolute coefficients. Its normalized moments grow by sqrt(2) 2ᵏ. Finally exp(−T) < a since exp(1) > 8/3.

Section 4 gives Hₙ/C ≤ π/2 < 2. The normalized product error is at most E = ∏ᵢ(2 + εᵢ) − 8 by expanding around the true factors. If the coefficients of ∏ᵢ Lᵢ are dₖ, then

    G_late ∈ [∑ dₖ/(2k+1) ± E] / [4 sqrt(T) π^(3/2)].

Intersect with the nonnegative half-line. All bounds use rationals, integer square roots and an enclosure of π at 50 decimal places. The independent verifier derives that enclosure from Machin's formula and alternating arctangent series. The two implementations also construct Chebyshev coefficients differently. For offsets at most 32 along every axis, add the early and late intervals and round outwards to units of 2⁻⁷². Longer offsets use the conservative interval in Section 4.

## 4. Charge cancellation far from the edited region

For 0 ≤ θ ≤ π, sin(θ/2) ≥ θ/π. The integral for H₀ gives Hₙ ≤ sqrt(π)/(4 sqrt(t)) < 1/(2 sqrt(t)). Let h = exp(−4t sin²(θ/2)). The slope g = −h′ = 2t sin θ h is nonnegative and unimodal. Its derivative changes sign exactly once, by the sign of cos θ − 2t sin² θ. With u = 2 sqrt(t) sin(θ/2), g ≤ 2 sqrt(t) u exp(−u²) ≤ sqrt(t). Twice integrating by parts gives

    Hₙ ≤ 2 sqrt(t)/(π n²)    for n ≥ 1.

The two endpoint slopes vanish and the total variation of h′ is twice the maximum of g. If one offset is at least r ≥ 1, use this estimate on that axis and the Gaussian estimates on the others up to t = r². The early integral is at most 1/(3r). The remaining integral of 1/(8t^(3/2)) is 1/(4r). Thus G ≤ 7/(12r). Even at zero, integrating the bound 1 up to time one, then the Gaussian bound, gives G ≤ 5/4.

**One-step variation.** Consider two neighbouring source positions. The difference of the one-dimensional factors on the changed axis has magnitude at most 1 and at most π/(8t) ≤ 1/(2t). This follows from |1−exp(iθ)| ≤ θ and the same Gaussian integral. When the changed axis is the separated one, its absolute Fourier indices are at least r. Integrating the periodic function (1−exp(iθ)) h twice by parts gives the additional bound 3/r². Indeed the mean absolute second derivative is at most

    (∫₀^π θ |h″| dθ + 2∫₀^π |h′| dθ + ∫₀^π h dθ) / π
    ≤ (1 + 2π/e + 2 + π)/π < 3.

For the first term, split at the maximum of g and integrate by parts. Its value is at most 2 max(θg) + 1, and θg ≤ π u² exp(−u²) ≤ π/e. If an unchanged axis supplies the separation, use its 2 sqrt(t)/(π r²) bound instead. In either case the product difference is bounded by 3/r² up to time one, by 3/(4r²t) from 1 to r², then by 1/(8t²). Integration yields a bound no larger than

    L(r) = [4 + 2 bit_length(r)] / r².

Here bit_length is the number of binary digits of a positive integer. This is a coarse integer upper bound for the integrated logarithm. It permits a fully rational wall test.

Enclose the loads including images in a rectangular hull. If the hull and an exterior region have Chebyshev separation r ≥ 1, a single axis separates every pair by at least r. Choose an integer anchor b at the hull midpoint. Walk from b to each load within the hull. The resulting bound, valid simultaneously over the whole region, is

    |v| ≤ |∑ Qⱼ| 7/(12r) + L(r) ∑ |Qⱼ| ‖xⱼ−b‖₁.

A grounded image makes the total charge zero. This removes the leading 1/r term from the bound. Also compute the direct absolute sum using the individual point-to-region distances and take the smaller. If the hull intersects the region, use the latter alone. Region endpoints are inclusive in these formulas. The input uses half-open integer boxes.

## 5. Verification and limits

At each sink form the midpoint potential with its near-kernel and distant-kernel radii. Bound C by the sum of the maximum midpoint defect and the two maximum radii. At the probe add its two radii to max(B,C). This separates integral error from unresolved long interactions and the exterior uncertainty. The final comparison is rational. An unsuccessful enclosure says that this proof does not resolve the requested accuracy.

The [example](../examples/bulk.json) has sources 6 and 1, point losses 5 and 17, and a probe one grid step above the lowest active layer. The first proposal, without images, fails. Reflecting across the lower z wall gives a radius of 1.73455 × 10⁻⁸ or less. The same wall estimate without cancellation exceeds 2.57 × 10⁻⁵. Unknown loss can be placed anywhere in the declared slab, including at every one of its 150,000 × 1,000,000 × 1,000,000 sites. The result concerns only the stated discrete unit-conductance law. A heat source added to that slab, a modified face conductivity or an active gain invalidates this argument.

Run the [engine](../lightcone/lattice.py), the [independent checker](../tools/verify_lattice.py) and [materialized comparisons](../tools/lattice_bench.py). The [Lean lemmas](../proofs/Lattice.lean) mechanize the rational maximum-principle comparison under its stated hypotheses, overlapping losses and the neutral rebasing argument. They do not formalize the Fourier analysis or implementation. The primary [witness](../results/bulk-proof.json) and [measurements](../results/bulk.json) can be checked without constructing Ω.

## 6. A decision under uncertainty

Place a budget of 65 units on the two known sinks. Give each at least one integer unit. Minimize the probe temperature for the same sources, grounded faces and remote slab. Each of the 64 possible splits receives its own radius. The [independent budget check](../tools/verify_budget.py) recomputes the bounds for all candidates from the [dyadic witnesses](../results/cooling.json). Allocating **45 to the first sink and 20 to the second** gives an upper endpoint below the lower endpoint for every other split. The closest competitor is 44 and 21. The gap exceeds 9.82 × 10⁻⁷. Since the intervals cover every allowed remote field, the ordering survives even if a different remote field is chosen for each comparison. Bringing the slab edge from x = 850,000 to x = 700,000 makes the original probe certificate inconclusive at the requested tolerance. No invariance is claimed for that case.

The separate 64 by 64 parameter grid in the [benchmark](../tools/lattice_bench.py) has no fixed sum. All 4,096 candidates met the requested tolerance. A warm sweep took 364.95 s elapsed and 7.87 process CPU seconds. One cold query took 6.63 s elapsed and 0.177 process CPU seconds before verification. The independent checker used 97.59 s elapsed and 2.27 process CPU seconds in that run. These measurements exclude importing Python and numerical packages. On six much smaller boxes we explicitly assembled the grounded sparse matrix including a reproducibly random loss in the unknown slab. All six numerical solutions fell inside their enclosures. All six requested tighter accuracies than the computed bounds could establish. On small boxes a full solve is preferable. The implicit method serves large volumes with few localized interactions. There is no throughput comparison to a full solve of 10¹⁸ cells.
