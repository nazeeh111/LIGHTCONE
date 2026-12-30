# What wins inside the 12-group family?

This is a conditional numerical statement about a finite set of stored systems. At the binary64 Green operators identified in [the run](../results/antenna.json), define an objective using the exact solution of each active principal system, the recorded port weights, the real constant π and the decimal constants in [the checker](../tools/verify_projection.py). The family starts with the layout in [the discovery record](../results/discovery.json) under `family.base`. Each of 12 bits independently sets a group of reflected tiles to conducting or empty. A shared edge conducts if any incident tile conducts.

[The ranking record](../results/family-certificate.json) gives an interval for every assignment. The upper bound for code 1046 is less than 73.58003715. Every other lower bound exceeds 73.63146206. Among these 4,096 assignments the margin exceeds 0.05142491 under the assumptions below. Choosing a different board, objective, control set or grid invalidates this decision. Neither the continuous-frequency optimum nor the global optimum of all 119 eligible tile groups follows.

## Proof route

Realify complex vectors by stacking real and imaginary components. The norm used below is the maximum absolute real coordinate. A complex matrix then has row sums of |Re|+|Im|. All approximate inverses and currents are candidates that the checker is allowed to reject.

1. Partition edges into 731 permanent constraints, 186 optional constraints and the two folded port representatives. Copy the applicable binary64 entries exactly. Keep the far observation as another row. The app and tree code do not participate in this operation.
2. For the permanent block A and rectangular right side B compute X ≈ −A⁻¹B. Check an inverse witness R by bounding d ≥ ‖I−RA‖∞ < 1 as in [the point certificate](certificates.md). Compute an enclosure of W = R(AX+B). With e = X_exact − X, e = −W + (I−RA)e. The correction −W therefore leaves error at most d‖W‖∞/(1−d) in each column, plus the error enclosing W. Form an interval around D + CX − CW, including that remaining correction. Here C and D map the permanent and input currents into the optional rows, port and far probe.
3. Visit all 4,096 active subsets independently. For a central submatrix K, interval radius matrix U and a new inverse witness R, use d = bound(‖I−RK‖∞) + ‖R‖∞ maxᵢ Σⱼ 2Uᵢⱼ. Both components have the same absolute radius. Reject d ≥ 1/2. For the raw port drive p and any proposed current j, directly enclose the residual of the exact uncertain rows applied to (j,p). If the maximum coordinate is bounded by r, the current error is at most ‖R‖∞r/(1−d). Apply that same bound to the two port rows and the far probe using their own interval row sums. The zero-active case requires no inverse.
4. Propagate the resulting rectangles through the nonlinear observations with rational arithmetic. For every assignment sum five interval endpoints as rationals, round outwards and compare the winner's upper endpoint with the smallest other lower endpoint. The checker discards no competing leaf according to its estimated score.

## Enclosing signed products

[The product kernel](../src/product.cpp) bounds cancellation in C + AB without trusting matrix multiplication by a numerical library. Scale A and B separately by powers of two such that scalar components have magnitude below b = 2⁴⁵. Write x = h + r where h truncates toward zero, |r| < 1 and l = trunc(br). Approximate xy by the high-high term and the two high-low terms. The omitted product of tails has magnitude at most one. The other two component errors are at most one each since |h| < b and |r−l/b| ≤ 1/b. One complex output component has 2k real products, so 6k covers the dropped terms. Accumulate in signed 128-bit integers, truncating the sum of the low products once and the scaled additive operand once. Allow four additional scaled units before the final conversion to binary64.

The contracted length k is at most 4,096. Absolute high and low sums are below 2¹⁰⁵ and 2¹⁰⁶ respectively. The scaled additive value must have magnitude below 2¹²⁰. Exponents outside the implemented range cause rejection. The central output includes an eight-unit-roundoff-style allowance using eight times binary64 epsilon times the larger component magnitude. The small product step is also tested against exact rational dot products, including cancellation.

The Python layer propagates nonnegative error terms with a factor 1+10⁻¹⁰ plus 10⁻²⁸⁰ at each bound stage. The intended maximum accumulation depth is 131,072. For binary64 operations with unit roundoff 2⁻⁵³, its standard gamma bound is less than 1.46 × 10⁻¹¹. This assumes ordinary binary64 operands and multiply-add or separate binary64 operations, gradual underflow or errors below the additive allowance, round-to-nearest conversion, correct compiler behavior, and no low-precision BLAS substitution. The raw binary64 archive and its associated hashes form a trusted input. The proof does not establish how those entries relate to a continuum solution.

## Scope of mechanization

[The Lean statements](../proofs/Ranking.lean) check the split-product remainder inequality under the scaling hypotheses, a perturbation inequality and the implication from covering, separated intervals to strict ranking. [Projection.lean](../proofs/Projection.lean) checks the row bound and contraction argument. These are mathematical lemmas. They do not formally connect the C++ and Python implementations to the hypotheses or verify compiler output. The numerical record is an independently checkable enclosure, conditional on the stated arithmetic model.


## Port provenance

The original cold log and the first full ranking record predate an explicit port field. A [separate reconstruction](../results/port-witness.json) records the binary64 weights at indices 991 and 1023. They are `0x1.0000000000001p+1` and `0x1.6a09e667f3bcdp+0`. The first is one step above 2 because it comes from the product of two rounded square roots. Both point certificates were rerun with these explicit values. Legacy records without a port use this exact pair. New records with a different port are rejected.
