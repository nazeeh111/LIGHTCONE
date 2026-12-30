# Compiling alternative futures and checking the winner

LIGHTCONE technical report 2 · Numerical experiments and a finite decision proof · December 2026

## Abstract

A scientist may need the best member of a finite design family, a reliable screen, or the first counterexample to a proposed rule. These queries require different work. We study 4,096 microwave layouts and compare three forms of reuse. A program of conditional eliminations shares work across related geometries. A matrix-valued rational model proposes frequencies to check. An independent interval calculation evaluates only enough nonnegative terms to reject each losing design. We establish a strict minimum of a five-frequency objective on stored binary64 operators. A denser test changes the preferred layout and identifies a rejected specification on 29 layouts that passed at all five design points.

## 1. The physical object

The [surface compiler](01-surface.md) gives an environment projected onto 2,016 independent electrical edges and a co-polar observation. Starting from the released PNGF layout, a search for paired changes selects twelve independently controlled reflected tile groups. Their locations are in [the family description](../examples/band.json). After removing all twelve groups there are 731 fixed metal constraints and 186 potentially switched edges. The candidate pool was chosen using the original five frequencies. Comparisons within this pool do not cover unselected layouts.

At a frequency g, augment the projected matrix with the drive and far-field observation. Eliminate permanent metal by forming a Schur complement. The retained matrix M has order 188. For each optional edge i record its nonempty set Cᵢ of incident switch groups. If X is the set of groups set to metal, the active set is I = {i | Cᵢ intersects X}. For a nonempty I,

    jᵢ = −M_II⁻¹ M_Id
    y = M_Od + M_OI jᵢ.

Here d is the drive coordinate, O denotes the two observation rows, and jᵢ denotes the active current vector. The empty case returns M_Od. The archive stores M, the controller masks, geometry and frequency labels. The active submatrix can also be changed by an additional diagonal sheet impedance. Such a change requires a new evaluation. None of the ranking proofs below covers resistive loading.

## 2. A program synthesized from shared edges

At any decision prefix, let S be the groups already conducting and R the undecided groups. Empty decisions are implicit in the complement. A live edge avoids S and intersects R. All other edges are already eliminated or have no possible effect. Successive block elimination and restriction preserve the response of every descendant whenever the required principal solves exist. In particular, removing an edge whose final controller was assigned empty does not change the response of any descendant. Assigning a shared edge twice would change the problem.

Define F(S) to count edge masks disjoint from S. A subset sum transform computes all counts in O(d 2ᵈ) for d groups. At a state (S,R), testing i in R eliminates k = F(S) − F(S∪{i}) entries on the conducting branch. The two child widths, including the observation border, are

    p = 2 + F(S∪{i}) − F(S∪R),
    q = 2 + F(S) − F(S∪(R∖{i})).

The modeled work is (k+p)³ − p³ + λ(p²+q²). The cubic difference approximates dense elimination and λ charges both copies. The optimal additive cost is zero for an empty R. Otherwise minimize this expression plus the two child costs over i. Child decisions can depend on the branch. Optimal substructure follows because the live sets and this cost depend only on (S,R). The solver uses O(d 3ᵈ) arithmetic and O(3ᵈ) dynamic-program storage up to thirteen groups. Larger cases use an impact order. These are bounds for the chosen cost model. They do not imply globally optimal hardware schedules.

An independent forward traversal counts the operations of the emitted decision tree. A sample on the 30 GHz input selects between input order and generated programs using process CPU time after checking the new answers against the original order. The original order had already been compared to independent LU results at the five design frequencies. The cost fell from 135,438,399 to 76,430,888 model units. Both tested copy weights produced the same generated order. The [record](../results/atlas.json) contains both surviving candidates.

| Stage | Elapsed s | Process CPU s | Process energy estimate J |
|---|---:|---:|---:|
| Synthesis | 30.81 | 0.899 | 0.325 |
| Tuning with reference calculation | 13.41 | 0.514 | 0.184 |
| Shared conditioning, 41 frequencies | 116.59 | 7.096 | 2.047 |
| Generated evaluation | 100.38 | 3.174 | 1.218 |
| Input order, same matrices | 171.29 | 5.169 | 1.991 |

The process shared a heavily loaded machine. Time and power are host-specific. Using this one measured CPU difference, the extra synthesis and tuning work would amortize after approximately 30 frequencies if the difference persisted. This extrapolation excludes common matrix construction. Building 36 additional projections consumed 9,226 wall seconds in their original runs. The [five-frequency benchmark](../results/family-benchmark.json) compares the input-order tree to independent LAPACK and threaded solves. The two comparisons have different baselines and should not be multiplied.

## 3. What to approximate

Define the scaled response as (real S₁₁, imaginary S₁₁, D/15). A sequential singular-value decomposition of the response tensor, with twelve binary axes followed by frequency and channel, reduced 4,030,464 data bytes to 157,344 at 0.799% relative Frobenius error. The worst single scaled entry changed by 0.1254. Tightening the global target to 10⁻⁴ used 1,699,152 bytes and still allowed an entry error of 0.000918. This trial compresses a completed table. It does not avoid computing the table.

A ridge model used 128 training geometries, selected with seed 361, to predict all scaled channels from anchor samples. At each step add the frequency with the largest root-mean-square training error of the maximum channel error. On the other 3,968 layouts the largest channel error fell from 0.332 at five anchors to 0.041 at thirteen. The predicted best five-anchor candidate had mean-cost regret 0.01560 relative to the best held-out design. Checking the sixteen predicted leaders eliminated this regret for this split. These training and evaluation geometries all come from the same selected family. No out-of-family guarantee follows.

### Interpolate the environment before changing the layout

We tried a more structured approach. First attach an artificial diagonal feedback L to the open ports, with values 30 for optional edges, 90 for the drive and zero for the last observation. The units refer to the stored normalized coordinates. The transformed response B solves

    B = M + M L B,       M = (I+B L)⁻¹ B.

This identity follows by multiplying out the first equation and using the two-sided resolvent identity. The transformation moves the singular features of the object during fitting. In exact arithmetic one removes this termination before applying the physical design. Both directions require invertibility. The chosen feedback is an empirical conditioning device with no uniform improvement guarantee.

Treat B as a vector of complex entries at each training frequency. Divide each entry by its root-mean-square training magnitude, floored relative to the largest channel. Factor the ordinary transpose of the sample table by thin QR. Right multiplication by Qᵀ preserves Euclidean residuals because Qᵀ conjugate(Q) = I. Use these smaller row vectors to choose support frequencies and barycentric weights. This is a variant of [AAA rational approximation](https://arxiv.org/abs/1612.00337) and its [set-valued extension](https://arxiv.org/abs/1801.08622). For unselected rows k and support rows j, form stacked columns (bₖ−bⱼ)/(gₖ−gⱼ). Choose the right singular vector for the smallest singular value, form the rational combination, then add the row with greatest residual norm. Return to the original scale for evaluation.

    B(g) = [∑ wⱼ Bⱼ/(g−gⱼ)] / [∑ wⱼ/(g−gⱼ)].

Handle support nodes by limits. With a dot denoting frequency differentiation, the un-terminated derivative is (I+B L)⁻¹ Ḃ (I−L M). For any design solve the active system and differentiate that solve, including both the right-hand side and operator derivative. If Z is the feed impedance then Ṡ₁₁ = 100 Ż/(Z+50)². A candidate extremum solves 2 Re(conjugate(S₁₁) Ṡ₁₁) = 0. This derivative is exact for the interpolant. A proposed extremum must still be checked on a new Maxwell problem.

## 4. What the coarse screen missed

The pilot used 21 samples from 25 to 35 GHz at 0.5 GHz spacing, or eleven at 1 GHz for the smallest model. The twenty interleaved original atlas frequencies were used in development. Ten further frequencies were specified in [the test runner](../tools/band_samples.py) before running the final comparison. These probe the band edges, a reflection minimum and an earlier mismatch, alongside irregular interior points. They are targeted tests, not a random population.

| Training rows | Supports | Feedback | Largest dB error on 81,920 development cases | Largest dB error on 40,960 new cases | New threshold mistakes |
|---:|---:|---|---:|---:|---:|
| 11 | 8 | None | 1.986 | 5.977 | 25 |
| 21 | 11 | None | 0.0460 | 0.0206 | 0 |
| 21 | 17 | None | 2.29 × 10⁻⁵ | 5.13 × 10⁻⁵ | 0 |
| 21 | 17 | 30 / 90 | 1.29 × 10⁻⁶ | 1.06 × 10⁻⁶ | 0 |

The dB errors are maxima rounded upwards. At each new frequency, rebuild M from the 3D operator and evaluate all layouts with the input-order tree. Recheck layout 1802 with a direct principal solve. Its worst objective discrepancy was under 3.87 × 10⁻¹². The [off-grid records](../results/offgrid.json) contain the compile costs, and the [full comparison](../results/broadband.json) contains per-model fitting, evaluation and peak confirmation costs. The test does not independently reassemble a 3D field for every entry.

![Five samples miss a reflection mismatch in layout 1802](../docs/screening.png)

The five original frequencies pass 2,395 assignments at −10 dB. The 41-frequency grid passes 2,366. For layout 1802 the worst of five was −10.043 dB, while a [reconstructed field](../results/missed-peak.json) confirmed −6.01245 dB at 25.75 GHz. A 401-frequency evaluation of the transformed rational model proposed no additional failures. Among the five-point passes, its largest sampled mismatch led to a stationary point near 25.85693047 GHz on that same design. A new 3D solve at this frequency gave **−5.93898027 dB**, within 2.21 × 10⁻⁹ dB of the proposal. The normalized full-grid residual was 6.04 × 10⁻¹² or less. The root is stationary for the model. No interval isolation of a true Maxwell extremum was attempted.

The 401-point estimate covered 1,642,496 layout-frequency combinations in 988.9 elapsed seconds and 29.49 CPU seconds, including fitting and the stationary-point search. Confirmation used an additional 266.2 elapsed seconds and 33.49 CPU seconds. Training inputs and independent checks cost extra. Layout 1046 wins the original five-point sum. Layout 605 wins the 41-point mean. Layout 669 is the **predicted** winner of the 401-point mean, which weights the two endpoints less heavily. Optimizing minimum D(1−|S₁₁|²) subject to the sampled matching constraint selected 4052 in both denser experiments. The objectives and quadrature weights matter.

## 5. Certify only the decision

For the exact binary64 projections and fixed port inputs, a separate checker realifies complex matrices, bounds inverse defects and propagates residual corrections with rational endpoints. It treats numerical inverses and the proposed ranking as untrusted. The [full derivation](../docs/ranking.md) and [point arithmetic](../docs/certificates.md) specify the exact constants and rounding assumptions.

In a first pass over every assignment, each frequency contributes an interval for 200|S₁₁|² + (15−D)². The [complete check](../results/family-certificate.json) put the upper endpoint of code 1046 below 73.58003715 and the smallest competing lower endpoint above 73.63146206. The [shorter proof](../results/winner-certificate.json) tests the candidate at all five frequencies. For each other layout, visit frequencies in a proposed order and accumulate the maximum of zero and the lower endpoint. Stop once the sum exceeds the candidate upper endpoint. Every skipped term is nonnegative. Thus no inaccurate ordering hint can change acceptance if the component enclosures hold and all competing codes are visited.

The second strategy used 8,486 of 20,480 terms and established a smaller positive margin above 0.00254. Wall time was 1,681 s versus 5,638 s for the full interval table. These are single runs. Independent proof dominates search time. It covers the exact stored projected equations, subject to the stated model of arithmetic. All claims about the denser frequency sets remain empirical.

## Reproduce

Use [the code generator](../lightcone/planner.py), [the atlas study](../tools/atlas.py), [matrix interpolation](../lightcone/frequency.py), [the independent frequency experiment](../tools/broadband.py), [the full ranking proof](../tools/certify_family.py) and [the shortened proof](../tools/certify_winner.py). The [benchmark guide](../docs/reproduction.md) separates low-storage experiments from historical cold runs.
