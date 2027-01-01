# Ten billion evaluations, or one continuous decision?

**What a compact model can prove about its own compression**

## Two ways to answer the same engineering question

At a fixed material setting the scientist wants the largest reflected power across a frequency band. Then they want the setting that makes this largest value as small as possible. A straightforward output table with 100,001 settings and 100,001 frequencies requires 80,001,600,008 bytes in double precision. The scientist may want only the maximum of each row.

We tried two routes on the [reciprocal antenna model](10-pencil.md). One streamed all **10,000,200,001 pairs** and retained a peak and its index per row. Its peak physical footprint during the scan was 80.9 MB. The other selected a few adverse frequencies and used exact signs of polynomials to bound the best worst-case power on the entire continuous domain. In this experiment the second route used fewer process CPU seconds and resolved the gaps between samples.

These are evaluations of one reduced system trained on **24 full three-dimensional Maxwell solves**. The continuous certificate is for this stored projection, with its coefficients interpreted as exact binary64 inputs. It gives no uniform bound on the discrepancy from a full field, another mesh or a manufactured part.

## Evidence at zero setting uncertainty

Let $R(f,t)$ denote the power fraction reflected, where $f$ is in GHz and $t$ is the strength of one patterned material change. Consider $V=\min_t\max_f R(f,t)$ for $0\le t\le1$ and $25\le f\le35$. Here the intended strength equals the applied one. The [nonzero uncertainty case](10-pencil.md) asks a different question.

| Calculation | Result | Wall seconds | Process CPU seconds |
|---|---|---:|---:|
| [Stream the uniform grid](../results/peak-stream.json) | Best sampled row at 0.32246, peak 0.0568901913 | 1,066.38 | 32.569 |
| [Search for adverse frequencies](../results/continuous.json) | Center 0.32245723008 | 19.11 | 0.377 |
| [Check the continuous decision](../results/continuous-proof.json) | $0.05688981 < V < 0.05688986$ | 1,027.38 | 18.166 |

The continuous decision has an optimality gap below $5\times10^{-8}$. The sampled row has a slightly larger peak. The independent proof checks the candidate at every frequency, then uses **three fixed frequencies** and a cover of **22 intervals** to exclude a better value below the lower bound at every competing strength. No mesh of 100,001 points is an input to that proof.

The [C++20 implementation](../include/lightcone/spectrum.hpp) computes a frequency basis in blocks of 1,536 and contracts 64 material rows at a time. It uses two dense matrix products for the response numerator and denominator, division, then a maximum reduction. The macOS path uses Accelerate. It returns 100,001 binary64 peak values and 100,001 32-bit column indices, totaling **1,200,012 bytes**. The 80 GB comparison is the size of the hypothetical output. A competent streaming baseline could also discard values.

A separate evaluator recalculated the reported value at **every** returned location. The largest difference was below $2.83\times10^{-14}$. We recomputed the entirety of 14 rows including the selected row and its two neighbors, checked the maximizing values and compared the recorded locations against the small matrix solve and rational enclosures. This controls against implementation errors. It does not independently replay every column of every row. These extra checks cost 3.76 wall seconds and 0.104 CPU seconds, raising the process high-water mark to 104.4 MB. The scan counter recorded 18.68 process joules. Peak memory here excludes the earlier Maxwell compilation.

## Proving the sampled winner without replaying the scan

The [row checker](../tools/verify_envelope.py) uses the **exact integer cosine coefficients** described below. Fix a material row. Contracting its coefficients in the material coordinate gives an integer univariate rational function in frequency with a common positive denominator scale. Compare all columns with the reported peak by cross multiplication. After excluding its index, an interval of grid indices passes when a transformed difference polynomial has positive coefficients on the whole corresponding real interval. If that test fails, bisect the **integer indices** into disjoint children. At a singleton test the integer directly. Zeros between columns need not prevent acceptance.

Across the 14 control rows, 39 such ranges prove the recorded maximizing indices for the cosine quotient. Now use only the six distinct adverse frequency columns from those rows. For every competing row it suffices to show that **one** adverse column beats the candidate peak by more than twice the uniform compression error. The extra margin covers error in opposite directions on the candidate and competitor. The same interval test in the material direction covers every one of the 100,000 rivals with just three ranges. Consequently index 32,246 is the unique minimizer on the stated grid both for the exact cosine quotient and the stored matrix projection. The peak column for every competing material need not be known. We do not infer that every floating-point operation produced its exact counterpart.

The [aggregate replay](../tools/audit_spectra.py) independently establishes the compression error before applying this argument. A separate [short checker](../tools/replay_cosine.py) also recovers both continuous brackets by converting the small cosine tables back to integer monomials. It first proves a positive denominator. It tightens the requested upper and lower thresholds by the verified error allowance when checking the matrix projection. Used alone, without source matrices, the short checker concerns the cosine quotient only.

## A uniform guarantee for a compact approximation

The independent [integer construction](../tools/joint_polynomial.py) from the preceding paper gives the projected power as $P/Q$. The goal is to replace this ratio by $U/V_d$ while bounding the extra error uniformly. The subscript on $V_d$ denotes an approximate denominator, distinct from the optimal objective $V$ above.

Use the same degree and scaling in both polynomials. After affine mapping to the unit square, the homogeneous basis products are

$$
 B_{ij}(x,y)=x^i(1-x)^{n-i}y^j(1-y)^{m-j}.
$$

Here $x=(f-25)/10$, $y=t$, and the binomial factors are included in the coefficients. These basis products are nonnegative throughout the square. The checker recomputes the **4,753 coefficient pairs** for degrees 96 and 48. In this case $q_{ij}>|p_{ij}|$ throughout the table. This implies $Q>0$ and $|P|\le C Q$ for $C=\max|p_{ij}|/q_{ij}<1$. Since the transfer is a ratio of squared absolute values, it is also nonnegative. The strict margin excludes a singular pencil as explained in the previous paper. The coefficient test is sufficient and may fail even on a passive transfer.

Suppose $|U-P|\le e_p Q$, $|V_d-Q|\le e_q Q$ and $e_q<1$. Then $V_d\ge(1-e_q)Q>0$. Subtracting the two ratios yields

$$
 \left|\frac{U}{V_d}-\frac{P}{Q}\right|
 \le \frac{e_p+C e_q}{1-e_q}.
$$

The [rational Lean results](../proofs/Ratio.lean) prove this last implication for supplied bounds, the absolute sum bound for a series on a bounded basis, and the propagation of a uniform error through a maximum. A uniform guarantee is stronger than checking a finite sample. It still needs the analytic mapping and correct integer data. All claims about rapid floating evaluation are empirical unless a point has been recomputed with exact arithmetic.

### Route A. Scaled low-rank matrices

A direct singular value decomposition gives little protection to the smallest denominator coefficients. The largest and smallest here are separated by roughly 42 orders of magnitude. We scale rows and columns with powers of two based on the log of the denominator table. Stack numerator and denominator vertically, propose a shared frequency factor and two material factors by a truncated singular value decomposition, then round the factors to signed integers. The checker multiplies the factors as integers, restores the exact scales, and tests each coefficient error against its **own** denominator coefficient. Nonnegative basis weights promote these bounds to the full square.

The [selected model](../results/surface.json) has rank 20 and uses 34 fractional bits in the normalized factors. Its JSON file occupies 39,988 bytes. The extra power error is less than $8.27\times10^{-10}$. No assumption about the accuracy of the singular value decomposition enters this conclusion.

### Route B. Compress the numerator and denominator separately in a cosine basis

There is a way to avoid sampling the power ratio in order to approximate it. Substitute $x=(1+\cos\theta)/2$ and $z=\exp(\mathrm{i}\theta)$. An exact identity is

$$
 4^n z^n x^i(1-x)^{n-i}
   =(-1)^{n-i}(1+z)^{2i}(1-z)^{2(n-i)}.
$$

Combining equal positive and negative harmonics gives integer Chebyshev coefficients times a common scale. Repeat for the material variable. This is an exact basis change. Because the standard Bernstein weights sum to one, a lower bound for $4^{n+m}Q$ is

$$
 L=\min_{ij} \frac{4^{n+m}q_{ij}}{\binom{n}{i}\binom{m}{j}} .
$$

The checker rounds this lower bound down to a positive power of two. All cosine products have magnitude at most one. Thus the sum of the absolute differences between the full and compressed Chebyshev tables, including every omitted term and each rounding error, divided by this lower bound is sufficient for $e_p$ or $e_q$. The [table search](../tools/fit_cosine.py) uses prefix sums of saved error to compare rectangular truncations at a fixed quantization. It checked 2,113 candidates.

The [second representation](../results/cosine.json) keeps two arrays of **17 rows by 31 columns** with an identical scale. It occupies **9,794 bytes** including the claim and source binding. Its compression error is below $8.25\times10^{-10}$ of incident power everywhere on the square. The [independent checker](../tools/verify_surface.py) can evaluate these coefficients with an integer Chebyshev recurrence at a supplied rational point and widen the answer by the compression bound. Floating-point evaluation in the interactive map, native scan and Python screens is separate. Their derivatives are estimates with no corresponding derivative enclosure.

## Where a faster alternative wins

We compared several routes on the same M4 MacBook Air. Each sweep returns 1,025 by 1,025 power fractions. For the common sampled accuracy test a method must agree to $10^{-8}$ or better with 2,050 direct pencil evaluations and with the rank-20 grid across all pairs. The latter check is tautological for the rank-20 implementation. The sample check, applied to every method, does not imply a uniform bound.

In the [fixed-frequency run](../results/surface-benchmark96.json), diagonalizing a shifted material operator at each frequency and reusing its partial fractions cost a median 0.2395 CPU seconds per sweep after setup. The rank-20 route took 0.00857. A Chebyshev table trained separately at each frequency with degree 96 took **0.00462**, beating the rank-20 route. [Degree 40](../results/surface-benchmark.json) was quicker but missed the sampled tolerance by more than two orders of magnitude.

Then we changed **both axes** across [six random grids](../results/retarget-cosine.json). The fixed-frequency code must now rebuild its samples. We also tested a more competitive alternative that fits power directly in two-dimensional Chebyshev coordinates and compresses the resulting matrix by SVD. All methods in this table met the sampled criterion.

| Method | Median wall seconds | Median CPU seconds | Largest absolute difference at direct checks |
|---|---:|---:|---:|
| Fixed degree 96, including refit | 33.176 | 0.6790 | 1.86 × 10⁻¹⁰ |
| Rank 20, portable | 0.193 | 0.00973 | 2.79 × 10⁻¹⁰ |
| Integer cosine ratio, portable | 0.0120 | 0.00734 | 2.24 × 10⁻¹⁰ |
| Direct polynomial, 128 by 96 training points | 0.00490 | 0.00389 | 4.21 × 10⁻¹⁰ |

The direct polynomial wins this sampled benchmark. Its two floating factors occupy 103,936 bytes before metadata, and its setup took 0.100 CPU seconds. It has no independent uniform certificate here. We did not test the finest possible compression of that alternative. The [runner](../tools/retarget.py) also reports larger training sets. The table describes matrix outputs, so it is a different workload from the native peak-only reduction.

## Total cost and verification boundary

The common first step took 3,818.22 wall seconds for the 24 field samples and contractions. The two compression routes were separate runs, each reconstructing the integer polynomials. Route A added [1,233.45 wall seconds and 19.90 CPU seconds](../results/surface-cost.json). Route B added [1,024.70 wall seconds and 20.66 CPU seconds](../results/cosine-cost.json). Either conversion costs more than the fast empirical polynomial fit. The large grid and continuous decision timings above start with a reusable surface. The continuous checker separately reconstructs the projected ratio. Reusing a derived polynomial within one verification process can avoid repeated work.

The measurements are from a shared machine with a large gap between elapsed and process CPU time. Small wall times are especially noisy. No comparison with a commercial package, physical device or GPU is implied. A correct series can very accurately preserve a wrong discretization. The [seven-grid study](08-grid.md) documents one way that error arises.

For the code paths, controls and build commands, see [independent replay](../docs/verification.md), [the SDK](../docs/api.md) and [the reproduction guide](../docs/reproduction.md).
