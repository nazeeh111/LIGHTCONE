# One response curve for a family of inverse problems

**A bounded inference from one sensor in a continuous three-dimensional medium**

A unit-amplitude spatial pattern changes the reaction term of an elliptic equation. The unknown is the signed strength of the change. We seek an interval containing every strength compatible with an uncertain point reading. A finite vector polynomial and the residual of its product with the full operator suffice to test an interval of strengths at once. The enclosure also supports a separate check of the inverse for each new reading.

For [the supplied example](../examples/identify.json), the instrument reads **0.2918337**. The recovered strength lies in **[0.17298122, 0.17302400]** with endpoints rounded outwards. The hidden strength was 0.173. A 104-mode field of degree four covers the entire search interval from −0.5 to 0.5. This is a synthetic test of a prescribed model and observation contract. The sensor and model error bounds are assumptions.

## 1. Question and contract

Use the rectangular box, diagonal positive conductivity, homogeneous Dirichlet boundary, sine source and cosine reaction of [the continuum study](04-spectral.md). Write the equation in the product sine basis as

$$
 (A+tC)u(t)=f, \qquad A=D+B, \quad |t|\le R.
$$

Here $D$ is the diagonal diffusion operator plus the constant reaction. $B$ is multiplication by the remaining cosine polynomial. $C$ is multiplication by one product of cosines with unit coefficient. Zero frequencies are allowed, so a globally uniform reaction change is a special case. The result concerns a point evaluation $g(t)=u(t,x_*)$. One scalar reading cannot in general recover a field of material coefficients.

Let $\alpha$ be a positive lower bound on all entries of $D$, $\beta$ the sum of absolute nonconstant coefficients and $\gamma=\alpha-\beta-R$. Require $\gamma>0$. Each sine times a cosine splits into signed frequencies of total absolute weight at most one. Negative frequencies reflect with a sign and zero sine frequencies vanish. The induced norm of $C$ on absolutely summable coefficients is at most one. The norm of $B$ is at most $\beta$. Every point evaluation has norm at most one.

The Neumann expansion of $I+D^{-1}(B+tC)$ gives an inverse norm at most $\alpha/\gamma$, and the inverse of $A+tC$ has norm at most $1/\gamma$. Absolute convergence gives a continuous representative at the probe. The same strict gap holds on a slightly larger interval, so the solution depends differentiably on the parameter by the resolvent identity. These statements concern the continuum equation on this domain. The method can decline a perfectly solvable problem when the sufficient gap fails.

## 2. One finite object, including its error

Propose a vector polynomial $P(t)=\sum_{j=0}^p v_j t^j$ with finite spatial support. A sparse factorization of the restricted operator $A$ gives a trial $v_0$ from $f$ and trials $v_j$ from $-Cv_{j-1}$. Reuse that factorization across degrees within each support. Grow the support by the contribution of omitted modes, or increase the degree if the last power dominates. The solver can discard a high-frequency coefficient from its trial. The error calculation must account for its effect.

The exact residual in the infinite basis is a finite polynomial with coefficients

$$
 r_0=Av_0-f,\quad
 r_j=Av_j+Cv_{j-1}\ (1\le j\le p),\quad
 r_{p+1}=Cv_p.
$$

The last coefficient is necessary even if every retained equation is solved exactly. The residual uses all sources. In particular, the intensity-50 even mode vanishes at the probe for the background medium. An odd change in reaction can move that mode into an observable sector.

For each coefficient form $b_j\ge(\alpha/\gamma)\|D^{-1}r_j\|_1$. Compute the bound with exact fractions from the stored binary64 trial. Enclose the diagonal at both ends of a rational enclosure of $\pi$, bound the absolute affine residual at its worst endpoint and divide by the lower positive diagonal. Round individual upper bounds upwards to multiples of $10^{-28}$. The four contributions in the record are retained equations, omitted spatial equations, point evaluation and the last residual power.

Let $q(t)=\sum c_j t^j$ be the rational polynomial obtained by evaluating the trial at the probe, with coefficient errors bounded by $s_j$ and $s_{p+1}=0$. The [sine checker](../tools/verify_spectral.py) uses a Machin interval for $\pi$ and a Taylor remainder for the reduced argument. For all $|t|\le R$ simultaneously,

$$
 |g(t)-q(t)|\le E=
 \sum_{j=0}^{p+1}(b_j+s_j)R^j,
 \qquad
 |g'(t)-q'(t)|\le H=
 \sum_{j=1}^{p+1}j(b_j+s_j)R^{j-1}+E/\gamma .
$$

The stored bounds may round these expressions upwards. For the first inequality apply the preconditioned inverse to the residual. For the second, differentiate $(A+tC)(u-P)=-r$. The extra forcing $-C(u-P)$ contributes at most $E/\gamma$. Dropping that term would assume the trial is an exact field. Both bounds cover the entire parameter band, including the spaces between validation points.

## 3. Inverting the observation

A sufficient lower bound for the absolute derivative in a fixed direction is

$$
 L=|c_1|-H-\sum_{j=2}^p j|c_j|R^{j-1}.
$$

When $L>0$, multiply the polynomial, true observation and reading by the sign of $c_1$. Call the resulting functions $Q,G$ and the oriented reading $y$. Both functions are strictly increasing. Let $d$ be the sum of the stated measurement and model error bounds in observation units. These are deterministic additive bounds. No distribution or independence assumption is needed.

A proposed bracket $[a,b]\subseteq[-R,R]$ passes when

$$
 Q(a)\le y-d-E, \qquad Q(b)\ge y+d+E .
$$

Then $G(a)\le y-d$ and $G(b)\ge y+d$. Every possible ideal reading in the sensor band therefore has a root by continuity, and it has only one by strict increase. Different readings can have different roots. The whole set of compatible parameters is enclosed in the bracket. A separate test declares incompatibility when $Q(-R)>y+d+E$ or $Q(R)<y-d-E$. Equality alone cannot exclude a solution.

To locate the endpoints, clear the polynomial denominators once on a dyadic grid and bisect with integer comparisons. The [independent checker](../tools/verify_inverse.py) evaluates the two endpoint inequalities directly with rational powers. The numerical method used to find the endpoints is irrelevant to that check. The [Lean lemmas](../proofs/Inverse.lean) prove rational endpoint propagation, uniqueness and containment conditional on strict increase and a root, and exclusion under strict separation. The functional analysis and real intermediate value argument above are outside those Lean lemmas.

A failed slope test, insufficient forward accuracy, partial overlap with the attainable range or a bracket wider than requested returns **unresolved**. A wide computed enclosure does not prove that every other method must fail. A zero central slope can also occur in a strictly monotone function, and a symmetric medium may give multiple roots. The single-bracket contract makes no decision in those cases.

## 4. Experiment and controls

[Generate the instrument](../tools/measurement.py) by solving the shifted problem at $t=173/1000$ to a tolerance of $10^{-12}$. Its [forward witness](../results/meter-proof.json) bounds the point response around 0.2918337244349726 with radius below $6.09\times 10^{-13}$. Rounding to seven decimal places gives the reported reading. The inverse input includes the reading and its error bounds. It omits the hidden value. The forward and inverse calculations share the same continuum model and some numerical primitives. This tests internal consistency under prescribed errors and does not validate a physical instrument.

| Quantity | Recorded value |
|---|---:|
| Instrument rounding allowance | 0.00000005 |
| Illustrative model discrepancy | 0.00000015 |
| Required maximum parameter width | 0.00005 |
| Uniform observation radius | below 4.513 × 10⁻¹¹ |
| Absolute derivative | above 0.00933042 |
| Recovered parameter width | below 0.000042774 |
| Worst width for 4,096 readings from 0.290 to 0.296 | below 0.000042831 |

At six parameters including both ends and zero, fresh forward enclosures were inside the common response bounds. The largest center discrepancy was below $1.09\times10^{-11}$. Increasing the model allowance to 0.00002 led to a width above 0.00427 and an unresolved result. A reading of 0.302 was incompatible. A measurement allowance of 0.008 crossed the edge of the proven range. The inverse could no longer cover every admissible value.

The [measured run](../results/inverse.json) on the M4 used a single Python process after imports. Wall and process CPU time diverged substantially. The full benchmark including six fresh solves used 212.31 s wall, 4.41 s CPU, approximately 82 MB peak process footprint and 2.21 J from the process counter. This excludes setup, installation, generation of the synthetic meter record, and unrelated machine activity. It is one execution with no controlled speedup claim.

| Measured stage | Wall s | CPU s |
|---|---:|---:|
| Adaptive compilation and first inverse query | 31.64 | 0.716 |
| Independent common witness check | 10.27 | 0.264 |
| Locate 4,096 intervals | 58.27 | 1.190 |
| Independently check all 4,096 brackets | 32.40 | 0.596 |

The benchmark retains its query rows in memory to separate timings. The CLI [stream checker](../tools/verify_readings.py) needs one shared witness and one pair of lines at a time. It rejects a truncated, enlarged or reordered answer file when the independently supplied inputs differ. Changing the probe, fixed medium, source, unknown harmonic, parameter range or compilation settings invalidates the session. A new reading, observation error budget or target width can use the same object.

## 5. Relationship to prior work

The ingredients draw on established parametric PDE approximation, residual bounds and interval methods. See Cohen and DeVore, [Approximation of high-dimensional parametric PDEs](https://arxiv.org/abs/1502.06797), and the [related methods in the continuum study](04-spectral.md). The engineering contribution here is a portable joint spatial and parameter residual with a small inverse decision that can be checked repeatedly without a PDE solver. No general priority claim is made.

See the [API](../docs/api.md), [reproduction steps](../docs/reproduction.md), [experiment](../examples/identify.json), [portable evidence](../results/inverse-proof.json) and [runner](../tools/inverse_bench.py).
