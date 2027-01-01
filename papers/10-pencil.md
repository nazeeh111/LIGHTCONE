# A frequency sweep that remembers where the material can change

**Streaming reciprocal projections for a three-dimensional antenna**

## Summary

Suppose a simulation has finished, the volume no longer fits in memory alongside other experiments, and the next question is about a different material at another frequency. What information should survive the solve?

For layout 1802 we kept an input impedance, one weighted sum over the whole field, and 17,780 complex numbers on the edges affected by the permitted edit. Each electric field originally contains 3,664,100 complex components. After 24 solves at distinct frequencies and different material settings, we discarded the edge traces from the numerical model too. The portable [matrix model](../results/pencil.json) occupies 69,746 bytes in compact JSON, excluding provenance and diagnostics.

We tested it at 41 frequencies omitted from the training set. For the selected edit, the largest difference in reflection was 0.00000134 dB. At the starting material it was 0.00115 dB or less. A second representation bounds **additional compression error** uniformly over all frequencies from 25 through 35 GHz and the entire material path. This bound refers to the matrix model. The errors against the field solver are observations at particular inputs. These conclusions address different sources of uncertainty.

## Design question

The [fixed design](../examples/patterned.json) has a patterned substrate under a conducting antenna. A common parameter $t\in[0,1]$ changes relative permittivity from 3.5 to 1 in the marked columns. The earlier [two-grid tolerance study](09-robust.md) focused on one poorly matched frequency. Here the first question is what happens to the other resonances when the design moves. We initially work on the reference mesh. All dimensions, feed and exterior assumptions remain those of the [grid study](08-grid.md).

Projected transfer functions and rational interpolation have a long history. Relevant precedents include [data-driven parametric Loewner models](https://epubs.siam.org/doi/10.1137/130914619), [multivariate Loewner representations](https://arxiv.org/abs/2405.00495) and [scattering via reduced models](https://arxiv.org/abs/2101.12317). An established commercial workflow also includes [HFSS fast sweeps](https://ansyshelp.ansys.com/public/views/secured/electronics/v261/en/subsystems/hfss/Content/HFSS/FastFrequencySweeps.htm) and [interpolation error checks](https://ansyshelp.ansys.com/public/views/secured/electronics/v251/en/Subsystems/HFSS/Content/HFSS/SettingtheErrorTolerance.htm). The contribution explored here is a specific combination of port identities, sparse storage of the changing medium, a small derivative calculation and a separate exact test of the resulting design decision. We make no priority or cross-vendor speed claim.

## Recovering the missing overlaps

Let $r=f/f_0$ where $f_0=30$ GHz. Write $x=r^2$ and $y=xt$. Remove the constrained tangential electric degrees of freedom on the top metal. Multiply the remaining discrete equations by their cell quadrature weights. The frequency-independent absorbing stretch, scalar materials and reciprocal curl operators give a **complex symmetric** system. The bottom layer uses the fixed numerical loss of the original workload. The assumptions exclude changes to the conductors or grid, dispersion, and frequency-dependent stretching.

Divide the electric field by $r$ so the right-hand side is independent of frequency. The resulting field $u$ solves

$$
 (K-xM-yD)u=s j,\qquad Z=r\,Cj^Tu .
$$

Here $K$ contains the weighted curl terms. $M$ includes the reference squared wavenumber and the weighted starting permittivity. $D$ includes the corresponding change in permittivity. Both are diagonal on the electric grid. The vector $j$ describes the unit drive after normalization. Its supported edges have unit weight in the normalized cell quadrature. The scalar $s=-\mathrm{i}\omega_0\mu h^2$ multiplies that drive, $h$ is the reference length, and $C$ converts the port sum to impedance. The current and voltage normalization match the grid study. The transpose is bilinear, without conjugation. This follows from reciprocity and does not imply Hermitian symmetry.

For snapshots $u_i$ define $b_i=Z_i/r_i$, and scale each matrix overlap by $C/s$. Write $K_{ij},M_{ij},D_{ij}$ for the three resulting small matrices. Testing the equation at snapshot $j$ against $u_i$ yields

$$
 K_{ij}-x_jM_{ij}-y_jD_{ij}=b_i .
$$

Swapping $i,j$ and subtracting gives a divided difference at distinct frequencies,

$$
 M_{ij}=\frac{b_j-b_i-(y_j-y_i)D_{ij}}{x_j-x_i}.
$$

Consequently **only one of the two mass matrices needs cross-snapshot field products**. Choose $D$, supported on the editable edges. Keep $\sqrt{(C/s)D}\,u_i$ there, using a consistent square root and mirror normalization. Its ordinary transpose product with the next trace gives $D_{ij}$. Compute $M_{ii}$ directly once, before releasing the full field. Inferring this diagonal by division would be singular. We recover $K$ from the first identity and average its numerical transpose pair.

The stored port prediction is

$$
 Z_r(f,t) = r\,b^T(K_r-xM_r-yD_r)^{-1} b.
$$

The subscript denotes reduced matrices. In exact arithmetic, if the small system is invertible at snapshot $j$, its solution is the coordinate vector $e_j$ and it interpolates the port value. Differentiating the inverse gives the corresponding first derivatives at the snapshots. For instance, if $v$ solves the small system then $\partial Z_r/\partial t=r x v^TD_rv$. The [tests](../tests/test_pencil.py) compare recovered cross-masses with direct volume contractions, the material derivative with a cell gradient, and the frequency derivative with independently solved neighbors.

The memory cost across samples is proportional to the number of affected edges times the number of samples, plus a quadratic small matrix. A single full solve must still fit. At 16 bytes per complex number the retained trace costs 284,480 bytes compared with 58,625,600 bytes for one electric field, a factor of about 206 in the stored vector size. It does not reduce every working array by that factor. Large weakly localized changes, nearby frequencies in the divided difference and nearly dependent snapshots can all undermine this strategy.

## What the withheld points say

The [builder](../tools/pencil_study.py) uses a fixed sequence of paired settings. No support frequency coincides with the 41-sample test grid or the original target. The starting and selected spectra were available from earlier work. They served as checks and were excluded from the fit. This is a retrospective experiment. Its geometry and edit pattern are familiar.

| Snapshots | Largest error at selected edit, dB | Largest error at original material, dB | Mass condition number |
|---:|---:|---:|---:|
| 4 | 15.82 | 17.81 | 11.8 |
| 6 | 0.545 | 1.116 | 696 |
| 8 | 0.170 | 2.039 | 4,621 |
| 12 | 0.0295 | 0.0719 | 1.29 million |
| 16 | 0.000237 | 0.0125 | 30.7 million |
| 20 | 0.0000826 | 0.0162 | 1.56 billion |
| 24 | 0.00000134 | 0.00115 | 84.0 billion |

Entries summarize the [full prefix history](../results/pencil-controls.json). The selected edit has $t=0.31787109375$. Errors between prefixes are not monotone. An increase from six to eight samples worsens the original-material spectrum. At 24 samples the largest selected impedance difference is below 0.000003 ohm and the largest difference in power fraction over seven other controls at 25.85693 GHz is below $9.43\times10^{-8}$. A mass condition number concerns the mass matrix alone. It is a warning about nearly dependent coordinates and cannot be used as a bound on port error.

The 24 solves and trace contractions took 3,818.22 wall seconds, 138.28 process CPU seconds and 44.14 recorded process joules on the M4 Air. Physical footprint peaked at 654,033,952 bytes. These numbers sum the per-step measurements including the real-space checks and trace writes, excluding imports and final JSON writes. The largest training field check ratio was below $1.86\times10^{-10}$. Computational costs in this series are sensitive to concurrent use of the machine.

## Proving a continuous decision

Let $A=K_r-r^2(M_r+tD_r)$. Put $a=\det A$ and $b_*=r\, b^T\operatorname{adj}(A)b$. Define the power ratio $P/Q$ by

$$
 P=|b_*-50a|^2,\qquad Q=|b_*+50a|^2 .
$$

The independent [polynomial code](../tools/joint_polynomial.py) clears a common binary denominator and evaluates two determinants at integer pairs $(x,y)$ on the simplex $x+y\le n$ with nonnegative coordinates and rank $n$. Both determinants have total degree at most $n$ there, before the factor $r$ is inserted. Symmetric fraction-free elimination supplies the two values together. A zero leading minor triggers ordinary pivoted determinant evaluation. Triangular Newton interpolation and two additional evaluation checks recover the complex coefficients. Substituting $x=r^2,y=r^2t$ and squaring gives real integer polynomials.

For a proposed center $c$, setting error $e$ and upper bound $U<1$, test $UQ-P>0$ on the closed frequency and material rectangle. This single inequality excludes both a zero scattering denominator and a zero system determinant. At a zero determinant $P=Q$. At a zero denominator $P\ge0$. Either case contradicts strict positivity. The [rectangle checker](../tools/rectangle.py) converts each coordinate into a homogeneous polynomial on the positive ray. It tries to prove positivity of each material coefficient as a polynomial in frequency, using exact root counts. A failed attempt can trigger subdivision. Endpoints are checked separately.

For the lower bound, it suffices to find adverse frequencies and allowed offsets that defeat every center with $P-LQ>0$. The [search](../lightcone/band.py) starts with the largest peaks near the suggested winner. It asks which competing center has the least exposed violation, searches for that center's own worst frequency, and repeats. A numerical grid suggests the witnesses. The [independent checker](../tools/verify_band.py) holds them fixed and covers the entire center domain, including its endpoints, using integer sign tests. A center with an undefined response anywhere in its window is inadmissible. Failure to cover is an unresolved decision.

## A resonance outside the original objective

Use the same illustrative error $e=1/25$ as before, now over the continuous band from 25 to 35 GHz **on the reference projection**. The [result](../results/band-proof.json) selects $c=0.3190514534$, corresponding to nominal relative permittivity **2.7023713665**. For the optimum worst reflected power fraction $V$,

$$
 0.0616426 < V \le \max_{25\le f\le 35,\ |d|\le e} R(f,c+d) < 0.0616431 .
$$

The two active peak frequencies are approximately 30.8652093 and 25 GHz. They leave other designs insufficiently challenged. A third frequency near 25.85693 GHz exposes a missed response at the original material. The [proposal log](../results/band-design.json) records the additional constraint. Twenty closed center intervals suffice for this lower bound. The candidate search cost 22.46 wall seconds and 0.464 CPU seconds. The proof took a further 1,038.26 wall seconds and 19.89 CPU seconds. A dense screen is much cheaper than this exact check.

The [fresh field checks](../results/band-fields.json) solve at the two predicted endpoint peaks for each of three designs. The band compromise returns 6.164287% near 30.8652 GHz and 6.164287% at 25 GHz. The two-grid **single-frequency** design reflects 7.87857% at 27.06084 GHz at the lower strength endpoint. The earlier nominal design comes much closer to the band compromise with 6.17656% near 30.86112 GHz. Thus the change from the earlier nominal design buys little on the reference grid. The band choice has no demonstrated superiority on an unknown physical antenna.

These point tests do not rule out a missed resonance in the full equations. Mesh refinement, measured material dispersion, fabrication variation, radiation performance and the physical feed remain distinct issues. The design question also differs from jointly optimizing directivity and matching.

## Reproduce

The [API](../docs/api.md) and [reproduction guide](../docs/reproduction.md) give the small queries, independent checks and full rebuild. For a standalone verification of the band result, run

```sh
python3 tools/verify_band.py results/band-proof.json --models results/pencil.json
```

The next report details how to answer repeated questions without another matrix solve and how to account for the compression error.
