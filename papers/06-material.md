# Changing a substrate without rebuilding the antenna

**A volume solver, a reciprocal reduced model and a continuous parameter check**

At 25.8569304676 GHz, [layout 1802, which passed the five-frequency screen](../results/missed-peak.json) reflects **25.47%** of the incident power. Can the metal stay fixed while a change inside the dielectric suppresses the mismatch? [The experiment](../results/material.json) varies 21,600 material cells together. The selected design reflects **2.38%** at this frequency in a fresh full-field solve. The pattern, sensitivity, compact response, uniform parameter analysis and six control points are reproducible from this repository. This is a numerical experiment on the stated grid.

## A different elimination order

The [surface method](01-surface.md) prepares for many metal layouts using a uniform substrate. Here the dielectric may vary cell by cell. Keep the feed, conductor geometry and finite bottom impedance fixed. In scaled Yee coordinates define

$$
 K_0=\operatorname{curl}^{T}\operatorname{curl}-\kappa^2I,\qquad
 K=K_0-\kappa^2\operatorname{diag}(\epsilon_r-1),
 \qquad \kappa^2=\omega^2\mu_0\epsilon_0 h^2 .
$$

The notation suppresses material stretching in the curl, the top conductor constraints and the bottom load. The time convention, grid and feed are the same as in the surface study. Let $S$ spread the constrained electric edges onto the volume. Set $G=K_0^{-1}$ for the empty box. Add the metal current that zeroes the tangential electric field at the top, using a diagonal bottom impedance in place of the zero condition on the ground. With $Z$ equal to zero on the top and $1/(i\kappa^2 10^{12})$ on the bottom, the resulting resolvent is

$$
 B=G-GS(S^TGS+Z)^{-1}S^TG .
$$

The volume contrast excludes the ground and the tangential conductor edges. Average the four adjacent cells around a physical edge, treating exterior cells as air. A new dielectric requires a diagonal update $D$ to the mass term. On the volume containing the dielectric the field satisfies $(I-BD)E=Bf$, restricting the result to this volume after each application. The source $f$ includes the factor $-i\omega\mu_0 h^2$. This formulation eliminates the metal in air before iterating on the substrate.

[The implementation](../lightcone/volume.py) separates **two** transverse coordinates. For each transverse wavenumber pair it solves shifted axial tridiagonals for nodal and edge quantities. The scalar shifted inverse and a discrete gradient-divergence correction implement the inverse vector Helmholtz operator. Eliminate the axial exterior by a tridiagonal sweep from each end. Only the remaining interior segments are needed during iteration. Retain two boundary columns for metal source injection. For the reference antenna there are 78,016 volume variables after symmetry and restriction, compared with 3,664,100 electric components on the full grid. The number of constrained metal variables depends on the layout.

The [real-space checker](../lightcone/check_maxwell.py) reconstructs the complete right-hand side, applies both discrete curls and directly integrates the radiated field. For an inhomogeneous material the checker scatters the contribution of each cell to adjacent edges. The iteration gathers material values at edges. A separate small sparse matrix test checks the same equations without reflection reduction. A low Krylov residual alone does not establish satisfaction of the conductor boundary.

## Six checks of the original geometry and a second layout

[Recorded comparison](../results/volume.json) with the surface formulation, at its five design frequencies for the published tile mask and at the missed peak for layout 1802. The volume solver uses neither the dielectric surface operator nor the saved projected arrays. Both methods share physical constants, symmetries, the grid prescription and parts of the validation code. They are two formulations within LIGHTCONE. A direct comparison with the authors' factorization remains open.

| Frequency in GHz | Iterations | Absolute impedance difference in ohms | Absolute reflection difference in dB |
|---:|---:|---:|---:|
| 25 | 27 | 1.18 × 10⁻⁹ | 3.47 × 10⁻¹⁰ |
| 27.5 | 32 | 8.07 × 10⁻¹⁰ | 3.70 × 10⁻¹⁰ |
| 30 | 36 | 2.82 × 10⁻¹⁰ | 3.45 × 10⁻¹¹ |
| 32.5 | 40 | 1.51 × 10⁻¹⁰ | 3.73 × 10⁻¹¹ |
| 35 | 45 | 2.48 × 10⁻¹⁰ | 9.67 × 10⁻¹¹ |
| 25.8569304676 | 31 | 7.22 × 10⁻¹¹ | 1.60 × 10⁻¹³ |

The six cases used 1,028.50 s wall time, 26.27 s process CPU time, about 606 MB peak physical footprint and 11.10 J on the process counter after imports. The volume method suits a few layouts or many dielectric changes. For a fixed substrate and thousands of conductor patterns, the dense metal factor must change and the surface method is preferable.

## Where to change the medium

For a reciprocal system $KE=f$ and a feed-voltage readout proportional to $f^TE$, differentiation gives a term proportional to $-E^T (\partial K) E$. The transpose is bilinear, without complex conjugation. Differentiating reflected power then uses a complex conjugate. With $s=(z-50)/(z+50)$ for impedance $z$,

$$
 d|s|^2=200\operatorname{Re}\left(\frac{\bar s\,dz}{(z+50)^2}\right).
$$

The derivative is obtained for all 99,225 cells of the dielectric from one driven solution. [Tests](../tests/test_volume.py) compare the gradient against independent central differences in random and depth-dependent directions.

Sum the derivatives within each 3 by 3 by 25 cell column. Average symmetry partners. Select whole mirror orbits by largest positive derivative up to a budget of 96 columns. Lower their relative permittivity from 3.5 towards 1 together by a fraction $t\in[0,1]$. All other cells and the metal pattern stay unchanged. The first derivative of reflected power at the start is about −0.9212. Linear extrapolation far down this path would predict negative power. This is why the slope is used only to select the direction.

## Compile a material path

Let $K$ now denote the background equation with all constraints applied. Factor the proposed diagonal edit as $U U^T$ using complex square roots, with $K(t)=K-tUU^T$. Define $A=U^TK^{-1}U$ and $b=U^T E(0)$. A solve of $(I-tA)y=b$ suffices to recover the impedance change as $k t b^T y$, with $k$ given by the feed units and normalization.

Build a Hermitian-orthonormal basis $W$ by repeatedly applying $A$ to a single starting vector. Each application requires a background solve. A thin QR factorization of the concatenation of $b,W,AW$ preserves all Euclidean least-squares norms for all real $t$. Store its triangular factor, $W^Tb$, $W^TW$ and $W^TAW$. The saved record thus supports new queries without storing the basis or any of the fields.

For the candidate $v=Wc$ from minimum residual, report the stationary functional

$$
 2 b^T v-v^T(I-tA)v .
$$

Its difference from the desired $b^Ty$ is exactly $(y-v)^T(I-tA)(y-v)$ when $A$ is complex symmetric and the actions are exact. The leading linear error cancels. The square does not ensure good conditioning, especially near poles. The implementation uses inexact background solves. The reduced residual is a diagnostic. It is insufficient to certify the full Maxwell prediction.

The rank-one estimate chose a fraction near 0.397 and predicted −18.54 dB. The rank-twelve estimate chose 0.31787109375 on a 4,097-point grid and predicted −16.2295419184 dB. A new volume solve gave −16.2295419175 dB at the chosen strength. Across six fresh checks, the largest impedance discrepancy fell from 1.30 × 10⁻⁵ ohms or less for the uncorrected estimate to less than 4.44 × 10⁻⁹ ohms with the correction. At the selected point both errors were already about 2.16 × 10⁻⁹ ohms.

The selection minimizes reflection alone. At strength 0.125, the combined reflection and directivity objective is 40.42, better than 42.61 at the reflection pick. The five published comparison rows above use the Stanford tile mask. Layout 1802 is a different follow-up design.

The complete [study](../tools/material_study.py) after imports took 2,269.35 s wall, 60.64 s process CPU, 22.04 J on the process counter and about 692 MB peak process footprint. That includes setup, one baseline, twelve background actions, screening at successive ranks, reloading and querying the final model, and six fresh checks. Reloading and evaluating the final grid took 11.42 s wall and 0.300 s CPU. The wall and CPU counters differed substantially on this host. There is no measured time here for 4,097 full solves or an HFSS license run. A single new material solve costs much less than building the path.

## Continuous optimization on the reduced matrices

A second, closely related response can be analyzed without sampling. Define $M=W^TW$, $H=W^TAW$, $j=W^Tb$, and use the **bilinear projection**

$$
 z_p(t)=z_0+k t j^T(M-tH)^{-1}j.
$$

The minimum-residual prediction and this projection generally differ. At the stored rank they agree closely in the [numerical regression](../tests/test_path.py). All exact conclusions below concern the second expression with its stored binary64 coefficients treated as exact inputs.

For rank $r$ the determinant of $M-tH$ has degree at most $r$. Border the matrix by the column $j$, final row $-t j^T$ and zero corner. Its determinant equals $t j^T\operatorname{adj}(M-tH)j$, again of degree at most $r$. The squared magnitudes giving the numerator and denominator of $|(z_p-50)/(z_p+50)|^2$ have degree at most $2r$ for real $t$. [The checker](../tools/verify_path.py) clears dyadic denominators, computes exact determinants over Gaussian integers, and reconstructs each polynomial by finite differences at $2r+1$ integers. Two extra points check interpolation.

On the unit interval substitute $t=u/(1+u)$ and clear the positive denominator. Descartes' sign rule on the positive ray bounds the number of interior roots. Subdivision at a midpoint tightens that count, explicitly counting a split-point zero. First exclude poles, including zeros of the matrix determinant. For the power ratio $P/D$, establish a single upward crossing of $P'D-PD'$. Endpoint signs give a unique minimum. Rational bisection isolates it. Finally prove a global power floor by strict positivity of $P-\ell D$ for a rational lower limit $\ell$. One attainable value supplies the upper limit.

[Exact projected result](../results/path-proof.json) with decimal endpoints widened for display

| Quantity | Enclosure |
|---|---|
| Minimizing fraction | [0.31792377473055, 0.31792377473062] |
| Minimum reflected power | [0.023825706077, 0.023825706079] |
| Crossing of one tenth reflected power | [0.11124930053853, 0.11124930053859] |

The root test can decline other response shapes. The projection proof cannot establish mesh convergence, accuracy of the stored matrices, physical realizability of a column pattern or success over a frequency interval. The continuous variable here is material strength at one fixed frequency. A full check at additional frequencies remains a separate experiment.

## Testing the same edit at other frequencies

![The two masks and 41 sampled reflection coefficients](../docs/dielectric.png)

Freeze the fraction selected at the off-grid frequency before testing on the quarter-GHz grid. The [runner](../tools/material_band.py) compares each fresh edited-volume result against [the original layout measurements](../results/missed-peak.json). The original response was used in choosing the problem frequency. These frequency points are a check on the new design, not a blind benchmark of the overall discovery process.

The [41-point sweep](../results/material-band.json) improved 32 points and worsened nine. The largest deterioration was 7.77 dB at 32.25 GHz. The worst sampled value changed from −6.01 dB at 25.75 GHz to −12.41 dB at 31 GHz. Seven original failures became zero at the sampled points. The largest of the recorded full-field residual ratios across all cases was below 1.84 × 10⁻¹⁰. A residual alone cannot exclude forward error in an ill-conditioned system.

The sum of per-frequency times over the two runs was 7,218.86 s wall and 211.13 s CPU. The largest process footprint was 703 MB and measured process energy summed to 81.34 J. These costs are additional to the single-frequency design experiment. The study does not establish compliance between samples, radiation efficiency, a realizable dielectric fabrication process or robustness to dimensional tolerances.

## Related work and scope

The [Stanford PNGF release](https://github.com/ACME-Lab-Stanford/PNGF/tree/a3864e2841919cad9fcea1dc5478779111ff9de1) defines the reference. Bradley and colleagues studied [source sweeps with a reduced volume integral model](https://doras.dcu.ie/16708/1/BradleyIEEE.pdf). [Reduced-basis inversion](https://www.mit.edu/~cuongng/publication/pub31/pub31.pdf) also separates expensive construction from small repeated queries. The experiment here combines a constrained air inverse, material selection by reciprocity, a portable residual-preserving projection and an exact continuous decision on the stored bilinear model. Priority for the individual algebraic identities is not claimed.

Use the [API](../docs/api.md) and [reproduction guide](../docs/reproduction.md) to inspect or rerun these results.
