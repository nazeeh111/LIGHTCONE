# A surface compiler for repeated three-dimensional antenna design

LIGHTCONE technical report 1 · Computational experiment · December 2026

## Abstract

Can a personal computer repeat a full-wave antenna design whose reference precomputation calls for about 50 GB? We reproduced the 21 by 21 metal pattern of the Stanford PNGF release, starting from two feed tiles. Our largest dense boundary system has 3,591 rows. The full nonuniform Yee grid has 3,664,100 electric unknowns. The process peaked at 1,118,602,536 bytes of macOS physical footprint, including search and field reconstruction. Five independent evaluations of the original finite-difference equations yielded residuals below 2.4 × 10⁻¹¹ relative to the combined row-scaled feed and induced currents. In a follow-up experiment, changing groups of tiles reduced the five-frequency objective by 25.4%. The comparison concerns the released numerical model. It does not establish fabrication accuracy, a continuous-band guarantee or a universal bound on memory.

## Question and reference

Sun and colleagues project a fixed Maxwell environment onto a design region and update candidate layouts through low-rank changes. Their [paper](https://www.nature.com/articles/s41467-026-69477-y) and [released implementation](https://github.com/ACME-Lab-Stanford/PNGF/tree/a3864e2841919cad9fcea1dc5478779111ff9de1) define our target. The release documents roughly 50 GB at peak for the precomputation. The source uses single precision for the augmented sparse factorization and double precision for other parts. The 50 GB value is a reported reference, never a locally measured denominator.

We asked which parts of that precomputation can be eliminated analytically while preserving the discrete source and observation. The answer depends on material geometry. The open boundary is a rectangular, stretched, separable grid. The dielectric is a finite rectangular inclusion. Only the upper surface changes during optimization. We exploit each fact separately.

## Fixed experiment

We follow the [grid and materials](https://github.com/ACME-Lab-Stanford/PNGF/blob/a3864e2841919cad9fcea1dc5478779111ff9de1/acmefdfd/main.cpp) and [objective](https://github.com/ACME-Lab-Stanford/PNGF/blob/a3864e2841919cad9fcea1dc5478779111ff9de1/pngf-opt/main.cpp) at that revision.

| Quantity | Configuration |
|---|---|
| Mesh | 111 × 111 × 101 cells, nonuniform beyond the central region |
| Smallest spacing | h = 1/6000 m in plane, h/3 through the substrate |
| Dielectric | 63 × 63 × 25 cells, relative permittivity 3.5, eight-point interface average |
| Extent | 10.5 mm square, 25h/3 = 1.38889 mm thick |
| Boundary | 10 absorbing layers per face, exponent 3.5, strength 100, zero outer tangential field |
| Bottom | finite ground, relative permittivity 1 − 10¹²i on covered tangential edges |
| Design | 441 tiles of 3 × 3 faces, perfect conductor on the union of each tile’s tangential edges |
| Source | six central x edges, uniform unit current density, 50 Ω reference |
| Observations | voltage and broadside radiation, Simpson quadrature on six interpolated 73 × 73 faces |
| Frequency | 25, 27.5, 30, 32.5, 35 GHz |

For frequency f let ω = 2πf. Use the exp(iωt) convention. The dimensionless wave number squared is κ² = ω²μεh² with the vacuum constants from the release. The electric curl uses the cell widths. The magnetic curl uses the distances between cell centers. The row-scaled equation checked in real space is

    A E = E − εᵣ⁻¹ curl_H μᵣ⁻¹ curl_E E / κ² = −J / (iωε εᵣ).

The curls in this display use lengths divided by h. The material tensors include the coordinate stretching. Constants in the far-field transformation use the separately specified vacuum speed and impedance. The broadside co-polar amplitude F integrates the y component of −n × E plus the wave impedance times the x component of n × H, weighted by exp(i k₀ z). Reflection symmetry cancels the other polarization. The independent integration evaluates both.

## Construction

### 1. Restrict the source sector

An even x-directed current on the centered feed excites electric components with parities (+,+), (−,−) and (−,+) under x and y reflection. The folded basis sums reflected copies divided by the square root of their multiplicity, including correct weights for edges on a mirror. Even and odd here refer to the component value, including the reflected vector direction. The 8,064 tangential top edges reduce to 2,016. The complete dielectric surface contributes 7,119 degrees of freedom after assigning each shared edge once. Off-center drives or asymmetric edits need other sectors. The mirrored Board interface rejects such maps. An additional solver recombines four lateral sectors for asymmetric edits to an initially symmetric layout.

### 2. Eliminate the air

Let D be the first-difference incidence matrix with exterior nodal zeros, scaled on the left by inverse square roots of stretched cell lengths and on the right by inverse square roots of stretched dual lengths. For each axis solve DᵀD V = V diag(p²) and set U = D V diag(1/p). Append the normalized constant edge mode when allowed by parity. Its nodal partner vanishes. The PML makes the basis complex. Reciprocity here uses an ordinary transpose. Conjugating the eigenvectors changes the problem.

In the tensor basis each gradient becomes multiplication by its modal number. Set s = pₓ² + pᵧ² + p_z². The curl-curl matrix is sI − ppᵀ. Its inverse after subtracting κ²I has symbol

    H(p) = (I − ppᵀ / κ²) / (s − κ²).

Multiplication verifies this formula directly using pᵀp = s. Face-to-face blocks of the boundary Green operator G follow by restricting the tensor factors to tangential edge coordinates. For a given pair of faces form, on each axis, the products of a target basis row and a source basis row. Contract the two axes with the shortest output lengths first. This avoids the volume-by-boundary matrix. The nodal and edge factors are exchanged for magnetic traces.

### 3. Replace the interior

Let B denote the tangential boundary and I the interior. Block elimination leaves the response on B unchanged if the interior stiffness is replaced by its Schur complement K_BB − K_BI K_II⁻¹ K_IB. Subtract the air-box complement before inserting the dielectric one. For interior modes with zero tangential boundary field, the curl of the inverse times the transpose curl has symbol (sI − ppᵀ)/(s − κ²εᵣ). The difference of the two complements consists of

* a boundary mass change −κ²(εᵣ−1) times the fraction of the edge’s dual cell within the dielectric, and
* the negative of the difference of the two magnetic responses between signed, nearest-layer traces of the boundary curl.

At a ridge the fraction is one quarter. A node on a cavity wall has zero interior nodal trace. These two rules avoid counting shared edges twice. Let Δ denote the resulting change. Solving (I + ΔG)q = j and returning Gq implements the modified boundary inverse by substitution. The actual source scaling in these units is −iωμh². Near a pole of either auxiliary Dirichlet problem the representation can lose accuracy. Reject failed mode and reciprocity checks. For a new geometry, test full residuals before accepting a result.

### 4. Break thickness symmetry last

Temporarily remove the ground. The resulting problem commutes with reflection in the midplane. Solve the even and odd sectors independently, with 3,528 and 3,591 surface variables. If their projected responses are G₊ and G₋, define A = (G₊ + G₋)/2 and B = (G₊ − G₋)/2. A maps a top excitation back to the top, B maps it to the bottom. For a diagonal bottom impedance Z and a unit top source the bottom current is Y = −(A+Z)⁻¹B. The grounded top response is A+BY. The code includes the original substrate fraction in Z so the ground replaces that material. Equivalent currents on the air boundary can be reconstructed by undoing the two projections. Reconstruct the interior by solving the driven cavity modes with the recovered tangential values. No Fourier mode is intentionally discarded.

Storage scales as the square of the boundary size, with dense factorization work cubic in that size. For comparable side lengths L this is O(L⁴) storage and O(L⁶) dense work. Sparse direct solvers can have those same orders. This experiment reduces constants, removes volumetric sparse assembly and preserves tensor factors during projection. It offers no asymptotic guarantee against a well-ordered sparse solver.

## Reusing the trace

Let P be the active metal edges, p the folded drive, and j the total current. Then j differs from p only on P and G_PP j_P = −G_PF p_F, where F denotes free edges. A fresh solve uses only this principal block. For many edits append rows and columns for pᵀG and the far probe. Active constraints can be reversed by keeping a signed auxiliary border. When C changes, the proposed measurement changes by −M_obs,C M_CC⁻¹ M_C,drive. The candidate needs no other rows. Acceptance appends skinny factors. Compaction applies their product to the stored response once a width budget is reached.

An early implementation substituted the transpose of one floating-point factor for the opposite side of the update. Repeated reversals on a poorly conditioned synthetic problem amplified the asymmetry. The implementation now computes both sides independently. A small pivot, nonfinite measurement or failure of a fresh solution check is an unresolved calculation. The pivot test is a safeguard, never a condition-number certificate.

For a family of decisions we use a second strategy. Eliminate all permanently fixed metal first. Label each remaining edge by the set of tiles able to constrain it. On the metal branch eliminate every edge incident to the current tile. On the empty branch remove the tile from each set and discard an edge when its set becomes empty. In either child, subsequent decisions see exactly the same Schur complement they would see after applying the prefix and retaining only still-relevant coordinates. This follows by induction from successive block elimination, assuming the required pivots exist. Sharing an edge implements logical union. The tree visits every assignment and retains only the current recursion path. Late branches can be extremely small. Arbitrary high-rank material changes can erase this advantage.

## Experimental results

The host reported ARM64 macOS, 10 active processors and 34,359,738,368 bytes of memory. NumPy used Accelerate. A fresh archive was built one frequency at a time. The signed seed −514213645 was mapped to a 32-bit MT19937 sequence with multiply-high rejection sampling. Neither the starting board nor the proposal generator reads the final reference layout.

| Stage | Wall seconds | Process CPU seconds | Process energy estimate, J |
|---|---:|---:|---:|
| Precomputation, disk writes and hashes | 1418.42 | 140.86 | 52.52 |
| Reading the response set | 3.57 | 0.36 | 0.15 |
| Optimization, including five fresh solves across the band | 1080.80 | 43.86 | 17.29 |
| Lift and field checks | 230.97 | 10.59 | 4.39 |

The process took 2,764.07 s including imports. Native compilation and a separate exact certificate pass are additional costs. The energy counter is per process and excludes the rest of the machine. The host ran other work, including follow-up experiments. CPU and wall times differ substantially. These times describe this run. We make no speed comparison to the authors’ machine. The peak footprint uses the greater of the recorded lifetime physical footprint and resident high-water mark. These counters refer to one process. Archive bytes occupy disk separately.

The optimizer tested 1,051 proposals, accepted 95 and exhausted its final move list. All 441 bits matched the reference. The five-frequency sum of 200|S₁₁|² + (15−D)² fell from 1396.70956 to 98.67284. D is linear broadside directivity. Reflection in dB is 20 log₁₀|S₁₁|.

| GHz | Reference layout dB | Follow-up dB | Reference D | Follow-up D |
|---:|---:|---:|---:|---:|
|25|−13.39|−13.86|7.812|8.374|
|27.5|−18.74|−17.52|10.838|12.144|
|30|−20.83|−24.99|11.990|13.240|
|32.5|−18.26|−16.95|14.335|14.857|
|35|−17.41|−20.19|14.719|14.776|

Starting at the reproduced map, the best single group scored 98.73198. Of 7,021 two-group edits, 17 improved the objective. Three rounds of paired moves reached 79.70235. A 12-group family chosen from the final ranking gave 4,096 assignments with 186 remaining electrical edges. Its minimum scored 73.58004 after independent refactorization. This is the numerical minimum among the evaluated assignments. It is a candidate for further testing. In particular, reflection degraded at two of five design points.

The [five-frequency study](../results/family-benchmark.json) measured each method three times per frequency. Summing the medians gave 16.088 s for the tree, 232.137 s for parallel independent pivoted LU and 237.884 s for the LAPACK baseline. The faster independent comparison gives 14.43× during evaluation and 9.85× when the shared 8.324 s of conditioning is included on both sides. Component differences were below 1.45 × 10⁻¹¹. Timing excludes full-world compilation, fresh verification and generating the independent index lists. The [ranking check](../docs/ranking.md) bounded all 4,096 scores and separated the best upper endpoint from the next lower endpoint by over 0.05142491 for the stored five-frequency systems.

On the [41-frequency grid](../results/atlas.json), layout 605 minimized the average score. Among 2,395 layouts meeting −10 dB at the design frequencies, 29 failed the denser screen. A [fresh field solve](../results/broadband.json) on layout 1802 returned −5.93898 dB at 25.85693 GHz. The point came from a rational interpolant of the switched-edge operator. Sampled agreement does not cover the entire band.

## What was checked

A small independently assembled sparse Maxwell operator provides an oracle for the trace and field lift. The large checker constructs staggered coordinates, materials, two discrete curls, physical port support and a separate real-space Huygens integral. It reports a backward residual scaled by the norm of the row-normalized right-hand side including both feed and induced currents. Relative to the field norm the largest value was below 2.34 × 10⁻¹⁰. This is a different quantity from forward error in an ill-conditioned problem. Across both geometries the largest residual relative to the combined current was 2.36 × 10⁻¹¹ or less. A [fresh replay](../results/replay.json) of all 1,051 proposals confirmed 95 acceptances and 956 rejections. A separate integer inverse-defect test certifies the stored projected equations. Its trusted inputs include the matrix entries, so it cannot certify the projection itself. We have no bitwise or direct norm comparison with the authors’ MUMPS-generated matrix, no mesh convergence result for this antenna and no measurement on a manufactured device.

The method combines known ideas in [projected scattering via augmented partial factorization](https://github.com/complexphoton/MESTI.jl), [differential surface admittance](https://backoffice.biblio.ugent.be/download/8629635/8629637), tensor diagonalization and [static condensation](https://docs.fenicsproject.org/dolfinx/v0.10.0/python/demos/demo_static-condensation.html). The concrete contributions tested here are the discrete air-box replacement on this Yee grid, closing the asymmetric surface after three parity projections, and a branch tree that eliminates shared edge constraints at their last use. A claim of priority would require a wider literature comparison.

## Reproduction

Use [the runner](../tools/reproduce.py), [the follow-up search](../tools/discover.py) and [the independent projection checker](../tools/verify_projection.py). Machine-readable records preserve the [original trajectory](../results/antenna.json), [pair and tree search](../results/discovery.json), [original certificates](../results/certificates.json) and [follow-up certificates](../results/discovery-certificates.json).
