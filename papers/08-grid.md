# How much of a dielectric improvement survives a finer grid?

**A paired follow-up to the substrate design experiment**

The [previous sweep](06-material.md) found a change to the material under layout 1802 that reduced the reflected power fraction at 25.8569304676 GHz from 0.25474 to 0.02383. That result held the discrete electromagnetic model fixed. Here we leave the chosen material and the metal unchanged and vary the discretization. The improvement survives all seven paired checks at that frequency. Its size changes appreciably.

## Question and numerical controls

The design comes from [the original experiment](../examples/patterned.json). We freeze the edit strength at 0.31787109375. The changed columns have relative permittivity 2.705322265625. The remaining substrate is 3.5. Each grid gets two complete volume solves, one for a uniform material and one for the changed material. The two right-hand sides share an air and conductor factorization within each grid. Every new grid rebuilds it.

Keep 21 by 21 tiles of side length 0.5 mm, a square 10.5 mm footprint and a substrate thickness of 25/18 mm. Let $h=1/6000$ m be the reference length unit. If a tile spans $a$ cells along the feed and $b$ cells across it, the lateral spacings are $3h/a$ and $3h/b$. For $m$ layers the depth spacing is $25h/(3m)$. The calculations use the same physical length unit for the stretched exterior and the same nominal radiation integration surface. The [mesh generator](../lightcone/refinement.py) approximately compensates for extra taper cells by increasing the padding along refined axes. Exterior grid locations need not coincide.

The finite current port needs its own refinement prescription. In the reference mesh the x-directed drive covers three segments in x and two dual cells across y. These two transverse cells represent the interval $[-h,h]$. For a new y spacing $h_y$, each weight $w_j$ is the overlap length of its dual cell with that interval divided by $h$. The sum is two, and the same weights distribute the source and average the readout. For example, the four nonzero weights at five cells across a tile are 0.4, 0.6, 0.6 and 0.4. With unit current density per weight, the feed normalization and readout are

$$
 I = 2 h_y h_z, \qquad V = -\frac{h_x}{2}\sum_{i,j} w_j E_x(i,j), \qquad Z=V/I .
$$

This implements a finite-width sheet representation. The distribution across depth stays on one staggered plane. The numerical bottom loss coefficient stays fixed on that plane. We have no measured conductor fit. Other feed or conductor models can shift the answers. The physical width and integrated current normalization are more important than keeping the same number of source edges.

In the unchanged directions the study recomputes the physical spacings by a ratio. On the original depth this gives 0.33333333333333326 in units of $h$, one binary64 step below the released 1/3. The paired reference results agree with the original volume solves to less than 0.00000001 dB.

## Observations

Each row is a fresh pair of simulations at the same frequency. The reported dB value is 20 times the base-10 logarithm of the magnitude of the reflection coefficient. Lower is better for impedance matching.

| Check | Cells per tile in x and y | Depth layers | Electric components | Uniform dB | Edited dB |
|---|---|---:|---:|---:|---:|
| Reference | 3 × 3 | 25 | 3,664,100 | −5.9390 | −16.2295 |
| More exterior padding | 3 × 3 | 25 | 5,569,956 | −5.9390 | −16.2291 |
| Depth | 3 × 3 | 49 | 4,832,740 | −5.9355 | −16.1348 |
| Along feed | 5 × 3 | 25 | 5,258,180 | −5.8817 | −14.7836 |
| Across feed | 3 × 5 | 25 | 5,258,180 | −5.4632 | −13.4574 |
| In plane | 5 × 5 | 25 | 7,545,764 | −5.6027 | −12.3522 |
| All axes | 5 × 5 | 41 | 9,200,340 | −5.6327 | −12.1881 |

The [full record](../results/mesh.json) contains complex impedance, directivity, field checks, solver iterations and counters. Adding eight exterior cells per side changes the edited reflection by about 0.00043 dB. Increasing the number of layers from 25 to 49 changes it by 0.095 dB. In-plane resolution matters much more in this test. Refining along the feed changes the edited value by 1.45 dB. Refining across the feed changes it by 2.77 dB.

The apparent margin to the −10 dB specification drops from 6.23 dB to **2.19 dB** in the all-axis test. This argues against inferring physical precision from agreement between two solvers at a single resolution. The larger-grid result concerns the originally targeted frequency. Locating the new maximum over the entire band would require a new search.

The largest measured real-space check ratio across the fourteen solves was below $1.77\times 10^{-9}$. The solver uses [an independent field check](../lightcone/check_maxwell.py) for discrete curls, material assembly and far-field integration. [Small-grid comparisons](../tests/test_mesh.py) include a separate sparse solve at each refined port pitch, a nonuniform medium and a derivative comparison. The tests do not establish continuum error bounds or asymptotic convergence. Only two distinct lateral pitches have been used.

## Cost and reproduction

The sums of the seven setup counters and fourteen solve counters were 7,413.06 seconds wall and 317.50 seconds process CPU, with approximately 104.96 J on available process energy counters. Times exclude imports and writing the summaries. The stages ran in several processes. Reported peak memory is cumulative within each process, and the largest physical footprint was 2,148,288,552 bytes. These timings include the real-space check. They are observations on one machine with a large difference between CPU and elapsed time.

The CLI can plan the largest design before allocating field arrays. These commands use the source checkout after 0.2.0. The last command creates a new paired table or resumes its already completed grids. A full rerun can take hours. No bulk projection archive is needed.

```sh
./lc plan examples/refined.json
./lc run examples/refined.json -o build/refined-field.json
python -m tools.mesh_study nominal outward depth along across plane all --output build/resolution.json
```

[The API guide](../docs/api.md) lists the grid names and provides single-point use. A different grid is a different numerical experiment and must invalidate the previous air and conductor factorization.
