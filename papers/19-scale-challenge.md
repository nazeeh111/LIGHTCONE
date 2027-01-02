# Nine independent checks across the change of sign

The [predictions in the earlier commit](https://github.com/nazeeh111/LIGHTCONE/blob/aedd41c118f32f88bda7f17c1996114b24bb7fbc/papers/18-any-scale.md) specified nine comparisons before the numerical challenger ran. They included an untrained spatial wave number of 4019, two adjacent patterns on opposite sides of a transition, and two opposing material changes.

All nine predictions agree with the separate complex-field calculation. The [replay program](../tools/verify_scale_fields.py) also bounds each power independently from above and below. A positive difference favors the right dielectric.

| Pattern wave number | Fourier cutoff | Material setting | Bound on right minus left |
|---:|---:|---|---:|
| 178 | 177 | Nominal | [0.00002154, 0.00002156] |
| 179 | 178 | Nominal | [−0.00009753, −0.00009750] |
| 4019 | 4017 | Nominal | [−2.994272, −2.994271] |
| 4019 | 4018 | Nominal | [−0.019812, −0.019811] |
| 4019 | 4019 | Nominal | [−0.409210, −0.409209] |
| 4019 | 4020 | Nominal | [2.806663, 2.806666] |
| 4019 | Continuum | Nominal | [1.901331, 1.901332] |
| 4019 | 4018 | Left +0.001, right −0.001 | [−0.103073, −0.103072] |
| 4019 | 4018 | Left −0.001, right +0.001 | [0.063446, 0.063447] |

These are normalized dissipated powers for a fixed drive. The indicated material changes are in relative permittivity. The [full numerical record](../results/scale-fields.json) includes the finite phase solves and the quantized witnesses for exact power bounds. The challenge uses the [translated-lattice method](16-field-challenge.md) with phase indices from −7 to 7. For cutoff 4018 at pattern 4019 the solver needed 5,220 complex components per design. The largest trial without a physical cutoff used 40,500. It did not allocate an array for every coordinate in the physical Fourier cube.

All 18 individual solves together used approximately 69.37 elapsed and 2.96 process CPU seconds inside the field-solve timers. Those exclude imports, serialization and certificate replay. The largest relative residual in the truncated phase calculation was below $4.81\\times10^{-12}$. The continuum conclusion depends on the full-image variational bounds, not the small phase residual. Both the unbounded proof and these probes rely on the same analytical model. The challenge does not give an experimental validation or an independent proof of the variational principle.

The result at the transition is a warning against evaluating only comfortably separated designs. A numerical error of a few ten-thousandths of a normalized power unit could hide either switch. The independently reconstructed intervals distinguish both signs. These nine checks test a proposed general result. They cannot substitute for [the unbounded proof](18-any-scale.md).

```sh
python3 tools/verify_scale_fields.py examples/periodic.json results/scale-fields.json
python -m tools.scale_fields examples/periodic.json --radius 7 --save build/scale-fields.json
```
