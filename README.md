# LIGHTCONE

**How much of a physical world do you need to compute to answer one question?**

LIGHTCONE compiles a three-dimensional experiment into a smaller numerical object that can answer many related questions. Change the design, ask for a different observation or tighten an accuracy requirement. The engine checks what it can reuse and reports when it cannot establish the answer.

[Download 0.2.0](https://github.com/nazeeh111/LIGHTCONE/releases/tag/v0.2.0) · [Volume I · How it works](papers/LIGHTCONE.pdf) · [Volume II · What survives a change?](papers/LIGHTCONE-II.pdf) · [Run an experiment](docs/api.md) · [Check a result](docs/verification.md) · [Reproduce the benchmarks](docs/reproduction.md)

![Simulated electric field above a 441-tile substrate antenna, with reflection at 41 frequencies](docs/field.png)

## Try the laboratory

This is a local research release. The laboratory, Python SDK, C++20 kernels, measurements and checkers run without a service. A browser can explore the supplied simulations without Python.

1. Save [the standalone laboratory](https://github.com/nazeeh111/LIGHTCONE/raw/refs/tags/files-v0.2.0/LIGHTCONE.html) and open it locally. You can also [download the source](https://github.com/nazeeh111/LIGHTCONE/archive/refs/heads/main.zip) and open **lightcone/web/index.html**.
2. In **Design space**, choose **See a peak missed by five frequencies**. Layout 1802 passed every original sample. The denser sweep exposed a mismatch near 25.75 GHz.
3. In **Heat probe**, move the cooling split, then move the unknown-loss region closer to the sensor. The reading can look stable after its error bound has become too wide.
4. In **Materials**, move the dielectric slider and choose **Full sweep** to check the selected design across the 41 frequencies.
5. In **Quantum**, remove a bond or field, then open **49 classes**. Export a first-crossing witness and check it with `python3 tools/verify.py lightcone-quantum.json`.

The editor can solve the selected antenna family on your device. Run this program to change a material on the editable edges.

```text
branch(1046)
sheet(0.12)
frequency(30)
```

The [23 MB family](https://github.com/nazeeh111/LIGHTCONE/raw/da04a853d78b0e193882bff1da1c8a32471eb3d5/LIGHTCONE-family.npz) and [five full projection pairs](https://github.com/nazeeh111/LIGHTCONE/releases/tag/operators-v1) are optional for Python and CLI experiments. See [disk use and recovery](docs/storage.md).

## Check one result without installing the engine

Use Python 3.11 or later. The commands below use only the standard library.

```sh
python3 tools/audit_results.py
python3 tools/verify_lattice.py examples/bulk.json results/bulk-proof.json
python3 tools/verify_budget.py examples/bulk.json results/cooling.json
python3 tools/verify_spectral.py examples/crystal.json results/crystal-proof.json
python3 tools/verify.py results/inverse-proof.json --world examples/identify.json
python3 tools/verify.py results/first-crossing.json --world examples/memory.json
python3 tools/verify_robust.py results/robust.json
python3 tools/verify_tolerance.py --verify results/tolerance.json
```

The [heat experiment](papers/03-lattice.md) uses a box a million sites wide in each direction. It bounds one probe without storing the box. Of 64 ways to split 65 units of cooling, **45 and 20** wins even if an entire distant slab has unknown nonnegative losses. The [continuous diffusion example](papers/04-spectral.md) bounds every omitted sine mode.

## Run locally

For a small source checkout, use `git clone --depth 1 --single-branch https://github.com/nazeeh111/LIGHTCONE.git`.

Use Python 3.11 or later, NumPy 2, SciPy 1.14 or later and a C++20 toolchain. On macOS use the Xcode command line tools. Run these commands from this directory.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install numpy scipy pytest
make
./lc doctor
./lc run examples/room.json
./lc run examples/heat.json --evidence-only -o build/heat.json
python3 tools/verify_heat.py examples/heat.json build/heat.json
```

Build a local wheel without network access using `python3 tools/binary_wheel.py`. An installed wheel contains the native runtime and laboratory. The separate evidence checkers, Lean proofs and research runners live in the source tree.

For edits outside the supplied 12-group family use `./lc compile`, then `./lc lab` on a machine where local loopback is enabled. The five projections occupy 325 MB. Use `./lc compile --dry-run` to estimate disk use before writing any matrices. To run automated experiments use `./lc agent` and the [JSON protocol](docs/api.md).

## Change the material beneath a fixed antenna

One [experiment](papers/06-material.md) changes 21,600 dielectric cells together. It screens 4,097 choices from a small file. A fresh three-dimensional Maxwell solve at 25.85693 GHz confirmed a reduction in reflected power from **25.47% to 2.38%**. The geometry and operating frequency matter. The integer checker proves a continuous optimum on the stored projected equations only.

```sh
./lc material results/material.json --count 4097
python3 tools/verify_path.py results/material.json results/path-proof.json
./lc run examples/patterned.json
```

The final command runs the new volume solver from the physical inputs. It keeps the fields in memory and requires no large archive. In a [41-frequency check](results/material-band.json), the edited layout passed the −10 dB screen at all 41 samples, up from 34. Reflection worsened at nine points. Behavior between samples remains open.

![The fixed antenna and changed material columns, with before and after reflection curves from 25 to 35 GHz](docs/dielectric.png)

A [follow-up on seven grids](papers/08-grid.md) found the edit still helped at the target frequency. The margin changed appreciably. Refining all three axes gave −12.19 dB for the edit and −5.63 dB for the original. The 41-frequency sweep above remains a result on the reference grid.

## Infer a material property from a sensor

A simulated instrument reads 0.2918337. How much can one spatial component of the reaction change while remaining consistent with the reading? The [inference](papers/05-inverse.md) encloses the hidden value 0.173 between 0.17298122 and 0.17302400 under explicit measurement and model allowances. Widen the uncertainty to see how a decision becomes unresolved.

```sh
./lc run examples/identify.json --evidence-only -o build/fit.json
python3 tools/verify.py build/fit.json --world examples/identify.json
./lc readings examples/identify.json examples/readings.jsonl | python3 tools/verify_readings.py examples/identify.json examples/readings.jsonl
```

The second experiment checks three independent inputs against one shared response. Two are compatible and one falls outside the attainable range. One [test run](results/inverse.json) used the same approach for 4,096 separate readings.

## Can 110 grid sizes agree on the wrong design?

![Periodic electromagnetic loss maps at five resolutions and the signed power gap](docs/resolution.png)

Open **Resolution** on the source branch. Choose 112, then switch between exact, constant and spatially varying material assumptions. Export the comparison and replay it with `python3 tools/verify.py lightcone-resolution.json`. The maps use the nominal material in all three views.

[Two periodic dielectrics](papers/14-periodic.md) give the same winner on every Fourier cutoff from 2 to 111. The winner switches at 112, switches back at 113 and switches again at 114. Two real trial functions bound the continuous three-dimensional Maxwell decision, including every omitted mode. A [separate complex-field calculation](papers/16-field-challenge.md) confirmed all three changes. The loss, periodic boundary and material error model are essential. This proof does not apply to the open antenna.

```sh
python3 tools/verify_cutoffs.py examples/periodic.json results/cutoffs.json
python3 tools/verify_oracle.py examples/periodic.json results/periodic-fields.json
```

[An open-antenna challenge](papers/13-protocol.md) separately tests a prediction made before the new field solves. [Its second forecast](papers/15-transfer.md) uses just the first completed seven-cell reading to calibrate 15 pending points and four fresh geometries.

[Twenty small certificates](papers/18-any-scale.md) cover a family with arbitrarily fine spatial structure. They show why a long run of apparently stable grids can choose the wrong material. [Nine predictions](papers/19-scale-challenge.md) were committed before a separate computation checked them. To query the case with pattern 4019, run

```sh
python3 tools/verify_family_scale.py examples/periodic.json results/period-family.json --pattern 4019 --cutoff 4018
```

[A numerical check on the open antenna](papers/22-stability.md) uses an extra random excitation, a reciprocal port correction and an independent fixed-point curl. It bounds a reversal between 24 and 98 on two finite Yee meshes under an explicit probability budget. Run `python3 tools/verify_yee.py results/yee-all.json` to replay the matrix, forcing and arithmetic from the recorded integer totals. The paper gives commands to regenerate the fields and totals.

## What information can every coarse grid miss?

[Two worlds](papers/21-twins.md) have **identical coarse Maxwell matrices and opposite continuous winners**. The missing information is the orientation of a fine material grating. The automatic search obtained the entire decision map without supplied transitions. A separate complex solver confirmed all 60 precommitted checks on three new material pairs. Holding the coarse choice fixed missed 12.

```sh
python3 tools/verify_twins.py
python3 tools/verify_atlas.py examples/twin-a.json results/twin-a.json --pattern 3253 --cutoff 3252
```

[Try the search on your own periodic pair](docs/api.md#predict-the-mesh-cutoffs-where-a-decision-changes). The proof applies to the driven, lossy periodic model with specified real permittivity errors.

## Which measurement would settle the choice?

For [nine possible combinations of gratings](papers/24-which-bit.md), the planner found a policy that needs at most two yes-or-no observations. Identifying the full configuration takes four. In an earlier design the material allowance itself could reverse the answer. The engine produces two opposite examples and isolates the ambiguous case.

```sh
python3 tools/verify_sensor.py examples/revised.json results/revised.json --bits 10
python3 tools/verify_sensor.py examples/triage.json results/triage.json --bits 011
python3 tools/audit_sensors.py
```

The measurements are mathematical observations of Fourier coefficients with a specified error. [Run the planner](docs/api.md#ask-for-only-the-observations-needed-to-decide) on another finite list of periodic materials.

## Which spins have to stay fixed?

For a [trillion-site quantum chain](papers/07-spin.md), the central spin's infinite-temperature autocorrelation first falls to one half between **0.793371474 and 0.793371482** in model time. The first nine commutators identify nine sites to protect. Arbitrary time-independent Hermitian changes acting wholly outside them preserve this bracket. This is one local observation. The full state is never materialized.

```sh
./lc run examples/memory.json --evidence-only -o build/crossing.json
python3 tools/verify.py build/crossing.json --world examples/memory.json
python3 tools/verify.py results/switches-proof.json --world examples/switches.json
```

The last experiment covers 4,096 switch settings with 49 independently checked classes. [Every fresh solve](results/spin-controls.json) produced the same bracket as its class. A connected-component and reflection baseline required 171 solves and took 125.39 seconds, compared with 40.13 seconds for the classes. Independent replay is a separate cost.

On main after 0.2.0, in **Quantum → Spectrum**, narrow a Lorentzian probe until the 25 ppm accuracy target fails. Four more commutators restore it. The [frequency study](papers/12-spectroscopy.md) explains why 23 protected sites suffice in that model and why order 21 misses the target. Run `python3 tools/audit_instrument.py` to check all three settings without the simulation package.

## Explore an entire band from a 9.8 KB file

On main after 0.2.0, open **Materials → Band map**. Move over the material and frequency map, select a point, then export it for a fresh field solve. With the native engine built, try the same model from a terminal.

```sh
./lc sweep results/cosine.json --ghz 27.125 --strength 0.3
./lc sweep results/cosine.json --frequencies 4097 --edits 4097 --stream
python3 tools/audit_spectra.py
```

A [24-solve compilation](papers/10-pencil.md) retains field data only on the edges affected by an edit, plus port readings and mass overlaps. The resulting [9,794-byte model](results/cosine.json) answered **10,000,200,001 projected queries** in one native scan at 80.9 MB peak process footprint. [A separate continuous proof](papers/11-surface.md) found a tighter answer between samples. The guaranteed compression error is below 8.25 × 10⁻¹⁰ of incident power relative to the stored projection. Error against the full field depends on the design and resolution.

## How precise does the material need to be?

On the source branch after 0.2.0, two meshes give different answers for the same antenna. Set a power ceiling and ask what range of materials can meet it on both reduced models. This calculation needs only Python.

```sh
python3 tools/verify_tolerance.py --power 1/20 3/50
```

At the problem frequency no mixture meets 5% in both projections. At 6%, they allow a relative permittivity of 2.83625 with a half-width of 0.11484. [Ten new full-field tests](papers/09-robust.md) check a related design with assumed variation of ±0.1. The worst of six field samples falls from 6.36% to 5.96% reflected power, while the original mesh alone favors the earlier design. Continuous guarantees cover the stored projections.

## Evidence and limitations

The [published substrate case](https://github.com/ACME-Lab-Stanford/PNGF/tree/a3864e2841919cad9fcea1dc5478779111ff9de1) reports roughly 50 GB for the reference precomputation. On an M4 MacBook Air the LIGHTCONE process peaked at 1.12 GB of physical footprint. It reproduced the exact tile map in 1,051 proposals. The full run took 46 minutes including imports, setup, search and reconstructed-field checks. This is a new solution of the released discrete workload. The reference factorization was not timed locally.

A follow-up search reduced the five-point objective from 98.67 to 73.58. Reflection worsened at two design frequencies. The [41-point spectrum](results/spectrum.json) gives the tradeoffs. The [family benchmark](results/family-benchmark.json) compares the entire 4,096-layout family after Green precomputation. Evaluation was 14.43 times faster than the faster independent factorization baseline, or 9.85 times with common conditioning included. These ratios do not include generating the underlying Green operator.

Read the [run record](results/antenna.json), [independent replay](results/replay.json), [surface checks](results/field-checks.json) and [verification scope](docs/certificates.md). Physical model error, mesh error and measurement uncertainty require separate evidence. The metal patterns have not been manufactured. Apple GPU execution is optional and has not been validated on this host.

## Technical reports

1. [A surface compiler for repeated three-dimensional antenna design](papers/01-surface.md)
2. [Compiling alternative futures and checking the winner](papers/02-futures.md)
3. [A local certificate for an unscreened thermal lattice](papers/03-lattice.md)
4. [When a converging mesh solves the wrong material](papers/04-spectral.md)
5. [One response curve for a family of inverse problems](papers/05-inverse.md)
6. [Changing a substrate without rebuilding the antenna](papers/06-material.md)
7. [What must be fixed to predict when a quantum spin loses memory?](papers/07-spin.md)
8. [How much of a dielectric improvement survives a finer grid?](papers/08-grid.md)
9. [Choosing a dielectric when the grids disagree](papers/09-robust.md)
10. [A frequency sweep that remembers where the material can change](papers/10-pencil.md)
11. [Ten billion evaluations, or one continuous decision?](papers/11-surface.md)
12. [How narrow a spectral line can a local calculation resolve?](papers/12-spectroscopy.md)
13. [Before the field solve, how fragile is the winner?](papers/13-protocol.md)
14. [When 110 successive electromagnetic grids pick the wrong design](papers/14-periodic.md)
15. [Can one expensive calibration rescue a mesh prediction?](papers/15-transfer.md)
16. [Separating a missing calculation from an undecidable preference](papers/16-field-challenge.md)
17. [A tolerance limit for the original antenna pattern](papers/17-material-limit.md)
18. [How long can successive grids agree on the wrong design?](papers/18-any-scale.md)
19. [Nine independent checks across the change of sign](papers/19-scale-challenge.md)

## Scope and contributions

The strongest result uses the geometry of a rectangular dielectric. Current examples also cover finite-speed waves, continuous and discrete heat equations, Stokes drag, a truss, frictionless contact and electrothermal feedback. See [the design comparison](docs/landscape.md) and [contribution guide](CONTRIBUTING.md). The source includes an experimental Metal kernel. No CUDA or distributed backend is supplied.

## License

GNU AGPL version 3 or later. See [license](LICENSE) and [attribution](NOTICE.md).
