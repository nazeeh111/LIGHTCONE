# Reproduce an observation or a benchmark

All commands run from a LIGHTCONE source checkout. The reader can stop after any section. The first two sections need no numeric cache. Retain the supplied result files as historical records. Use a separate checkout for full regeneration because the research runners write new observations into `results/`.

## Audit an inference with plain Python

These checks need only Python 3.11 or later. The individual checkers use unbounded integers and rational numbers. A fraction such as `3/100000` denotes three divided by one hundred thousand. Every explicit uncertainty value is a bound, with omitted contributions represented by null.

```sh
python3 tools/audit_results.py
python3 tools/verify_heat.py examples/heat.json results/heat-proof.json
python3 tools/verify_lattice.py examples/bulk.json results/bulk-proof.json
python3 tools/verify_budget.py examples/bulk.json results/cooling.json
python3 tools/verify_spectral.py examples/crystal.json results/crystal-proof.json
python3 tools/verify_spectral.py examples/crystal-tangent.json results/tangent-proof.json
```

The first witness covers a fixed integer lattice. The next two use an implicit cubic lattice and compare all positive integer splits of a 65-unit budget. The last two cover a continuous sine-series equation and an observation derivative. A successful checker verifies a stated conclusion under its mathematical assumptions. Each checker accepts a world supplied separately, so changing the question cannot silently reuse an answer.

The [inverse study](../papers/05-inverse.md) adds a uniform check on main. The first command checks the bracket against an independently supplied experiment. The second checks the forward instrument simulation embedded in its own witness.

```sh
python3 tools/verify.py results/inverse-proof.json --world examples/identify.json
python3 tools/verify.py results/meter-proof.json
```

## Build and smoke-test the runtime

Use Python 3.11+, NumPy 2, SciPy 1.14+, make and a C++20 compiler. Development tests also use pytest, Node and, for proofs, Lean 4.36.0. Swift and the Metal smoke test are optional on macOS. The numerical runtime has no service dependency.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy scipy pytest
make
./lc doctor
make native-test
python -m pytest -q
python -m examples.notebook
make web-test
sh proofs/check.sh
```

Set `LEAN` to the absolute path of the Lean executable if it is outside PATH. The proof driver writes compiled objects only under `build/proofs`. Compare axiom listings with [the original output](../results/lean.txt) and [the inverse lemmas](../results/lean-inverse.txt). The examples import only the Lean standard library and the local proof files. For the Swift bridge, run `make swift-test`. For a visible Metal device run `make build/check-metal && ./build/check-metal`. Exit 2 from this last program means that a usable device or pipeline was unavailable. No GPU performance result is claimed.

Open `lightcone/web/index.html` from the checkout. Running `make lab` creates a self-contained `dist/LIGHTCONE.html` from the same data. To replay every JavaScript solve for all layouts at all five design frequencies, run `node tests/browser-solver.cjs --full`. The test compares computed responses with the saved numerical reference. The JavaScript tests do not test a browser's layout or GPU.

### Package for another local environment

```sh
python -m pip wheel --no-index --no-deps --wheel-dir dist .
python -m pip install dist/lightcone_engine-*.whl
lightcone doctor
make sdist
```

The no-index flag applies to building the package. Installation needs NumPy and SciPy. Supplying an offline wheelhouse or a prepared environment avoids any dependency download. The PEP 517 backend and direct wheel command build the same C ABI libraries. Wheels are platform-specific. Rebuild from source on other systems. Numerical libraries may use different pivot choices. Archive digests are stricter than numerical agreement.

## Check quantum spin memory

The first three checks need only Python 3.11 or newer. The signal check generates the largest word dictionary. The event check can finish at a lower order. The family check tests every free switch in each class against every nonzero word in the relevant prefix.

```sh
python3 tools/verify.py results/first-crossing.json --world examples/memory.json
python3 tools/verify.py results/spin-proof.json --world examples/spin.json
python3 tools/verify.py results/switches-proof.json --world examples/switches.json
```

In a disposable checkout with the native spin kernel built, run the following to regenerate all three receipts and compare against the two baselines. The second runner executes every setting separately. It can take much longer than the class calculation.

```sh
./lc run examples/spin.json --evidence-only -o results/spin-proof.json
./lc run examples/memory.json --evidence-only -o results/first-crossing.json
./lc run examples/switches.json --evidence-only -o results/switches-proof.json
python -m tools.spin_bench
python -m tools.spin_controls
python -m tools.lab_experiments
make web-test
```

The paper [explains the observed costs](../papers/07-spin.md). The reported binary settings are close to the probe. The 52-switch test in the suite deliberately places all changes far away to test one-class coverage. It is a boundary case, not a runtime benchmark.

## Recheck a patterned antenna without a projection cache

On main, the first two commands are small. The first uses Python's standard library. The second needs NumPy and SciPy. The last command reconstructs and tests the field independently at the proposed point. The output includes both the estimated and full impedances.

```sh
python3 tools/verify_path.py results/material.json results/path-proof.json
./lc material results/material.json --count 4097
./lc material results/material.json --strength 0.31787109375 --check
```

For the numerical studies, run in a disposable checkout. A new study requires an unused filename. The following commands regenerate the six comparisons, select the inlay, construct the response model, run fresh field checks and compare the two materials on the full frequency grid. They save JSON summaries only. The last run can resume a partial study at a frequency boundary if the experiment matches.

```sh
python -m tools.compare_volume
python -m tools.material_study --output build/edited.json
python3 tools/verify_path.py build/edited.json build/decision.json --write
python -m tools.material_band --study build/edited.json --output build/edited-band.json
```

The [recorded frequency sweep](../results/material-band.json) checks all 41 samples in two stages. It starts with the five original design points and seven around the newly identified feature. It then fills the remaining quarter-GHz grid. Recreate the figure from the stored arrays using `python -m tools.material_plot` with the optional plotting dependencies.

The [mathematics and measured costs](../papers/06-material.md) distinguish model construction, screening and full checks. Recompiled floating-point matrices can differ in their final bits. Derive the continuous decision on the local record in that case.

## Invert one probe and check many readings

Use the main branch with Python dependencies installed. These commands regenerate records in a disposable checkout. The measurement script reconstructs the background from the crystal example and inserts the hidden coefficient only into the instrument simulation. It checks the rounding bound before writing the sensor record.

```sh
python -m tools.measurement
./lc run examples/identify.json --evidence-only -o results/inverse-proof.json
python -m tools.inverse_bench
./lc readings examples/identify.json examples/readings.jsonl > build/answers.jsonl
python3 tools/verify_readings.py examples/identify.json examples/readings.jsonl build/answers.jsonl
```

The small log has two compatible rows and one incompatible row. The runner generates 4,096 different exact rational readings from 0.290 to 0.296, computes a bracket for each and validates every bracket. It also tests larger uncertainties, a reading outside the range and six fresh forward solves. Each process peak is cumulative. The [reference record](../results/inverse.json) separates one-time compilation and checking, query time and verification time after imports.

## Choose a storage budget

The [storage guide](storage.md) describes the two optional data sets. A new 41-frequency portable band needs about 23.2 MB for the final file. With an existing downloaded family on disk, run

```sh
./lc family LIGHTCONE-family.npz --code 1802
./lc family LIGHTCONE-family.npz --code 1802 --estimate-ghz 25.85693
./lc family LIGHTCONE-family.npz --ceiling-db -10
```

The first returns a worst sample near −6.01245 dB at 25.75 GHz. The second is an estimate from an interpolated response. The independent [new-frequency solve](../results/broadband.json) checked that point at approximately 25.85693 GHz. The third searches 4,096 layouts and picks code 605 among 2,366 eligible layouts. Scores in this command are means, while the five-point reference search reports a sum. The CLI requires the binary64 archive. The browser's dense sweep uses separately checked display precision.

## Check the exact five-frequency projections

[Download the data tag](https://github.com/nazeeh111/LIGHTCONE/archive/refs/tags/operators-v1.zip) and extract it next to the engine. Its `greens` directory contains five pairs of NumPy arrays and JSON metadata. Use the data directory's `SHA256SUMS` for file integrity. The [branch and tag](storage.md) serve different purposes. Only the full projection contains the bytes required here.

```sh
export PYTHONPATH="$PWD"
DATA=../LIGHTCONE-operators-v1/greens
python tools/verify_projection.py --archive "$DATA" --output build/point.json
python tools/verify_projection.py --archive "$DATA" --discovery results/discovery.json --output build/followup.json
python tools/replay.py --archive "$DATA" --output build/replay.json
python tools/bench_family.py --archive "$DATA" --output build/benchmark.json
python tools/certify_winner.py --archive "$DATA" --output build/decision.json
python tools/certify_family.py --archive "$DATA" --output build/all-intervals.json
python tools/ephemeral.py --archive "$DATA"
```

The point checks trust the stored G and L entries and independently construct the conductor mask. The playback uses fresh LAPACK solutions for every accepted and rejected proposal. The threaded LU comparison and the sequential LAPACK comparison start with the same fixed-metal Schur complement as the tree. The full interval table charges every leaf. The shorter checker uses the laboratory's proposed order only to choose which terms to evaluate first. The last command checks a fresh volume reconstruction while preserving the archived projection.

## Recreate the multiscale material test

The [artificial material](../examples/crystal.json) has 2,048 periods across one axis. It is a dimensionless example with prescribed coefficients, without calibration to a specific substance.

```sh
./lc run examples/crystal.json --evidence-only -o build/crystal.json
python tools/verify_spectral.py examples/crystal.json build/crystal.json
PYTHONPATH=. python tools/spectral_bench.py
```

The full runner updates the tangent input and its witness and expects the saved nominal receipt to be reproducible. On a different BLAS implementation first run the nominal command with `-o results/crystal-proof.json` in the separate regeneration checkout. The finite differences use nodal coefficients at nested grid points and an independently evaluated stencil residual. They are an aliasing stress test.

## Historical full antenna run

For the original five-frequency measurement use an empty archive. Allow about 1.80 GB for reconstruction data. These scripts deliberately keep more intermediates than the compact product interface.

```sh
mkdir -p work
export PYTHONPATH="$PWD"
python tools/reproduce.py --cold --archive work/greens --output results/antenna.json
python tools/discover.py --compare
python tools/fields.py
python tools/bench_family.py
python tools/replay.py
python tools/verify_projection.py
python tools/verify_projection.py --discovery results/discovery.json --output results/discovery-certificates.json
python tools/certify_family.py
python tools/labdata.py --saved
python tools/certify_winner.py
```

The first run uses the exact 111 × 111 × 101 substrate setup. It checks the released layout only after the search. Failure of the terminal map comparison or the 24 GB target exits nonzero. Fresh fields are checked against independently written discrete curls and a separate far-field integration. To test symmetry-breaking edits with an extra pair of operators run `python tools/asymmetric.py`. For matched numerical settings compare operator differences, residuals and decisions before interpreting time. The [second cold-build comparison](../results/recompile.json) shows that bitwise identities are not guaranteed even on the same host.

### Additional frequency study

The following runs can add about 3 GB of projected matrices and can take hours. The [streamed alternative](storage.md) avoids these caches for normal family construction. A fresh study should have no preexisting broadband, sensitivity or off-grid reports at its chosen output paths. The scripts that support resumption check the available prior results.

```sh
export PYTHONPATH="$PWD"
python tools/spectrum.py
python tools/atlas.py
python tools/sensitivity.py
python tools/hidden_peak.py
python tools/compact.py
python tools/band_samples.py
python tools/broadband.py --output build/new-broadband.json
```

The check of the original 36 additional frequencies compares the same two layouts without retraining. The next study uses the original 41 outputs in development and ten additional test frequencies. Times in [the atlas](../results/atlas.json) and [broadband study](../results/broadband.json) include explicitly labeled training, evaluation and verification stages. Read [the study](../papers/02-futures.md) for the distinctions.

## Two-grid material tolerance

These commands require the source after 0.2.0. They consume the small stored material paths. The first two need only Python 3.11 or later. The third runs the proposal search at a chosen allowance.

```sh
python3 tools/verify_robust.py results/robust.json
python3 tools/verify_tolerance.py --verify results/tolerance.json
./lc robust results/material.json results/refined.json --allowance 1/25 -o build/candidate.json
python3 tools/verify_robust.py build/candidate.json
python3 tools/verify_tolerance.py --allowance 1/25
```

To regenerate the fine basis, the proposal and ten independent full field observations, use unused destinations in `build`. The solver reads `examples/patterned.json`, the released nominal model from `results/material.json` and the two frozen center controls in `results/mesh.json`. Each new field is checked in memory. This run can take several hours. It needs no large projection archive.

```sh
python -m tools.robust_study --model build/fine.json --record build/decision.json
python3 tools/verify_robust.py build/decision.json --refined build/fine.json
python3 tools/verify_tolerance.py --refined build/fine.json --power 1/20 59/1000 3/50 63/1000 7/100 1/10 1/8 1/4 --save build/limits.json
```

With an intact basis and decision record, the same runner reloads completed measurements before continuing and checks them against the inputs. An interrupted basis expansion cannot be recovered from its diagnostic summary. Choose a fresh output for that basis. The separate `make proofs` target converts the checked-in polynomial signs into Lean tables in `build/proofs` and requires a corrupted record to fail.

## Continuous band and compressed surfaces

Start with a build of the native engine and a source checkout after 0.2.0. The [frequency study](../papers/10-pencil.md) and [compression study](../papers/11-surface.md) use layout 1802. The compact replay is `python3 tools/audit_spectra.py`. It needs no external packages or saved field arrays. It reuses determinant interpolation for the identical stored system inside one process. On a heavily shared machine the proof can still take minutes.

For a new run, use an unused output directory. The first command after directory creation performs 24 fresh three-dimensional field solves. It saves edge vectors for restart. Use the same cache if continuing an interruption. The other commands operate on small arrays or independently checked observations.

```sh
mkdir -p build/sweep
python -m tools.pencil_study --count 24 --output build/sweep/pencil.json --cache build/sweep/traces
python -m tools.pencil_controls build/sweep/pencil.json --save build/sweep/controls.json
python -m tools.compile_surface build/sweep/pencil.json build/sweep/surface.json --cost build/sweep/cost.json
python -m tools.compile_surface build/sweep/pencil.json build/sweep/cosine.json --basis cosine --cost build/sweep/cost-cosine.json
python3 tools/verify_surface.py build/sweep/pencil.json build/sweep/cosine.json --point 30.8652093 0.2790514534
python -m tools.band_study --pair build/sweep/pencil.json build/sweep/surface.json --design build/sweep/design.json --proof build/sweep/proof.json
python -m tools.band_controls build/sweep/pencil.json build/sweep/surface.json build/sweep/proof.json build/sweep/fields.json
python -m tools.band_study --pair build/sweep/pencil.json build/sweep/cosine.json --allowance 0 --places 8 --design build/sweep/ideal.json --proof build/sweep/ideal-proof.json
```

A new training run can differ in numerical rounding and timing. Keep the resulting inputs, surface and verification data together. The machine-independent replay uses the checked-in coefficients exactly. The diagnostic node costs include time counters, so an otherwise numerically identical study can also have a different binding. The training cache is dispensable once the projection has been checked and no further samples are planned.

For the post-training benchmarks use the following commands. The final command takes the long route and scans over ten billion projected pairs. Use `--count 4097` for a smaller check. All commands refuse to replace a completed benchmark path.

```sh
python -m tools.surface_bench results/pencil.json results/surface.json --degree 40 --save build/fixed40.json
python -m tools.surface_bench results/pencil.json results/surface.json --degree 96 --save build/fixed96.json
python -m tools.retarget results/pencil.json results/surface.json --save build/five-grids.json
python -m tools.retarget results/pencil.json results/surface.json --cosine results/cosine.json --save build/six-grids.json
python -m tools.peak_study results/pencil.json results/cosine.json --count 100001 --save build/peaks.json
```

## Other tests and examples

```sh
export PYTHONPATH="$PWD"
python tools/waves.py
python tools/heat_bench.py
python tools/lattice_bench.py
python tools/lattice_budget.py
python tools/domains.py --archive ../LIGHTCONE-operators-v1/greens
```

The last runner needs a 30 GHz projection for the feedback loop. The wave test checks the cone against unpruned responses, a nonlinear batch against six direct trajectories and sensitivities against a directional difference. The screened heat runner tests inexact proposal schedules, nonlocal changes, variable coefficients and a loss against the full sine solver. The bulk-lattice runner compares the analytical enclosure with six explicitly assembled small systems, including signed drives and a sink of strength 2²⁰.

## Interpret costs correctly

All timings are observations on one Mac. Work ran concurrently with other tasks. Scheduling, thermal management, compilation, filesystem cache and BLAS library can change them. The physical footprint and resident high-water mark are distinct process counters. They are not whole-machine memory or disk use. Energy is the per-process macOS counter when available. There is no wall-plug meter, controlled battery measurement or matched run of the original 50 GB factorization. The reported reference memory belongs to [the upstream workload](https://github.com/ACME-Lab-Stanford/PNGF/tree/a3864e2841919cad9fcea1dc5478779111ff9de1). Precision claims apply at their stated boundaries.

## Regenerate the figures and reports

Use `python -m pip install ".[paper]"` for the rendering dependencies. Then run `python tools/figures.py` to instantiate font weights and reconstruct the three scientific figures from the supplied numerical arrays. Run `python tools/report.py` for [Volume I](../papers/LIGHTCONE.pdf), then `python tools/fieldguide.py` for [Volume II](../papers/LIGHTCONE-II.pdf). The second volume draws the charts from the checked-in records for the material sweep, grid study, inverse problem and quantum experiments. Its source links pin each study to the revision that contains its data. The appendix articles and machine-readable records provide the full derivations and comparison inputs. Generating a PDF needs no Green matrix or browser.

## Check the quantum frequency decision

From the project root, the first two commands need only Python's standard library. The second also checks that the saved spectra match the exact witnesses distributed inside the three laboratory panels.

```sh
python3 tools/check_instrument.py examples/quantum-line.json results/quantum-line.json --at 0 0.75 1.02 5 8
python3 tools/audit_instrument.py
python3 tools/verify.py results/narrow-line.json --world examples/narrow-line.json
```

The last command intentionally returns exit 2. A narrower line exceeds the requested uncertainty at order 18. To generate new results with the native library, use fresh paths.

```sh
make engine
./lc run examples/quantum-line.json --evidence-only -o build/line.json
python3 tools/verify.py build/line.json --world examples/quantum-line.json
python -m tools.spectroscopy_study examples/quantum-line.json --save build/line-study.json
python -m tools.remote_spin --save build/exterior.json
```

The paired benchmark includes separate independent replay costs. See [the report](../papers/12-spectroscopy.md) for the precise scope of the result.

## Check mesh sensitivity

Use the [interval proof](../papers/14-periodic.md) and [independent calculation](../papers/16-field-challenge.md) to distinguish an error in a numerical solve from a genuinely unstable choice. From the project root these checks require Python 3.11 or later, with no numerical packages.

```sh
python3 tools/verify_cutoffs.py examples/periodic.json results/cutoffs.json
python3 tools/verify_oracle.py examples/periodic.json results/periodic-fields.json
python3 tools/verify.py results/bias-112.json
python3 tools/verify.py results/bias-113.json
```

The [test file](../tests/test_offsets.py) repeats the offset checks with independently loaded worlds. To generate new field coefficients and verify all laboratory exports, use the normal numerical environment and Node.

```sh
mkdir -p build
python -m tools.periodic_study examples/periodic.json --save build/cutoffs.json
python -m tools.periodic_oracle examples/periodic.json --radius 6 --save build/periodic-fields.json
python -m tools.offset_study examples/periodic.json build/cutoffs.json --output build
make web-test
```

The optional figure renderer uses Sharp 0.35.6 to arrange the actual nominal laboratory pixels. If that package is available, use `node tests/experiments.cjs --graphics | node tools/resolution_figure.cjs build/resolution.png`. Rendering never enters the proof.

## Rebuild the two-grid comparison

For the large runs use new result names and retain their trace directories until the column tables have been checked. Repeating each pencil command on its own output validates and resumes a partial run. The measured per-process costs are in [report 17](../papers/17-material-limit.md).

```sh
python -m tools.pencil_study --grid nominal --count 24 --output build/base.json --cache build/base-traces
python -m tools.pencil_study --grid all --count 24 --output build/fine.json --cache build/fine-traces
python -m tools.column_study build/base.json build/base-traces --save build/columns.json
python -m tools.column_study build/fine.json build/fine-traces --save build/columns-all.json --history build/subsets.json
python -m tools.compile_surface build/fine.json build/fine-surface.json --basis cosine --cost build/fine-cost.json
python -m tools.shape_fields examples/subset.json --output build/subset-checks.json --cache build/subset-traces --point 25 0.783 --point 27.575 0.703
```

For the reference subset controls, make a copy of the subset input with `grid` set to `nominal` and use a different output and cache. Append `--point 31 0.703 --point 31.5 0.783 --point 32.25 0.783 --point 35 0.703 --point 26.09 0.703 --point 25.85693 0.743` after the two points above. The exact files include timing metadata, so bindings from independent rebuilds can differ. Compare scientific values separately. For the published models, `make check-spectra` rebuilds the polynomial proofs and checks the field summaries.
