# Program a LIGHTCONE experiment

An experiment separates a physical law, fixed inputs, editable terms and a requested observation. The first question is which data the answer actually depends on. A time-limited wave probe, a static antenna and an uncertain elliptic equation require different arguments. A response can be reused only while those arguments still hold.

The examples in this guide assume the native runtime has been built with `make` or installed with `python -m pip install .`. Use the [reproduction guide](reproduction.md) to set up the environment.

## First run

```sh
./lc doctor
./lc plan examples/room.json
./lc run examples/room.json -o build/room.json
./lc run examples/crystal.json --evidence-only -o build/sensor.json
python3 tools/verify_spectral.py examples/crystal.json build/sensor.json
```

The wave example runs 256 nonlinear experiments and verifies the selected history against direct time stepping. The crystal example asks for a point in a continuous solution. It returns a finite sine series and an error bound for that observation. Open the JSON output and inspect `steps`, `claim` and `witness`. The displayed center and radius are fractions of integers. Use Python's `fractions.Fraction` to compare endpoints exactly.

## Portable worlds

Every description below uses `"schema": "lightcone/1"` and a named law. Arrays and coordinates use x, y, z order. Integer boxes include their lower corner and exclude the upper corner. For the interval-certified laws, use JSON integers or quoted decimals and fractions for exact parameters, tolerances and uncertainty bounds. For instance, enter the rational midpoint as `"1/2"` or `"0.5"`. A bare JSON decimal could lose significant digits at parse time, so it is rejected. Grid indices, point strengths and integer fields remain integers. Files are data. They do not execute arbitrary expressions.

| Law | Editable data | Observation and acceptance |
|---|---|---|
| [steady_heat](../examples/heat.json) | Nonnegative integer reaction and signed integer source blocks | An adjoint patch, including the cells just outside it, gives an exact rational interval for a grid value |
| [sparse_heat](../examples/bulk.json) | Point loads, sinks, box size and zones of arbitrary passive loss | Infinite cubic lattice response plus finite wall and unknown-region bounds for one site |
| [identify_reaction](../examples/identify.json) | One unknown cosine amplitude, a parameter range and a meter contract | Bound every compatible parameter, establish incompatibility or report unresolved |
| [sine_diffusion](../examples/crystal.json) | Positive lengths and conductivities, cosine reaction, sine source and optional derivative direction | A value or derivative at rational fractions of the side lengths, including all omitted modes |
| [wave](../examples/room.json) | Speed squared, damping, displacement, velocity, drives and nonlinear attachments | Maximum received sum of squares in a sweep, with a fresh trajectory comparison |
| [linear_ports](../examples/linear.json) | Real dense operator, forcing, actuators, optional sensors, readout and edits | Observations, implicit Jacobians and the largest relative equation residual |
| [spin_chain](../examples/spin.json) | Translated Pauli terms and local coefficient replacements | Infinite-temperature correlation of one local Pauli probe over a finite time interval |
| [spin_crossing](../examples/memory.json) | A spin chain, threshold and desired time width | First downward passage within a verified interval of strict decrease |
| [periodic_maxwell](../examples/periodic.json) | Two dielectrics, uniform positive loss, vector drive, fabrication allowances and an optional Fourier cutoff | Lower bound on a normalized power difference for all permitted real additive errors |
| [spin_spectrum](../examples/quantum-line.json) | Pauli Hamiltonian, band, Lorentzian half-width, response and peak tolerances | Rational response functions and an interval for every band maximum |
| [spin_resolution](../examples/spectral-resolution.json) | Same chain with a width target and bracket precision | Infimum half-width supported by this moment test |
| [spin_family](../examples/switches.json) | Binary changes to a spin-crossing experiment | All first crossings covered by a disjoint partition of switching patterns |
| [patterned_substrate](../examples/patterned.json) | Frequency, mirrored mask and permittivities of vertical dielectric columns | Impedance, reflection, directivity, derivative of reflected power and full volume checks |
| [substrate_antenna](../examples/antenna.json) | Saved or literal tile map, symmetric group toggles or [individual toggles](../examples/off-axis.json) | Reflection, impedance, directivity and field checks at selected frequencies |

The antenna map has 21 rows of `x` and `.` printed from top to bottom. Tile coordinates start at the bottom left with (0,0). Mirrored toggles reflect in both axes. The center is the feed and its horizontal contacts must remain metal. For individual edits set `mirror` to false and start from a symmetric reference. A local edit recombines the appropriate parity sectors. A wide edit or a sensitive interface triggers a full conductor solve.

The JSON laws are a bounded interface. The SDK accepts custom sparse linear operators, nonlinear port controllers and arrays directly. A new law needs an implementation and a defined accuracy contract.

### Result semantics

- **certified** means the specified interval is within the requested tolerance under the named model and assumptions. Read the center, radius, scope and individual contributions.
- **checked** means the indicated residual or comparison passed. Check which observations were recomputed. A residual alone cannot generally bound solution error near a resonance.
- **estimate** means an approximation proposed a value. Confirm decisions with the original operator or a valid interval.
- **unresolved** means the method could not justify the requested decision. This can happen even when the suggested center is close.

The CLI uses exit code 2 for an unresolved result or invalid arguments. Machine-readable errors go to standard error. With `--evidence-only`, the status is inside `claim`. A physical-scope certificate requires all nonnegative uncertainty bounds in the applicable model. These are assumptions supplied by the caller. The antenna and wave APIs currently offer numerical checks, with no physical-scope certificate.

### Change a source and then change the question

```python
import json
from copy import deepcopy
from fractions import Fraction
from pathlib import Path
from lightcone import Laboratory

lab = Laboratory()
doc = json.loads(Path("examples/crystal.json").read_text())
for change in ("original", "edit", "derivative"):
    query = deepcopy(doc)
    if change == "edit":
        query["source"][2]["amplitude"] = 5000
    if change == "derivative":
        query["wrt"] = [1, 0, 0]
    result = lab.run(query)
    evidence = result["evidence"]
    claim = evidence["claim"]
    print(change, result["status"], float(Fraction(claim["center"])),
          evidence["omitted_source_modes"], evidence["steps"][0]["action"])
```

At the middle x-plane the even-x drive is invisible in the original problem. Amplifying it by a factor of 100 reuses the same point witness. Differentiating with respect to the odd harmonic breaks that invariance. The new program retains the even drive. See [the analysis](../papers/04-spectral.md).

## Ask how long a spin remembers its initial direction

The probe is a single Pauli X, Y or Z operator in an open chain. Site numbers run from zero to `sites - 1`. A key such as `YX` means Y on the left site and X on its right neighbor. Each integer coefficient is divided by twice the positive integer `scale`. A one-site term is repeated at all sites and a two-site term at every valid bond. An entry in `edits` replaces one coefficient at its left site. Each edit has `site`, `term` and `value`. Missing background terms are zero. Duplicate replacements are invalid.

```python
from fractions import Fraction
from pathlib import Path
import json
from lightcone import SpinSession, first_crossing

world = json.loads(Path("examples/spin.json").read_text())
s = SpinSession()
receipt = s.run(world)
assert receipt["claim"]["status"] == "certified"
print(s.response.at("3/2"))
print(s.response.sample([0, 0.5, 1, 1.5, 2]))
remote = dict(site=0, term="X", value=-51)
print(s.run(dict(world, edits=[remote]))["steps"])
question = json.loads(Path("examples/memory.json").read_text())
answer = first_crossing(question)["claim"]
print([float(Fraction(t)) for t in answer["interval"]])
```

`at` returns exact rational lower and upper bounds. `sample` returns approximate polynomial values for plotting. The compiled curve is defined on the interval from minus `horizon` to plus `horizon`. The scalar correlation is normalized by the Hilbert space dimension. `max_order` limits successive commutators to 30. `max_words` caps the intermediate dictionary at up to two million distinct keys. A failed expansion discards its unfinished layer. A reused prefix requires an unchanged action at every computed layer. See [the proof and limitations](../papers/07-spin.md).

For `spin_crossing`, the inner tolerance controls correlation error up to the shorter certified horizon. The outer tolerance sets the allowed full width of the first time bracket. The returned `protected_sites` list means that changes acting **entirely outside** those sites preserve the reported bracket. Any interaction touching a protected site requires a new argument. In the lab, choose **Quantum** and select the bonds and fields. Turn an interaction off to set its bit in the displayed integer code. Export gives a self-contained witness for that selected member.

For `spin_family`, switch zero is the least significant bit and applying a switch replaces the matching background coefficient. A record covers a code `c` exactly when `((c ^ representative) & fixed) == 0`. Each class has a checked first-crossing interval. The top-level interval encloses the union, so its width can exceed the tolerance for individual events. Exhausting `max_solves` returns unresolved.

## Resolve a spin line

```python
import json
from pathlib import Path
from lightcone import Spectroscopy, resolve_linewidth

instrument = Spectroscopy()
doc = json.loads(Path("examples/quantum-line.json").read_text())
evidence = instrument.run(doc)
lower, upper = instrument.response.at("3/4")
print(evidence["claim"]["peak_band"], float(upper - lower))
query = dict(doc, law="spin_resolution", precision="1/1000000")
del query["linewidth"], query["peak_width"]
print(resolve_linewidth(query, instrument)["claim"]["interval"])
```

Frequencies, widths and tolerances are integers or nonnegative rational strings. `linewidth` is the half-width of a unit-height Lorentzian. `tolerance` bounds the width of the response interval everywhere and at the peak. `peak_width` limits the span of all possible maximizing frequencies. The inverse decision uses only the uniform width test. The instrument reuses a prefix across frequency and linewidth changes and can reuse it after edits invisible to that prefix. [The analysis](../papers/12-spectroscopy.md) gives the temperature and interaction assumptions.

## Ask whether the preferred dielectric survives refinement

```python
import json
from fractions import Fraction
from pathlib import Path
from lightcone import compare_periodic, uniform_offsets

problem = json.loads(Path("examples/periodic.json").read_text())
result = compare_periodic(problem)
print(result["claim"]["winner"], float(Fraction(result["claim"]["lower"])))
coarse = dict(problem, cutoff=112)
failed = compare_periodic(coarse)
print(failed["claim"]["status"])
print(uniform_offsets(coarse, failed)["claim"])
```

Use the [input example](../examples/periodic.json) as a template. Each drive row contains three integer wave-vector coordinates followed by three real cosine amplitudes. A material has a constant and rows with a wave vector and one scalar amplitude. For cosines, use the sign with the first nonzero coordinate positive. Use integers or decimal or fraction strings. The domain is the periodic cube of side 2π. The observation is normalized dissipated power at one fixed drive. Entries in `claim` other than identifiers, counts and cutoff labels use exact rational strings for numerical bounds.

Omit `cutoff` for the continuous equations. An integer cutoff selects the cubic space of Fourier modes up to that coordinate in absolute value. The certificate also covers every intervening cube in `claim.cutoffs`. A signed mode and its negative count separately toward `max_modes`. `bits` controls the denominator of the real trial values, which is two raised to that power.

`shared` and `independent` are nonnegative pointwise magnitudes of additive real permittivity errors. A winner must have an established advantage larger than `margin`. On an unresolved receipt, `direction` is the side tested and `winner` remains unresolved. The optional `uniform_offsets` follow-up explicitly restricts both errors to constants throughout the material. It can certify either a uniform lead or two opposite preferences within the allowed box. Its reversal bracket concerns sign, without requiring the margin.

## Tune a three-dimensional dielectric

The [material study](../results/material.json) contains a compact model for one change at one frequency and one metal layout. Query it without a field archive. The first command screens 4,097 material mixtures. The second performs a new three-dimensional volume solve at one chosen mixture. A direct run of [the portable design](../examples/patterned.json) also bypasses the compact model.

```sh
./lc material results/material.json --count 4097
./lc material results/material.json --strength 0.31787109375 --check
./lc run examples/patterned.json
python3 tools/verify_path.py results/material.json results/path-proof.json
```

`strength` interpolates the relative permittivity in selected columns from `start_eps` to `end_eps`. Each x in the pattern changes the complete column of 3 by 3 by 25 dielectric cells below a tile. The remaining columns keep the starting value. The metal layout is separate. Images are written from the top row down. A full run returns the derivative of reflected power with respect to each column, in the same row order. Sum derivatives of symmetry partners for a mirrored edit.

`Laboratory.run` reuses the last air and metal factorization at a fixed geometry and frequency. It starts the next material solve from the preceding field and checks the new residual. Changing metal or frequency rebuilds the operator. The variable-volume solver requires mirror symmetry in x and y, diagonal positive real cell permittivities and a fixed rectangular grid. It compares the source, field and conductor residuals against the tolerance. It does not derive a forward error bound from them.

Use the Python API for depth-dependent edits. Here a dielectric inlay is centered under the feed. Every position in the array uses cell coordinates in x, y, z order. The returned gradients are per cell and include the four-cell average around each edge.

```python
import numpy as np
from lightcone import Board, Box, VolumeSolver, compile_material

box = Box()
metal = Board(box).read("examples/stanford.txt")
operator = VolumeSolver(box, 30.0, metal)
reference = operator.solve()
end = np.full(box.cells, box.eps)
end[27:36, 27:36, 5:20] = 2.8
path, history = compile_material(operator, reference, end, rank=6)
trial = path.predict([0, 0.5, 1])
checked = operator.solve(end, initial=reference.state)
print(trial["power"], checked.metrics["reflection_db"])
```

`MaterialPath.describe()` and `MaterialPath.read()` round-trip the reduced complex arrays. Standalone arrays carry no geometry guarantee. A study binds them to its input masks and permittivities by a checksum for accidental edits. It does not authenticate the author. The [projection proof](../papers/06-material.md) certifies a continuous optimum on a related bilinear projection of the stored basis. It does not certify the full spatial system or the minimum-residual heuristic itself.

### Change the grid without changing the design

On main after 0.2.0, a `patterned_substrate` input accepts an optional `grid` name. The supported presets are `nominal`, `outward`, `depth`, `along`, `across`, `plane` and `all`. They test exterior padding, substrate thickness resolution, one transverse pitch at a time or combinations of those refinements. The reported sensitivity always refers to one of the 21 by 21 physical columns. The code adjusts port weights and the physical voltage integral when the pitch changes.

```sh
./lc plan examples/refined.json
```

This prints the cell spacings and 9,200,340 electric components without performing the new field solve. Use `./lc run examples/refined.json` to solve the edited medium at that resolution. A grid change invalidates the material session. See [the paired observations](../papers/08-grid.md) before interpreting the decimal precision of a single solve.

### Design for uncertain material on two meshes

The source after 0.2.0 can use the nominal and all-axis projections together. At 25.85693 GHz the previous design gives a different answer on the finer mesh. To minimize the larger reflected power when the material varies, specify an absolute half-width in strength units. The strength runs from 0 to 1 and changes relative permittivity from 3.5 to 1.0 in the marked columns. The assumed `1/25` half-width therefore allows ±0.1 in relative permittivity. Use a quoted fraction or ordinary decimal for the uncertainty.

```sh
./lc robust results/material.json results/refined.json --allowance 1/25 -o build/two-grids.json
python3 tools/verify_robust.py build/two-grids.json
python3 tools/verify_tolerance.py --power 1/20 3/50 1/10
```

The first command proposes a material and includes two ready-to-run worlds in `experiments`. The status is `estimate`. The second uses only the standard library to check a continuous worst-case decision on the supplied projections. The last turns power ceilings into inner and outer sets of acceptable strengths and the corresponding maximum tolerance. For example, `3/50` means at most 6% of incident power reflected. The `inside` intervals are usable for that projected specification. A point in `outside_bound` alone may still violate it. Use the paired values in `decimal_setting` when specifying five decimal places. Rounding the center and width independently can push an endpoint outside the interval. A null entry means no positive half-width was established at that precision. See [the derivation and field checks](../papers/09-robust.md).

```python
import json
from pathlib import Path
from lightcone import plan, robust_design

base, fine = [json.loads(Path(f"results/{name}.json").read_text())
              for name in ("material", "refined")]
choice = robust_design(base, fine, "1/25")
print(choice["nominal_eps"], choice["tolerance_eps"])
print([plan(world)["grid"]["electric_components"] for world in choice["experiments"]])
```

For a persistent agent, run `./lc agent --material-pair results/material.json results/refined.json`. Send `{"op":"robust","allowance":"1/25"}` and try a different allowance on the next line. The file pair stays fixed for that process. Proposals never start an expensive field solve. Use `run` with a returned world to check its center. Additional endpoint or interior checks are separate experiments.

## Query a continuous frequency band

The source after 0.2.0 includes two compressed surfaces for the same port. Use [the smaller cosine form](../results/cosine.json) to estimate power, change the frequency grid, or keep one peak per row via the C++ kernel. Its strength coordinate changes relative permittivity linearly from 3.5 to 1 in the marked columns of [this substrate](../examples/patterned.json). The band is 25–35 GHz.

```sh
./lc sweep results/cosine.json --ghz 27.125 --strength 0.3
./lc sweep results/cosine.json --frequencies 1025 --edits 1025
./lc sweep results/cosine.json --stream --frequencies 4097 --edits 4097
./lc band-design results/cosine.json --allowance 1/25 -o build/choice.json
python3 tools/verify_band.py build/choice.json --models results/pencil.json --save build/decision.json
```

Ordinary sweeps return a sampled minimax summary. The native `--stream` option keeps only a peak and a frequency index per edit, with up to 1,048,576 values per axis. Time still grows with the number of pairs. The last two commands propose a continuous decision and independently check it against the original matrix model. Use a fresh destination for a proof. An allowance of 0 asks for the nominal solution. At 1/25, the material is uncertain by ±0.1 in relative permittivity. A different allowance can expose other adverse frequencies. A failed proof leaves the proposal unresolved.

```python
import json
from pathlib import Path
import numpy as np
from lightcone import PowerSurface, PortPencil, band_design

def load(name):
    return json.loads(Path(f"results/{name}.json").read_text())

s = PowerSurface.read(load("cosine"))
p = PortPencil.read(load("pencil")["model"])
f = np.linspace(25, 35, 501)
t = np.linspace(0, 1, 257)
table = s.sweep(f, t)                 # 257 settings by 501 frequencies
worst, positions = s.peaks(f, t)      # C++ reduction with no full table
assert np.allclose(worst, table.max(axis=1))
power, df, dt = s.power(27.125, 0.3, slopes=True)
z, dz_df, dz_dt = p.impedance(27.125, 0.3, slopes=True)
candidate = band_design([s], "1/25")
```

The frequency derivatives are per GHz and material derivatives per unit strength. A derivative has no uniform error guarantee here. `PowerSurface.read` accepts either the integer cosine ratio or the rank-20 representation. Both implement `power`, `sweep` and `observation`. The cosine representation additionally implements `peaks`. [The C++ interface](../include/lightcone/spectrum.hpp) and [C ABI](../include/lightcone/c_api.h) expect each axis normalized to the unit interval. [The Swift example](../examples/native.swift) demonstrates the same interface. Direct C callers should discard the output buffers on a nonzero return.

`./lc agent --surfaces results/cosine.json` accepts line-delimited requests such as these.

```jsonl
{"op":"sweep","ghz":27.125,"strength":0.3}
{"op":"sweep","frequencies":4097,"edits":4097,"stream":true}
{"op":"band-design","allowance":"1/25"}
```

Estimates carry the binding of the training study. This identifies which study to replay. It does not establish that the factor arrays are accurate. The verifier checks the arrays themselves. When comparing several mesh projections, supply one surface per distinct grid on a common band for the **same experiment**. Use the bound studies and common question with the independent checker to enforce that last condition. Mixing arbitrary input files at the proposal stage has no physical interpretation.

To compile a new model, create `PortBuilder(box, metal_mask, end_cells)`, then call `add(ghz, strength)` at distinct, separated frequencies. Each call returns the fresh field. Release it before starting the next sample. Retrieve the projection with `finish()`. This builder uses a fixed rectangular grid with two lateral mirrors, positive real nondispersive media, a fixed conductor mask, the existing driven port and a single edit direction. The [study runner](../tools/pencil_study.py) shows how to retain only the affected edge samples for recovery. Changing the geometry, mesh, material endpoints, port or physics requires recompiling the affected model.

### Specify a ceiling instead of the material tolerance

```python
import json
from pathlib import Path
from lightcone import PowerSurface, band_window

models = [PowerSurface.read(json.loads(Path(path).read_text()))
          for path in ["results/cosine.json", "results/cosine-all.json"]]
proposal = band_window(models, power_limit="1/10")
print(proposal["inner"], proposal["outer"])
```

The numerical proposal needs an interval proof. The [verified example](../papers/17-material-limit.md) shows the input bindings, checks and the remaining uncertainty in the projection.

## Estimate one material coefficient

Use [the inverse example](../examples/identify.json) on main. Its nested `world` specifies a fixed continuous diffusion problem. Add `t` times the product of cosines with the spatial frequencies in `harmonic`. The unknown `t` runs from minus `half_range` to plus `half_range`. Its background value can already be present in the fixed world. The output measures the change from that value.

The inner tolerance limits the absolute error of the predicted point response uniformly over this interval. The outer tolerance limits the **full width** of the recovered parameter interval. `max_degree` is an integer from 1 through 16. The sensor requires a reading and two nonnegative additive bounds, `measurement` and `model`, all in sensor units. Use a quoted decimal, quoted fraction or integer. Only continuum scope without a tangent or inner uncertainties is allowed. The mathematical inverse bound requires a positive [uniform gap](../papers/05-inverse.md).

```python
from fractions import Fraction
from pathlib import Path
import json
from lightcone import InverseSession, compile_inverse

doc = json.loads(Path("examples/identify.json").read_text())
session = InverseSession()
first = session.run(doc)
left, right = map(Fraction, first["claim"]["interval"])
assert left < Fraction(173, 1000) < right
doc["observation"]["model"] = "0.00002"
second = session.run(doc)
print(second["steps"], second["claim"]["conclusion"])

curve, witness, trace = compile_inverse(doc)
print(tuple(map(float, curve.at("1/4"))))
print(curve.locate(doc["observation"], "1/100"))
```

`solve_inverse(doc)` returns a standalone receipt. `InverseSession.run(doc)` and `Laboratory.run(doc)` retain the last curve across calls. The latter wraps the receipt in `evidence`. Only changes to the observation or outer tolerance reuse it. The curve's `at` method returns a pair of exact rational endpoints, even if the width criterion is unmet. `locate` checks both tolerances. A certified claim with `interval: null` means the full sensor band is incompatible with the model over this parameter range. Check the conclusion before accessing endpoints.

For many readings at the same probe, use [one JSON object per line](../examples/readings.jsonl). The first output line holds the full witness for the experiment, followed by the observation, tolerance and claim for each supplied row in order. Only the requested log rows enter the aggregate status. An empty or partial log fails verification. The check below needs the independently supplied log.

```sh
./lc readings examples/identify.json examples/readings.jsonl > build/answers.jsonl
python3 tools/verify_readings.py examples/identify.json examples/readings.jsonl build/answers.jsonl
```

## Model and differentiate a local change

For a sparse or dense K, a load b, an actuator matrix U, sensor matrix V, readout C and coefficient vector a, the family is

    (K + U diag(a) Vᵀ) x = b + U g,     y = C x.

The compiler factors K once. It stores H = VᵀK⁻¹U, z = VᵀK⁻¹b, P = CK⁻¹U and p = CK⁻¹b. For a new edit it solves (I + diag(a) H)c = g − diag(a)z and returns y = p + Pc. The derivative is the negative product of P, the small inverse and diag(z+Hc). Products use ordinary transposes for complex data. For a real objective |y|² use 2 Re(conjugate(y) dy). The Jacobian supplied by the engine differentiates the response, without automatically applying a loss.

```python
import numpy as np
from lightcone import LinearWorld

K = np.diag([4., 6., 9.])
U = np.array([[1., 0.], [-1., 1.], [0., -1.]])
world = LinearWorld(K, np.ones(3), U, np.eye(3))
response = world.compile()
changes = np.array([[0., 0.], [0.5, 0.2], [1.0, 0.1]])
y, loads, jac = response.solve(changes, derivative=True)
for i, a in enumerate(changes):
    np.testing.assert_allclose(y[i], world.fresh(a))
print(jac[1])
```

Use `world.evaluate(response, a)` for a full-state residual check and a fallback when the smallest singular value of the interface is below 10⁻⁷. Keep the world and compiled response paired. `response.compress(tolerance)` approximates only the readout. Its error estimate multiplies the first discarded singular value by the load norm. Floating-point SVD is outside the exact certificate path.

## A nonlinear controller with linear propagation

```python
import numpy as np
from lightcone import WaveWorld

world = WaveWorld((45, 49, 47), [(13, 23, 24), (25, 23, 24)], steps=50)
trace = world.compile()
drive = np.zeros((50, 2))
drive[0, 0] = 1.
k = np.array([0., 0.25])
def control(t, history):
    previous = history[-1] if t else np.zeros(2)
    return drive[t] - k * previous

history = trace.program(control)
np.testing.assert_allclose(history, world.direct(drive, k), atol=1e-12)
cotangent = np.zeros_like(history)
cotangent[:, 1] = 2 * history[:, 1]
d_drive, d_k, d_cubic = trace.backward(drive, k, 0., cotangent)
print(d_k.sum(axis=0))
```

The controller receives only the past port values. The built-in spring and cubic force laws have a reverse pass. Arbitrary Python callbacks do not acquire automatic derivatives. The fixed-grid update uses zero exterior ghosts. Velocity is the initial backward difference at unit time step. A changed medium can use `next_world.compile(previous=(world, trace))`. A fingerprint binds the prior medium to its impulse columns. A support test decides which columns must change. Nonzero initial conditions have a separate direct baseline.

## Antenna families

```python
from lightcone import CompiledFamily, antenna_model, predicted_reflection

family = CompiledFamily("LIGHTCONE-family.npz")
print(family.solve(1802, indices=[3])[0]["reflection_db"])
print(family.solve(1046, sheet=0.12, indices=[20])[0]["impedance_ohm"])
proposal = predicted_reflection(family, antenna_model(family), 1802, 25.85693)
print(proposal["status"], proposal["reflection_db"], proposal["slope_per_ghz"])
best = family.optimize(ceiling_db=-10)
print(best["code"], best["eligible"], best["objective"])
```

Use the [41-frequency file](storage.md). A sheet change applies to active optional edges only, in ohms per square, leaving the fixed metal ideal. The default rational fit requires the released frequency grid. It interpolates a terminated port response before applying the layout. Keep the frequency derivative and its units separate from those of the full Maxwell operator. To generate your own family, see [the streaming compiler](storage.md).

## Machine-readable local session

`./lc agent` accepts one JSON object per line over standard input. Each response has `ok` and either `result` or `error`. The transport flag indicates that the request was processed. Separately check the scientific status in `result`. Requests are serialized and the session caches only its own state. Use `--family LIGHTCONE-family.npz` to enable the family operations. Paths are specified when starting the process.

```json
{"op":"list"}
{"op":"family","code":1802,"indices":[3]}
{"op":"estimate","code":1802,"ghz":25.85693}
{"op":"optimize","ceiling_db":-10}
{"op":"reset"}
```

For a portable description send `{"op":"plan","world":...}` and `{"op":"run","world":...}` with the JSON document as the value, not a filename. For generating a heat iteration schedule use `discover` with the world and an optional integer radius. Commands, field names and numerical arguments are checked. The input protocol has no arbitrary source evaluation or network step. Executable Python programs can import the same engine for more general experiments.

## Native clients

- Run `make native-test` for the [header-based C++ example](../examples/native.cpp) and [C ABI test](../tests/abi.c).
- Run `make swift-test` for [Swift on Apple Silicon](../examples/native.swift). Its module map imports [the same C interface](../include/lightcone/c_api.h).
- Complex inputs contain consecutive real and imaginary binary64 components in row-major order. A handle owns its copy of the matrix. `lc_edit` with acceptance zero is speculative. An accepted operation advances the revision. Destroy a handle once and serialize its operations. The last native error is thread-local.
- The stable interoperability surface in this release is the documented pivot and sweep ABI. Other dynamic-library entry points support the Python package. GPU execution is optional and experimental.

## Predict the mesh cutoffs where a decision changes

A [periodic_scales program](../examples/twin-a.json) embeds a periodic Maxwell comparison with no prescribed cutoff. In each grating wave vector, ±113 stands for ±K, the same integer K ≥ 113. The other coordinates and drive wave vectors have magnitude at most 16 per coordinate. Use at most 16 cosines per medium and at most 2,048 signed modes per real field. The search tries up to `max_nodes` regions (1–256). Enter decimal and fraction parameters as strings to specify exact values.

```python
import json
from pathlib import Path
from lightcone import atlas_query, discover_scales

question = json.loads(Path("examples/twin-a.json").read_text())
proof = discover_scales(question)
for cutoff in (3251, 3252, None):
    print(cutoff, atlas_query(proof, 3253, cutoff))
```

`None` means the continuous periodic problem. Returned minima are exact rational lower bounds for the winner's advantage. They apply throughout the containing region. A partial result can have both certified and unresolved regions. The original proof is in the `evidence` field when using `./lc run` or the JSON session. Use `atlas_query` only on locally produced or checked evidence.

```sh
./lc plan examples/twin-a.json
./lc run examples/twin-a.json --evidence-only -o build/twin-a.json
python3 tools/verify.py build/twin-a.json --world examples/twin-a.json
python3 tools/verify_atlas.py examples/twin-a.json build/twin-a.json --pattern 3253 --cutoff 3252
```

Omit the cutoff to ask the verifier for the continuous case. Omit both arguments to view the complete map. Endpoints of `ranges_at_113` are integer labels. To decode a label m at a new K use `a = (m + 56) // 113` and `m + a * (K - 113)`. A null upper endpoint includes the continuum. The [twin experiment](../papers/21-twins.md) explains what information a coarse calculation may be missing.

## Ask for only the observations needed to decide

A [periodic_measurements program](../examples/revised.json) attaches up to 12 named alternatives to a common `periodic_maxwell` comparison. Each alternative adds two lists of cosine terms. `limit` bounds the observation cutoff. `noise` is the absolute additive measurement error before thresholding. The program compiles a decision tree and an independent power certificate per alternative. Setting `explain_reversals` to true also looks for opposite winners inside the permitted material uncertainties.

```python
from pathlib import Path
import json
from lightcone import design_measurements, next_measurement

policy = design_measurements(json.loads(Path("examples/revised.json").read_text()))
print(next_measurement(policy))
print(next_measurement(policy, "1"))
print(next_measurement(policy, "10"))
```

Use the real Fourier coefficient at the requested harmonic. A 1 means the measured value was at least the threshold. A 0 means it was smaller. A response can request the next measurement, identify a certified winner, flag alternative classes with a known reversal as ambiguous, or report an unresolved policy. A certified tree can include an explicit ambiguity branch. The measurement class, mathematical lower bounds and limitations are in [Which bit?](../papers/24-which-bit.md). For untrusted policies run `python3 tools/verify_sensor.py examples/revised.json results/revised.json --bits 10`.
