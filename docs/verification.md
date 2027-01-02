# What exactly did the engine prove?

A claim needs a specified equation, input, observable and tolerance. A correct computation can answer the wrong physical question. Use the narrowest row that covers the decision.

| Claim | Evidence | What remains open |
|---|---|---|
| One periodic medium dissipates more power, including all omitted Fourier modes | [Complementary real trials](../papers/14-periodic.md) with [integer replay](../tools/verify_periodic.py), a separate [complex field check](../papers/16-field-challenge.md) and [conditional Lean inequalities](../proofs/Periodic.lean) | The prescribed periodic model, real error class and positive loss are assumptions. This proof does not cover a radiating antenna. |
| A constant material offset can reverse the choice | [Exact eight-vertex comparison and attainable counterexample](../tools/verify_offsets.py) | The bracket is for constant shifts scaled jointly. Spatially varying errors may require a different allowance. |
| The seed leads to the published tile map | [All 1,051 decisions replayed](../results/replay.json) with independent principal factorizations, then 441 tile comparisons | Entrywise or forward-norm equality to the authors' factorization |
| The reconstructed field solves the target grid to small residual | [Independent curls, boundary, port and far-field checks](../results/field-checks.json) plus smaller sparse oracles | Near a resonance, a small backward residual may coexist with large forward error |
| Two formulations agree on a fixed antenna | [Six full-volume checks](../results/volume.json) using an axial tridiagonal solver and a separate dielectric iteration | Direct comparison to the authors' factorization or continuum accuracy |
| The stored bilinear material model has a unique optimum | [Integer determinant and polynomial test](../tools/verify_path.py) over all real strengths from zero to one | Accuracy of the projection, broadband success or manufacturing feasibility |
| A reported antenna objective is enclosed | [Integer inverse defect and rational propagation](certificates.md) on the archived binary64 arrays | The projection is a trusted input. Geometry, PML and continuum errors are separate |
| One layout wins within the 12-group family | [Full conditional interval proof](ranking.md) and a [short-circuit proof](../results/winner-certificate.json) | Continuous-frequency, unselected-layout or manufacturing optimality |
| A patch answers an integer heat question | [Independent integer checker](../tools/verify_heat.py), with numerical and localization terms | A physical claim requires caller-supplied model and mesh bounds |
| A sensor and cooling allocation survive arbitrary loss in a distant slab | [Infinite-lattice enclosure and comparison](../papers/03-lattice.md) followed by [all 64 splits](../tools/verify_budget.py) | New heat sources, conductance changes, active feedback and general geometry |
| A continuous point or derivative has bounded error | [All-mode residual calculation](../papers/04-spectral.md) and [independent verifier](../tools/verify_spectral.py) | General anisotropy, complicated domains and uncertainty beyond the specified norm bounds |
| One material amplitude is bounded by a reading | [Uniform value and slope bounds](../papers/05-inverse.md), [rational endpoint check](../tools/verify_inverse.py) and [ordered log check](../tools/verify_readings.py) | Unknown spatial fields, multiple simultaneous parameters or evidence for the sensor allowances |
| A local quantum correlation is enclosed and a first downward crossing exists | [Pauli prefix, quadrature and derivative guard](../papers/07-spin.md) checked by [a standard-library verifier](../tools/verify_spin.py) | A full quantum state, other temperatures, time-dependent perturbations or events after the certified crossing |
| A spin spectrum meets a uniform tolerance and every band peak is localized | [Exact moment disk and polynomial checks](../tools/verify_spectroscopy.py), [minimum order](../results/instrument-check.json) and [conditional rational proof](../proofs/Spectroscopy.lean) | The order is minimal for the specified width test only. The preparation, static interactions and observation line shape are part of the hypothesis |
| The switch classes cover all assignments | Independent commutation tests for every free term, non-overlap and exact counts in the [family record](../results/switches-proof.json) | A new interaction touching the retained words must satisfy the commutation test again |
| A temporal edit is irrelevant to certain impulse columns | [Locality proof](../proofs/Cone.lean) and [unpruned numerical comparison](../results/wave.json) | Nonlocal force laws or physics that propagate outside the assumed stencil |

## Recheck an export

```sh
python3 tools/verify.py results/crystal-proof.json --world examples/crystal.json
python3 tools/verify.py results/cooling.json --world examples/bulk.json
python3 tools/verify.py lightcone-bulk.json
```

The last form checks an exported laboratory receipt against the input embedded in it. For an independent question, pass a separate `--world` too. Exported thermal integers are serialized as exact decimal numerators. Reading and rewriting the file through a tool that rounds integers to binary64 can invalidate it. The verifier exits 0 for a certified claim, 2 for a valid but unresolved claim and 1 for inconsistent evidence. For exact quantities in a certified input, use integers or quoted decimal and fraction strings. This avoids accidentally moving a probe onto a symmetry plane when JSON decimals are rounded by a parser.

## Verify quantum evidence

```sh
python3 tools/verify.py results/first-crossing.json --world examples/memory.json
python3 tools/verify.py results/switches-proof.json --world examples/switches.json
```

The verifier recomputes integer Pauli moments and an exact rational moment factorization. It checks the uniform radius independently of the native C++ code. The [Lean proofs](../proofs/Spin.lean) cover prefix preservation, a quadrature implication for finite rational sums and a conditional slope argument. The mathematical derivation establishes why those conditions apply. The timing history and reasons for abstention are diagnostics. An unresolved result makes no positive claim.

A different Hamiltonian may have different later moments and a different exact signal. For a time-independent perturbation supported entirely outside the protected set, both signals satisfy the same earlier interval guarantee. This is an error-bounded observation, not an assertion that interactions propagate at a sharp finite velocity.

## Check a robust material choice

```sh
python3 tools/verify_robust.py results/robust.json
python3 tools/verify_tolerance.py --verify results/tolerance.json
```

The first checker matches the question, material masks, grids and stored projections, reconstructs power ratios by exact arithmetic and tests a minimax enclosure. It then checks the consistency of ten reported field solves with their impedance, reflection, derived power, projected estimates and residual summaries. Reproducing the curl residuals requires fresh field arrays. The second checker recomputes feasible material intervals for each ceiling, including cells whose sign is unresolved at the requested depth.

The Lean build separately checks the rational sign implication and closed-interval coverage for the converted data, including both endpoints. A damaged leading coefficient must fail. Neither the conversion from the physical problem nor the continuum electromagnetic field is verified by Lean. The [tolerance study](../papers/09-robust.md) identifies those boundaries. The exact polynomial calculation treats the binary64 coefficients as inputs, independent of how accurately they represent the field.

## Check a spectrum without trusting the optimizer

```sh
python3 tools/audit_spectra.py
python3 tools/verify_band.py results/band-proof.json --models results/pencil.json
python3 tools/verify_surface.py results/pencil.json results/cosine.json --point 25 0 --point 30.8652093 0.2790514534
```

The first command is an aggregate replay. The others select individual claims. Given the stored matrices, the exact routines reconstruct an integer rational transfer and test a continuous frequency and material domain. The material setting is an absolute fraction from the starting dielectric toward air. `--point` accepts ordinary decimals or rational strings. The output encloses the projected power for those rational inputs. Only after a successful check can the displayed uniform bound be used for the exact compressed expression. A plotted double-precision value is still an estimate.

For an edited output, pass the changed study, the new surface and the intended question together. The checker needs both the study identity and the recomputed error bound. The compressed model on its own cannot validate its source. The [Lean result](../proofs/Ratio.lean) proves rational implications for the perturbation of a ratio, a series norm and extrema. The conversion into polynomial coefficients and from a field solve to a reciprocal pencil, as well as the C++, Python, JavaScript and GPU runtimes, remain outside that proof.

The ten-billion-pair scan produces a sampled maximum per material and publishes 14 row witnesses. The aggregate checker establishes those maxima on the exact integer cosine quotient and proves the global sampled winner on the projection by charging both sides of the compression allowance. Only a fresh run compares the floating outputs for every reported location. The performance counters are observations, with internal plausibility checks only. An independent continuous minimax proof covers the coefficient model. It cannot upgrade sampled errors against the real-space field calculation to uniform bounds.

For a rapid standalone check of a decision on the cosine quotient run `python3 tools/replay_cosine.py results/band-proof.json results/cosine.json`. Append `--models results/pencil.json` to check the source binding, independently establish the error allowance and recover the decision on the stored matrix projection.

## Check an inverse decision

```sh
python3 tools/verify.py results/inverse-proof.json --world examples/identify.json
```

The checker reconstructs all coefficients of the field residual through one degree beyond the trial. It separately checks the proposed observation polynomial, error contributions, derivative floor and bracket. A verified incompatibility claim has a null interval. A **certified** bracket contains the unique root for each ideal reading allowed by the uncertainty interval. The result can include extra parameters and does not assert that every parameter in the bracket is admissible.

For an ordered series the [log verifier](../tools/verify_readings.py) checks this common witness once. Every input must agree exactly with the separately supplied row and each answer must satisfy fresh rational inequalities. The single check and the log check trust the analytic inverse bound and the stated measurement and model limits. Neither consumes the solver's timing or iteration history. The [rational Lean lemmas](../proofs/Inverse.lean) cover the endpoint implications and uniqueness under strict increase. Existence for the continuous problem follows analytically from continuity and bracketing.

## Why a small heat patch can suffice

Let A = D + m on a finite box with the positive six-neighbour Dirichlet Laplacian D and nonnegative diagonal m. A constant comparison function gives an infinity-norm inverse bound of 1/min(m) when the minimum is positive. For side count n on the shortest axis, the comparison function (i+1)(n−i)/2 gives a second bound of (n+1)²/8. Include both faces and take the smaller valid bound B. Then ‖u‖∞ ≤ B ‖f‖∞.

The solver proposes a sparse dyadic adjoint z for point p. Its trial value is zᵀf. By symmetry,

    u(p) − zᵀ f = (eₚ − A z)ᵀ u.

Compute the absolute residual sum inside the patch and the cut-face contribution outside separately. Multiply each by the solution bound. The result bounds the numerical and localization errors even if the candidate came from an inaccurate kernel. The independent checker enumerates each neighbour, including the exterior zeros. A changed world must re-establish the complete inequality. A rejected patch can grow until it spans the box or can be quantized more finely. This approach lost to the full sine solver when the comparison bound grew too large.

If a source perturbation is at most dF and a reaction perturbation is at most dm ≤ min(m), the perturbed inverse bound uses min(m) − dm. Apply it to dF and dm B ‖f‖∞ separately. Physical scope also needs model and mesh assumptions, in units of the observable. A missing bound remains unknown. No uncertainty in this experiment came from a laboratory instrument.

## Mechanics of the Lean check

The Lean 4.36 files import the standard library. The proof build runs with `sh proofs/check.sh`. It checks general algebraic results and two concrete interval tables. For the latter, [the converter](../tools/decisions.py) reads every endpoint, including the exact rationals behind the saved binary64 numbers, and rounds lower bounds down and upper bounds up to multiples of 10⁻¹². Its outputs are explicit Lean lists with stable input digests in [the kernel record](../results/lean-tables.txt).

[Decision.lean](../proofs/Decision.lean) defines an executable Boolean check and proves its soundness for any scores covered by the input intervals. The generated files use `decide +kernel` to establish acceptance of the concrete lists. The resulting conditional theorems ensure at least 0.05142491 separation for antenna code 1046 and at least 0.000000982 separation for the 45/20 cooling allocation. Cooling list index 44 denotes 45 units at the first sink because indexing starts at zero. A negative control gives a rival a zero lower endpoint and requires the kernel to reject that table.

These proofs do not verify the JSON parser, conversion code, numerical kernels, compiler, machine or the full analytical derivations. They prove the comparison once interval coverage and the binding from input records to the generated tables are established. A client can inspect the generated Lean files in `build/proofs`, reproduce the bounds using the independent checkers, and compare the hashes with the recorded run.

## If the answer comes from a GPU

For steady heat, the candidate is an array of numbers on a patch. Round finite values into a guarded dyadic range. Recompute the complete residual using a separate CPU implementation. A fast kernel controls time to a candidate. Its result cannot authorize acceptance. The same principle applies to projected-current proposals through the defect inequality. The experiment on this Mac exercised CPU-generated candidates and deliberately damaged witnesses. An actual Metal dispatch remains unvalidated in the originating environment.
