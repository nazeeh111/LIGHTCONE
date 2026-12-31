# Why compile an observation?

A device engineer tunes five frequency samples, then a denser sweep exposes a mismatch. A controls engineer changes one attachment and repeats the same propagation. A thermal engineer does not know the loss coefficient far from a sensor. In each case the expensive question is whether the proposed change invalidates an earlier decision.

The following is a design comparison from primary documentation. The workflow gaps are hypotheses informed by the experiments in this repository. No customer interviews, revenue estimates or cross-vendor speed claims are implied.

## Electromagnetic and industrial workflows

| Existing approach | What it gives a scientist | The question LIGHTCONE takes on |
|---|---|---|
| [Sun et al., PNGF](https://www.nature.com/articles/s41467-026-69477-y) and the [released workload](https://github.com/ACME-Lab-Stanford/PNGF/tree/a3864e2841919cad9fcea1dc5478779111ff9de1) | A Green matrix amortizes the static Maxwell background across design edits | Can the projected matrix itself be built under laptop memory limits, and can a finite design choice be checked independently? |
| [Augmented partial factorization](https://arxiv.org/abs/2205.07887) and [MESTI](https://github.com/complexphoton/MESTI.jl) | Factor a sparse augmented operator to obtain selected input-to-output maps for many channels | Can a rectangular environment be eliminated before constructing a volumetric sparse system? The separable structure is essential here. |
| [Meep adjoint solver](https://meep.readthedocs.io/en/latest/Python_Tutorials/Adjoint_Solver/) | Broadband gradients with forward and adjoint time stepping | When controls are discrete tiles with shared edges, can we compare reversible edits and bound a finite ranking instead of relying on a local gradient? |
| [HFSS interpolating sweeps](https://ansyshelp.ansys.com/public/views/secured/electronics/v261/en/Subsystems/HFSS/Content/HFSS/InterpolatingFrequencySweepsinHFSS.htm) | Estimate broadband behavior from selected solved frequencies | Can one interpolate a reusable electrical environment across thousands of edits and then confirm a predicted failure by a new field solve? |
| [COMSOL parametric studies](https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_solver.36.011.html) | Organize parameter sweeps and solver state within a model | Which numerical objects remain valid when the user changes the question, and which error sources still lack a bound? |
| [FEniCSx static condensation](https://docs.fenicsproject.org/dolfinx/v0.10.0/python/demos/demo_static-condensation.html) | Eliminate local degrees of freedom before solving the global system | Can a compiler continue eliminating variables as decisions become fixed, sharing work among branches? |
| [OpenFOAM adjoint optimization](https://www.openfoam.com/documentation/files/adjointOptimisationFoamManual_v2312.pdf) | CFD sensitivities and geometry optimization | Can a localized resistance inverse problem be solved repeatedly with only small changes to a projected system? The current transfer is a steady linear Stokes cavity. |

The antenna result depends on a structured, finite dielectric and a narrow set of edits. An unstructured mesher, broadband adjoint workflow or industrial material library could be more useful for a new device. The deciding tests are a successful first compilation, the cost of the next edit, stability near a pole and whether the evidence can be checked outside the solver.

### A fair test against an established engineering workflow

HFSS already supports [adaptive broadband sweeps](https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v251/en/Subsystems/HFSS3DLayout/Content/3DLayout/BroadbandFastFrequencySweeps.htm) and [mesh reuse for material sensitivity studies](https://ansyshelp.ansys.com/public/views/secured/electronics/v261/en/subsystems/hfss/Content/Optimetrics/SettingUpaSensitivityAnalysis.htm). A comparison should let both tools use such capabilities. For the [patterned substrate](../papers/06-material.md), record setup, any remeshing or training, the uncertainty of S₁₁, time to a proposed change, independent full solves, peak memory, and cost of sharing or revisiting the result. Match the finite feed, ground, pattern, domain truncation and requested outputs. Establish convergence of both discretizations before comparing accuracy. No commercial solver was run here.

The immediate engineering question is whether an independent reader can inspect and evaluate a material sweep with only a small file and verify a continuous decision using integers. LIGHTCONE provides that check for its stored bilinear projection. The published validation deliberately separates correctness of that decision from error between the projection and Maxwell's equations.

## Kernels, large ensembles and learned substitutes

| System | Design lesson | What is implemented here |
|---|---|---|
| [CUDA graphs](https://developer.nvidia.com/blog/cuda-11-features-revealed/) | Repeated execution benefits from separating definition and execution | The reuse boundary includes numerical response coefficients, binding the artifact to the physics and controls |
| [NVIDIA Warp](https://nvidia.github.io/warp/latest/user_guide/differentiability.html) | Differentiation through kernels and a tape is a practical scientific interface | An analytic reverse pass through causal port histories and implicit differentiation of the small dense system |
| [Newton](https://newton-physics.github.io/newton/latest/) and [MuJoCo MJX](https://mujoco.readthedocs.io/en/3.1.2/mjx.html) | Batch many related physical systems, especially where contact choices vary | A 49-contact quasistatic elastic pad with active-set warm starts and independent saddle-point checks. No general rigid-body dynamics, friction or robot policy training |
| [Steel on Metal](https://steel.skild.ai/start/steel-on-metal/) | Apple Silicon is an interesting target for local many-world simulation, native integration and array sharing | Native C++, a C ABI used by Python and Swift, plus an experimental Metal proposal kernel with a separate acceptance path |
| [PhysicsNeMo](https://docs.nvidia.com/physicsnemo/latest/overview.html) | Learned forward or inverse operators can be valuable when simulations repeat | A controlled training/holdout experiment, tensor-train compression and rational response models. Approximation errors are measured after changing the geometry. The ranking proof does not trust learned scores. |
| [JAX benchmarking](https://docs.jax.dev/en/latest/benchmarking.html) | Separate compilation, warm execution, synchronization, transfers and precision | The reported cold run includes imports and field checks. Repeated-query benchmarks isolate the factors they share. GPU dispatch latency alone would not measure completion. |
| [Julia performance guidance](https://docs.julialang.org/en/v1/manual/performance-tips/) and [SciML problem interfaces](https://docs.sciml.ai/DiffEqDocs/latest/api/ordinarydiffeq/api/common_interface/) | Keep scientific problem definitions separable from specialization, solution algorithm and observation choices | Typed JSON programs, Python composition, explicit plans and witnesses, and native loops for repeated work |

There is room to gain trust by spelling out what a simulation can no longer establish after an edit. In this prototype a five-frequency pass can become a 41-frequency failure, a remote heat loss can be left completely unspecified, and a source deleted for one probe may become visible when a derivative is requested. The distinction is mathematical and specific to the observation.

## Implementation choices on the proving machine

| Option | Evidence and decision |
|---|---|
| Modern C++ | Built C++20 source on ARM64 with Apple Clang. Header-based algorithms give control of striding, buffer ownership and monomorphic loops. The C ABI avoids template or Python C API coupling at the package boundary. |
| Swift | Compiled and ran the same trial, commit and reverse edit through the Clang module map. This is useful for a future native client. The browser laboratory currently avoids a second GUI build. |
| Rust | Ownership and explicit errors fit the long-lived archive and compiler. This environment had no Rust toolchain on PATH. A second implementation would need to match native factors, linear algebra and interop tests before selection. No comparative performance number is available. |
| Rattle and AnTT | Strong contract and independent rechecking ideas. Current target restrictions prevent treating the verified backend as an ARM64 Metal compiler. See below. |
| Metal Shading Language | Implemented a fused six-neighbour float32 rule with two shared work buffers, separate source and mass, a command queue, runtime shader compilation and groups chosen from the pipeline execution width. The Objective-C++ host compiles. No device was visible to the process. The path has no validated GPU timing. |
| Accelerate | Used by the native dense product path and the measured numerical environment. [Apple Accelerate](https://developer.apple.com/accelerate/) exposes optimized numerical libraries. The portable native fallback executes the bilinear products directly. |
| MLIR | [Linalg structured operations](https://mlir.llvm.org/docs/Dialects/Linalg/) are a plausible lowering target once the program set stabilizes. The current compiler specializes to elimination policies, sparse index sets, harmonic shifts and polynomial schedules. No MLIR, CUDA or distributed execution backend is shipped. |
| Python and JavaScript | Python expresses experiments, sparse matrices and exact integer checks. JavaScript performs independent small complex solves, displays precomputed fields and lets a reader change assumptions locally. Both use the same control/index conventions. |

For CPU work the large objects stay in one process. No per-element Python callback crosses a native boundary in the pivot tree or wave ensemble. A controller callback instead runs once per time step. Dense arrays are passed with explicit strides or compact copies. The macOS numerical library handles vectorized dense operations. The Metal proposal kernel uses [Apple's grid and threadgroup model](https://developer.apple.com/documentation/metal/creating-threads-and-threadgroups) and shared storage. It currently copies host inputs into buffers. The kernel and its command batching have not been tested on an exposed GPU.

### Rattle, AnTT and the trust boundary

[Rattle](https://github.com/anthropics/rattle/blob/main/rattle/README.md) expresses preconditions and postconditions using [AnTT](https://github.com/anthropics/rattle/blob/main/antt/README.md). The compiler lowers to an intermediate language and generates obligations. The intermediate representation matters because theorems about the backend rely on the semantics of that representation, the target and the trusted front end. A foreign linear algebra library or device program is a further boundary.

[AnTT's design](https://github.com/anthropics/rattle/blob/main/antt/README.md) uses predicative Cartesian cubical type theory and a term rechecker. Its declaration cache tracks use of definitions. The documented Rust embedding requires overflow checks. That constraint informed the explicit integer range guards and the policy of accepting numerical proposals only after a separate calculation. LIGHTCONE does not import AnTT.

The [bootstrap description](https://github.com/anthropics/rattle/blob/main/rattle/bootstrap/README.md) distinguishes staged compiler rebuilds from the proof check. The [threat model](https://github.com/anthropics/rattle/blob/main/rattle/docs/THREAT_MODEL.md) spells out trusted semantic definitions, front end, build tools, caches, machine assumptions and known gaps. The documented target is x86-64 Linux. AnTT separately describes a pinned Rust nightly and limited testing outside that platform. No Rattle binary, MIR theorem or accelerator proof is claimed here.

LIGHTCONE uses the available arm64 Lean 4.36 standard library toolchain. The [proof driver](../proofs/check.sh) checks algebraic contracts, causal independence, maximum principles and error propagation. The [decision procedure](../proofs/Decision.lean) also checks concrete rounded tables in the kernel. The end-to-end boundary still includes input conversion, analytical derivations, storage, C++ range checks, interval implementations and runtime behavior. A proof of the score comparison cannot compensate for a mistaken model, an inaccurate projection or a misidentified input. See the [verification guide](verification.md).
