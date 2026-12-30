# LIGHTCONE

**Compile a physical experiment once. Change an assumption and ask what actually has to run again.**

LIGHTCONE is a local, open-source research engine for three-dimensional physical simulations and inverse design. Its primary example starts with a 3,664,100-unknown Maxwell grid, compiles a pair of surface systems and explores changes to a 441-tile antenna. It runs on a laptop with no required network service.

[Explore the laboratory source](lightcone/web/index.html) · [Read the surface method](papers/01-surface.md) · [Inspect the certificate](docs/certificates.md)

![Simulated electric field above the 441-tile antenna at 30 GHz](docs/field.png)

[Programming guide](docs/api.md) · [Numerical guarantees](docs/verification.md) · [Reproduce the benchmarks](docs/reproduction.md) · [Design research](docs/landscape.md)

## Check one result without installing the engine

Use Python 3.11 or later. The commands below use only the standard library.

```sh
python3 tools/audit_results.py
python3 tools/verify_lattice.py examples/bulk.json results/bulk-proof.json
python3 tools/verify_budget.py examples/bulk.json results/cooling.json
python3 tools/verify_spectral.py examples/crystal.json results/crystal-proof.json
```

The [heat experiment](papers/03-lattice.md) uses a box a million sites wide in each direction. It bounds one probe without storing the box. Of 64 ways to split 65 units of cooling, **45 and 20** wins even if an entire distant slab has unknown nonnegative losses. The [continuous diffusion example](papers/04-spectral.md) bounds every omitted sine mode.

## Run locally

For a small source checkout, use `git clone --depth 1 --single-branch https://github.com/nazeeh111/LIGHTCONE.git`. The [five full projection pairs](https://github.com/nazeeh111/LIGHTCONE/releases/tag/operators-v1) and [41-frequency family](https://github.com/nazeeh111/LIGHTCONE/raw/da04a853d78b0e193882bff1da1c8a32471eb3d5/LIGHTCONE-family.npz) are optional. See [disk use and recovery](docs/storage.md).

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

Open `lightcone/web/index.html` from disk to inspect the measured fields, move the slice plane, rank 4,096 layouts or change a resistive sheet. The experiment editor accepts bounded commands. The Heat probe view lets you vary the cooling budget and the distance to the uncertain slab. The JavaScript trace contains 186 switchable edges and works offline. For the full 2,016-edge mirror sector use `./lc compile`, then `./lc lab` on a machine where local loopback is enabled.

## Evidence and limitations

The [published substrate case](https://github.com/ACME-Lab-Stanford/PNGF/tree/a3864e2841919cad9fcea1dc5478779111ff9de1) reports roughly 50 GB for the reference precomputation. On an M4 MacBook Air the LIGHTCONE process peaked at 1.12 GB of physical footprint. It reproduced the exact tile map in 1,051 proposals. The full run took 46 minutes including imports, setup, search and reconstructed-field checks. This is a new solution of the released discrete workload. The reference factorization was not timed locally.

A follow-up search reduced the five-point objective from 98.67 to 73.58. Reflection worsened at two design frequencies. The [41-point spectrum](results/spectrum.json) gives the tradeoffs. The [family benchmark](results/family-benchmark.json) compares the entire 4,096-layout family after Green precomputation. Evaluation was 14.43 times faster than the faster independent factorization baseline, or 9.85 times with common conditioning included. These ratios do not include generating the underlying Green operator.

Read the [run record](results/antenna.json), [independent replay](results/replay.json), [surface checks](results/field-checks.json) and [verification scope](docs/certificates.md). Physical model error, mesh error and measurement uncertainty require separate evidence. The metal patterns have not been manufactured. Apple GPU execution is optional and has not been validated on this host.

## Technical reports

1. [A surface compiler for repeated three-dimensional antenna design](papers/01-surface.md)
2. [Compiling alternative futures and checking the winner](papers/02-futures.md)
3. [A local certificate for an unscreened thermal lattice](papers/03-lattice.md)
4. [When a converging mesh solves the wrong material](papers/04-spectral.md)

## License

GNU AGPL version 3 or later. See [license](LICENSE) and [attribution](NOTICE.md).
