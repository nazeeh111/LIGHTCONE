# Contributing to LIGHTCONE

The most useful contribution is a question the current engine cannot answer well. Supply the smallest portable world that reproduces the problem, the observable, the tolerance and the evidence you trust. Include a human-readable explanation of what result would change your decision.

## Local checks

Use [the build and reproduction guide](docs/reproduction.md). A development environment needs Python 3.11+, NumPy, SciPy, pytest, make and a C++20 compiler. Node runs the laboratory's numerical checks. Lean 4.36 checks the proof files. Swift and Metal apply to the optional Apple paths.

```sh
make native-test
python3 -m pytest -q
python3 tools/audit_results.py
make web-test
sh proofs/check.sh
```

If a change affects a numerical path, compare it with an independent solve on a real input. For a reuse optimization, compare both accepted and rejected changes and include a case that invalidates the cached result. Include one adverse or losing case with any speed claim. Report the hardware, precision, setup and verification cost. Keep repeat measurements separate from cold builds.

## Scope of a change

- Keep mathematical assumptions, numerical contracts and user-facing units together. Identify the source of each reference input and the applicable license.
- Use `work/` for rebuildable measurements and `build/` for local binaries. Do not add credentials, local machine paths or unbounded matrix caches to a pull request.
- If the mathematical representation changes, update the cache schema or change the identifier. Demonstrate how a prior archive is handled before writing a replacement.
- For a new verifier, include a changed input and a damaged witness that must both fail. State exactly which facts are assumed.
- A new solver can propose a number. It earns a certified status only when its acceptance argument can be replayed independently.

Please open an [issue](https://github.com/nazeeh111/LIGHTCONE/issues) or a pull request with those checks. Contributions are distributed under AGPL-3.0-or-later. The bundled Public Sans typeface remains under the SIL Open Font License.
