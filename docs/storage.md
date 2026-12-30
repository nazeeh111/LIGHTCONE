# Keep the world small

Choose what has to survive the experiment. The figures below count binary arrays in decimal bytes. Build products, manifests, Python packages and filesystem overhead are separate.

| Goal | What to keep | Approximate size |
|---|---|---:|
| Explore the recorded fields and switch designs | The self-contained lab HTML | 14.3 MB |
| Rerun or change a 12-group family at the five design frequencies | Conditioned family file | 2.83 MB |
| Change those groups at all 41 measured frequencies | [Portable family](https://github.com/nazeeh111/LIGHTCONE/raw/da04a853d78b0e193882bff1da1c8a32471eb3d5/LIGHTCONE-family.npz) | 23.2 MB |
| Make arbitrary symmetric tile edits or replay the large interval proofs | Five pairs of G and L arrays | 325 MB |
| Reconstruct fields frequently without repeating the modal solves | Five pairs plus current and lift matrices | 1.80 GB |

If you only need one layout, `./lc run examples/antenna.json` will read existing arrays or compute missing responses in memory. No bulk files are created. In a [30 GHz reconstruction](../results/ephemeral.json) the existing projection stayed byte-identical. The recomputed field passed the full checks. Reconstructing the field incurs extra computation if its lifting factors are absent.

## Stream a portable family

```sh
./lc compile-family examples/band.json work/band.npz --dry-run
./lc compile-family examples/band.json work/band.npz
./lc family work/band.npz --code 1802
./lc family work/band.npz --ceiling-db -10
```

The first command forecasts the payload. The second uses a read-only projection cache when available. Otherwise it compiles each new frequency in memory, eliminates fixed metal and drops the volume factors. For a new family edit the symmetric base, list of independent groups and frequency grid in [the description](../examples/band.json). Frequency points must be positive, unique and in increasing order. The first listed group is the least significant bit. A set bit means conducting. Shared edges obey logical union.

After each sample the compiler checks the proposed archive against the full principal systems for the original, all-off and all-on assignments, deduplicated. It commits the compact file by atomic replacement and records the checksums in a JSON sidecar. The temporary and current compact files can coexist during one write. Run the same command to resume. A mismatch, a different description or a preexisting file with no build record stops the writer. If the process stopped after replacing the compact file and before committing its receipt, it rechecks the outstanding panel. Copy only the completed NPZ when distributing a read-only result.

The [five-frequency input](../examples/five.json) and [record](../results/compact-five.json) give a smaller test. Each sample was checked against three fresh principal systems. The resulting archive selected layout 1046. The maximum discrepancy at the check points was 7.22 × 10⁻¹². These reference comparisons are floating-point checks.

## Keep the full projection only when needed

```sh
./lc compile --dry-run
./lc compile
./lc compile --ghz 30 --with-fields --dry-run
./lc compile --ghz 30 --with-fields
```

The default compile retains G and L. Pass `--with-fields` to opt into extra matrices. Existing arrays are memory-mapped and verified before reuse. Adding field reconstruction checks the new response against the old and preserves the old G and L bytes. An already stored full object is never automatically trimmed. Archive keys include geometry, materials, symmetry, stretch policy version, probe and frequency. Use a separate archive path for reproducible cold runs.

The historical experiment runners under `tools/` can intentionally write much larger caches. In particular `reproduce.py` retains the complete five-frequency archive, `spectrum.py` can add 36 projections and `band_samples.py` another ten. Use a disposable, dedicated work tree for a full rerun. Only the main checkout, the chosen outputs and their provenance are needed for ordinary use.
