# A tolerance limit for the original antenna pattern

**Which material choices keep reflected power below one tenth throughout 25 to 35 GHz on two stored grid models?**

The [reference-grid design](10-pencil.md) appeared to have room for a relative permittivity variation of ±0.1. The best common tolerance in the reference and refined models is much smaller. Its half-width lies between **0.02066625 and 0.02066725**. This is a continuous result about two reduced representations. It warrants new field checks before using a material specification.

## 1. A new failure at the lower band edge

A repeat of the 96-column change at 25 GHz on the 9,200,340-component grid gave [−9.557683 dB](../results/band-edge.json), or 11.07214% reflected power. The original grid gave [−12.49 dB](../results/material-band.json). The finer calculation failed a −10 dB target. The largest independent, row-scaled field check was below $1.59\\times10^{-9}$. This is a numerical check of the discretization. It does not control the distance to the continuous radiating solution.

The refined [training record](../results/pencil-all.json) uses 24 full field solves at the same input settings as the earlier model. Each solve has 147,205,440 bytes of complex field values. The retained local trace has 1,250,592 bytes per solve. The [reduced system](../results/pencil-controls-all.json) needs 69,604 bytes as compact JSON. Building it took 37,935 wall seconds and 1,437 CPU seconds under concurrent workloads. The largest reported process footprint was 3.46 GB. This is substantial upfront work.

At the previously withheld frequency 25.8569304676 GHz, seven material control points differ by at most $1.64\\times10^{-7}$ of incident power. The mass matrix condition estimate is about $7.13\\times10^{10}$. The seven checks are all at one frequency. Treating this error as uniform across the band would be unjustified. The [9,586-byte cosine approximation](../results/cosine-all.json) adds less than $6.25\\times10^{-10}$ of power error relative to the stored pencil everywhere on the rectangle. That last statement has a separate exact check.

## 2. Work backward from a specification

For a strength $t$ between zero and one the marked columns have relative permittivity $3.5-2.5t$. Hold all other geometry fixed. For each $t$, take the maximum reflected power over the two grids and all real frequencies in the band. For a nominal strength with material allowance $e$ in strength units, also take the maximum over the full interval $[t-e,t+e]$.

| Assumed permittivity half-width | Proposed center in strength units | Enclosure of the best possible worst power |
|---|---:|---:|
| [0](../results/joint-zero-proof.json) | 0.24072005692 | 9.78216% to 9.78221% |
| [0.1](../results/joint-proof.json) | 0.26446944875 | 10.84805% to 10.84810% |

The minimax calculation bounds the optimum value. It does not assert uniqueness of a center. Two adverse frequencies on the refined grid suffice for each lower bound. A bivariate inequality establishes the upper bound on both models.

An engineer can instead give a power ceiling and ask for the widest allowable manufacturing interval. Here the [window proof](../results/band-window.json) returns the following two statements.

* **Every strength in [0.2373199, 0.2538529] passes** on both reduced systems for every frequency in the band.
* **No strength outside (0.2373195, 0.2538533) passes** on both. A single frequency near 27.41822146 GHz rules out all strengths to the left. The 25 GHz edge rules out all to the right.

Consequently a center of 0.2455864, or relative permittivity **2.886034**, accommodates at least ±0.02066625. No choice of center accommodates more than ±0.02066725. Two narrow, undecided strips near the endpoints remain. These are bounds for one parameter on a fixed pattern. Independent column errors, spatial correlations, dispersion, far-field objectives and fabrication constraints are absent.

## 3. What checks the answer?

Write the exact projected reflected power as $P/D$ using the determinant construction in [report 10](10-pencil.md). The [checker](../tools/verify_window.py) establishes $0.1D-P>0$ on each inner rectangle. A vanishing scattering denominator or a singular system cannot satisfy that inequality. On each excluded strength interval it verifies $P-0.1D>0$ at an adverse frequency. The extra check using the two cosine surfaces subtracts a uniform compression allowance from the threshold inside and adds it outside. The checks use integer polynomial signs.

The [timings](../results/band-window-cost.json) give 0.119 CPU seconds for the proposal, 0.082 for replay using already trusted compression limits, and 46.92 for recomputing the limits and checking both forms of the decision. On this machine the corresponding elapsed times were 2.79, 2.23 and 1,255.45 seconds. The short check alone cannot validate an unknown compression bound.

## 4. Change the shape when the tolerance fails

We split the common direction into 28 mirror groups by weighting the retained edge products as in [the prospective protocol](13-protocol.md). A beam search over the 16-snapshot refined prefix screened [2,504 subsets](../results/subset-search.json) at a small active set of frequencies. The selected [44-column pattern](../examples/subset.json) uses strength 0.743. The two endpoints for ±0.1 in permittivity are strengths 0.703 and 0.783.

| Independent full calculation | 25 GHz at 0.783 | 27.575 GHz at 0.703 |
|---|---:|---:|
| [Reference grid](../results/subset-reference.json) | −14.024 dB | −12.501 dB |
| [Refined grid](../results/subset-fields.json) | −10.522 dB | −10.833 dB |

Both spot checks passed the specified reflection threshold on both grids. Six more reference points passed. The changed geometry introduces a new projection error. The 96-column proof cannot be applied to this subset. No full-band certification of the full 44-column field follows from this table.

## Reproduce

```sh
python3 tools/verify_window.py results/band-window.json
python3 tools/verify_band.py results/joint-proof.json --models results/pencil.json results/pencil-all.json
python3 tools/verify_band.py results/joint-zero-proof.json --models results/pencil.json results/pencil-all.json
python -m tools.window_study --save build/window.json --cost build/window-cost.json
./lc run examples/band-edge.json -o build/edge.json
```

The [reproduction guide](../docs/reproduction.md) gives the longer field and mask reconstruction. In the laboratory, **Materials → Band map → Check 25 GHz** compares the same point on both models. Exporting a point selects the foreground mesh for a fresh full calculation.
