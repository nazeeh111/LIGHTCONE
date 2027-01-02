# Can one expensive calibration rescue a mesh prediction?

**Second prospective experiment on the same antenna**

The [first forecast](13-protocol.md) predicted −9.8151 dB for layout 0 on the seven-cell grid. The [first completed field](../results/transfer-anchor.json) gave −10.33769 dB. This crosses the −10 dB specification. The original study scored pairs. Here we also test an absolute specification, where a common displacement no longer cancels.

This update uses the first seven-cell result only. The old coarse-grid observations and a few five-cell observations were already visible. None enter the correction. The remaining 15 seven-cell responses were still unobserved when this forecast was prepared. Their solver run was already in progress. Four **additional** layouts are new at every resolution. The [stored forecasts](../results/transfer-forecast.json) precede any field run for those four.

## Transport the change in port coordinates

Write $x,y,z$ for complex reflection at 3, 5 and 7 cells per tile. The first two are supplied by the original reduced models. The last comes from the first full calculation for the calibration layout only. The complex reflection for a passive one-port lies in the unit disk. Move the middle point to the origin by

$$
T_y(z)=\\frac{z-y}{1-\\bar y z}.
$$

Fit the complex ratio $a=-T_y(z)/T_y(x)$ for the anchor. For a new pair $x',y'$, propose $v=-a T_{y'}(x')$ and $z'=(y'+v)/(1+\\bar y'v)$. This is a disk automorphism followed by a contraction and its coordinate inverse. The identity

$$
1-|T_y(z)|^2=\\frac{(1-|y|^2)(1-|z|^2)}{|1-\\bar y z|^2}
$$

explains why a fitted $|a|<1$ keeps estimates inside the passive disk. The [implementation](../lightcone/calibration.py) rejects ratios outside that disk and a calibration step below 0.01. The fitted ratio is approximately $0.242768+0.024545i$. Passivity is a structural test. It does not guarantee that different layouts share a mesh error.

Compare against four baselines at the same test points. The first two extrapolate in reciprocal pitch to powers one and two. Translation adds the first-order anchor's complex prediction error to every first-order estimate. The secant multiplies the complex 3-to-5 increment by the ratio of the 5-to-7 and 3-to-5 increments at the anchor, without changing coordinates.

Use 0.004 plus the largest complex difference from the second-order, translation, secant and rank-16 and rank-20 disk predictions. Round this radius up to a millionth. This rule is a conjectured error allowance. Score coverage separately. Classify only when the entire disk lies strictly on one side of reflected power 0.1. Include unresolved cases in all error summaries. The primary comparison is mean absolute complex error. Also report maximum error, dB error and specification failures. Score the 15 pending responses and the four additional layouts separately.

## Predictions

All layouts keep 48 dielectric columns, the existing metal, the 25.46 GHz drive and the same grid prescriptions. The pending cases use strength 0.58. The calibrated forecast expects seven passes and two failures with six abstentions.

For the four additional tests, increase strength to 0.63, or relative permittivity 1.925. Generate a new set of 512 masks. Select a predicted reversal with large margins, a case of disagreement about the specification, and a strong predicted failure. The selection is deliberately challenging. The new layout numbers index the new set only.

| New layout | Three-cell estimate, dB | Original seven-cell method, dB | Calibrated seven-cell forecast, dB | Call |
|---|---:|---:|---:|---|
| 22 | −14.151 | −10.624 | −11.015 | Pass |
| 189 | −15.019 | −9.893 | −10.442 | Pass |
| 231 | −14.618 | −9.737 | −10.267 | Pass |
| 458 | −12.763 | −8.706 | −9.177 | Fail |

**189 should beat 22 on the coarse mesh. 22 should beat 189 on the seven-cell mesh.** Their two individual seven-cell amplitude disks just preserve that ordering. Converting the individual disks into independent bounds on the mean and half-difference discards correlation and yields an unresolved comparison in the saved pair record. We report both tests. The direct test is $|z_{22}|+r_{22}+r_{189}<|z_{189}|$.

To regenerate these estimates from the two packed tables and the one calibration reading, run

```sh
python -m tools.transfer_study --save build/transfer-forecast.json
```

The cost of the two earlier training runs and the new calibration must be included when comparing a cold start. A single geometry change at another frequency or on another conductor may require a different calibration.
