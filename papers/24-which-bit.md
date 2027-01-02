# Ask for the decision, leave the world unidentified

## A two-bit decision from nine physical alternatives

An unknown left material and an unknown right material each have three possible grating orientations X, Y and Z. The task is to choose the larger continuous electromagnetic dissipation. On the [revised device](../examples/revised.json), ask the two questions below.

1. Does the real Fourier coefficient of the left permittivity at (2027,−2,1) reach 0.465? If **no**, choose left. Six possible worlds remain.
2. Otherwise, does the same coefficient of the right permittivity reach 0.465? If **no**, choose right. If **yes**, choose left.

The allowed error in each measurement is 0.46 in absolute coefficient units. The common material field can vary by 0.004 pointwise, and each individual material by another 0.002. The loss remains fixed. The [policy and supporting power proofs](../results/revised.json) cover the entire stated class. The experiment is mathematical. The readings are threshold observations on material coefficients. No physical instrument or antenna experiment is claimed.

This is a case where deciding requires strictly less information than identifying. Identifying one of nine alternatives requires at least four binary answers in the worst case. Four suffice by testing X then Y on each material. For the choice, one bit is insufficient. A test of only the left side cannot distinguish XX from XY. A test of only the right cannot distinguish XY from YY. The procedure above attains the lower bound of two. The smallest possible measurement cutoff is 1014, even with an unlimited number of observations on smaller grids. It specifies the largest frequency index of a test or trial plane wave. Obtaining a physical Fourier coefficient can have a real acquisition cost. The policy makes no claim that a fabricated device has a one-bit interface for free.

## The measurement model

For a nonzero integer vector $h$, the reported scalar before thresholding is the real Fourier coefficient of the specified permittivity at $h$, plus additive error bounded in magnitude by $e$. On the periodic cube this is the mean of the permittivity times $\cos(h\cdot x)$. To interpret it as a matrix entry, use the same unit Cartesian polarization on a trial at $k$ and a test at $k+h$. Subtract the corresponding entry of the Maxwell operator from the known curl and loss operator. The minimum usable cubic cutoff is $\lceil\lVert h\rVert_\infty/2\rceil$. A pair of coordinates bounded by $N$ can differ by at most $2N$, and splitting each signed coordinate at its integer midpoint attains the bound.

A cosine of amplitude 1.86 contributes 0.93. An absent term contributes zero. For each real spatial disturbance bounded by $a$, the maximum change in this reading is **exactly** $2a/\pi$. The mean of the absolute cosine is $2/\pi$ by integration in a nonzero direction. The extremizing disturbance is $a$ times the sign of the cosine. Common and individual offsets can align for a single query, giving radius

$$
 r=e+2(0.004+0.002)/\pi.
$$

Thus the sharp threshold noise limit for the single relevant coefficient is $0.465-0.012/\pi$, approximately 0.4611802813657945. At equality the two possible intervals touch, so a strict uniform decision requires smaller error. The implementation rounds $\pi$ down to 20 decimals. The [checker](../tools/verify_sensor.py) independently verifies that rounding. The single-reading limit is exact. For many correlated readings the planner deliberately allows each interval to vary separately. This is conservative when one real field generates every measurement.

## Optimizing the experiment

The [planner](../lightcone/sensor.py) compares the powers in every alternative using [all-mode bounds](14-periodic.md) before requesting any measurement. At a node it keeps the alternatives that could have produced the history so far. A terminal requires the same conclusion for every surviving alternative. Two branches can overlap. If a branch can return the full original set, the measurement is unnecessary in a minimum worst-case tree under independent interval choices.

For each nominally varying coefficient the planner forms all interval endpoints. Between consecutive endpoints one representative threshold suffices. At equality a measurement follows the high branch. Testing at an endpoint gives the same feasible sets as a threshold in the preceding open interval. The planner searches increasing cutoff budgets by bisection, then minimizes maximum bit count by recursion on feasible sets.

The verifier independently finds the first sufficient cutoff. Every pair needing different conclusions must have disjoint intervals on at least one available channel. Otherwise an adversary can give identical bits to that pair indefinitely. Conversely if every opposing pair has a separating channel, pick one such pair at each nonterminal node. Both resulting sets are strictly smaller, so a finite policy exists. At that cutoff the verifier tests whether lower depths are possible using endpoint thresholds. It also replays every branch in the supplied policy. The optimality claim concerns this specified class of queries and the interval model. It excludes engineered linear combinations of coefficients across the two materials. [Lean](../proofs/Measurement.lean) checks the integer bandwidth, threshold separation, overlap and the Boolean obstruction to a single-side decision.

## A failed forecast and a repair

The [precommitted sequence](23-questions-protocol.md) includes the negative results. The first device used K = 881, right mean 4.82. Eight robust comparisons succeeded. The ninth, YZ, was unresolved. For that case the separate [field calculation](../results/unknown-fields.json) enclosed a nominal left lead between 0.23171 and 0.23173. A permitted constant process shift reversed the sign. The [independent test of that reversal](../results/yz-counter-fields.json) enclosed a right lead between 0.01031866 and 0.01032973. All the nonzero-frequency measurements have exactly the same nominal values at these two settings. More computation of those measurements cannot resolve this ambiguity.

The original input remains unchanged. With [explanations enabled](../examples/triage.json) the engine searches for two opposite power certificates under admitted constant biases. It now has a third outcome for the question planner. It [isolates YZ](../results/triage.json) in three bits and gives a decision for each of the other eight worlds. A reversible label concerns the whole input tolerance class. A failure to find two witnesses is not proof of stability.

We then altered the right mean to 4.80, changed all three wave vectors and set K = 2027. The allowed sensor and material errors stayed fixed. On this [fresh problem](../results/revised-fields.json) six independent, complex-field enclosures confirmed all nine nominal signs. The most fragile former case, YZ, now has nominal left lead between 1.32576 and 1.32578. The smallest certified lead over all alternatives and allowed spatial errors is greater than 0.2529. The task changed because the device was redesigned. No claim about changing just one parameter follows.

| Test | Largest measurement index | Worst-case bits | Outcomes |
|---|---:|---:|---|
| Two worlds at K = 3253 | 1627 | 1 | Choose left or right |
| First nine worlds, decisions required everywhere | 441 available | Unresolved | YZ genuinely reversible |
| First nine worlds with ambiguity reported | 441 | 3 | Eight choices and one reversible class |
| Revised nine worlds | 1014 | 2 | Nine choices |
| Identify all orientations, revised device | 1014 | 4 | Nine identities |

The full [audit](../tools/audit_sensors.py) includes both signs of the measurement error and both extremes of the bounded material contribution at each possible step. It exercises 728 sign assignments, including redundant prefixes after early decisions. It also checks the lower-cutoff controls and the 0.462 noise control. This is exhaustive endpoint testing of small policies, not 728 independent experiments. Exact interval containment handles the intermediate values. The revised search took 0.820 process CPU seconds and 20.55 elapsed seconds on the M4 under load. It used at most 76 signed trial frequencies per real field, with peak process footprint 82.7 MB. Times exclude independent replay and field challenges.

## Try it

```sh
python3 tools/audit_sensors.py
python3 tools/verify_sensor.py examples/revised.json results/revised.json --bits ''
python3 tools/verify_sensor.py examples/revised.json results/revised.json --bits 10
python3 tools/verify_sensor.py examples/triage.json results/triage.json --bits 011
./lc run examples/revised.json -o build/survey.json
python -m tools.sensor_fields examples/revised.json --save build/fields.json
python3 tools/verify_sensor_fields.py examples/revised.json build/fields.json
```

The bit 1 means at least the threshold. The bit 0 means below it. For an auditable decision the stated alternative list must cover the real specimen. A bit sequence alone cannot detect a missing candidate or an incorrect physical model.
