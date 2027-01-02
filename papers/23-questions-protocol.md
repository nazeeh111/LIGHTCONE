# How little would we have to measure?

The [two-world theorem](21-twins.md) gives a lower bound on the information required. Here the task changes from solving an identified world to deciding which measurements of an unidentified world can settle its design choice. A measurement is a threshold bit on a real Fourier coefficient of the left or right permittivity. Equivalently one can subtract an entry of the Maxwell operator from its known homogeneous curl and loss terms, using the same unit Cartesian polarization at each end. Each bit has an additive error bounded by 0.46 **before** thresholding. The underlying permittivity may also have the real spatial errors in the input. These are mathematical observations. No sensor has been built.

## Prediction and commitment

First, in the [two-world case](../examples/sensor.json), a bit at cutoff 1627 should suffice to choose the continuous winner when K is 3253. Cutoff 1626 should be insufficient even with access to every coarse entry. A single reading should cease to give a uniform decision at error 0.462. Do not use an empirical average to relax the error model.

Second, in the [new case](../examples/unknown.json) fix K at 881. Keep the slow grating pair, loss, errors and drive of the twins. Allow the rapid wave vector of either design to be X = (881,2,−1), Y = (2,881,1), or Z = (2,−1,881). There are nine possible worlds. The X and Z directions extend the earlier case. Y is new. All high gratings have the same amplitude. My hypothesis is that the right design wins the continuous comparison exactly for XY and XZ. The other seven should favor the left. The best procedure should need at most two threshold bits at cutoff 441, with a single bit enough in some branches. The search receives no proposed winners, thresholds or preferred direction.

Compute a power bound for every world. Construct a policy using only guaranteed power comparisons. Minimize maximum accessible Fourier cutoff first, then worst-case bit count over the threshold tests with the specified per-observation error intervals. If any comparison cannot be guaranteed, report it. Publish the output before computing independent fields. Evaluate the same case with cutoff 440 as a negative control.

Use the [separate numerical challenger](../tools/periodic_oracle.py) on all six distinct individual media of the nine-world case with phase radius 7 and no physical cap. Reuse the six individual enclosures to compare all nine pairs. Count incorrect outcomes, successes and unresolved cases. Check the sensor path in each world for both signs of the declared measurement error. Include the largest admissible effect of bounded real additive spatial offsets on the measured coefficient. Test noise just beyond the predicted informative limit. Compare the bit count with full identification of which of nine worlds is present. Report the frequency, error model and scope of the calculation.

## First output, before the new independent fields

The [two-world search](../results/sensor.json) succeeded. The bit is whether the real coefficient of the left material at (3253,2,−1) is at least 93/200. The first feasible cutoff is 1627.

The [nine-world search](../results/unknown.json) did **not** produce a complete policy. It accepted the hypothesized winners in eight cases. The YZ comparison used the full 384 signed modes. Its nominal lower bound favors left by 0.23148, but with the declared material errors its computed lower bound is about −0.16667. This is an abstention. The nominal prediction for the separate comparison remains left. The remaining eight include a right win for XY with a narrow guaranteed margin of about 0.0629. The independent calculation will still check all nine cases. An additional diagnostic will test whether errors allowed in YZ can actually reverse its winner. It will retain this first receipt.

## Challenging the first output and revising the experiment

The [six independent fields](../results/unknown-fields.json) confirmed the nine **nominal** predictions. YZ has a nominal left lead between 0.23171 and 0.23173. The proposed robust policy failed for a physical reason in the model. With a common shift +0.004 and the independent shifts −0.002 left and +0.002 right, the same YZ pair has a [checked right lead](../results/yz-counter.json) greater than 0.00319. The grating readings alone can be identical. The permitted measurement errors can conceal these small changes to the means as well.

Before running the independent computation on [this perturbed YZ pair](../examples/yz-counter.json), we predict a right win. Use the same complex solver and individual field checks. The nominal records above remain unchanged.

For a fresh test, change the right mean to 4.80 from 4.82 and rotate all three gratings to new integer wave vectors at K = 2027. The [new input](../examples/revised.json) keeps the original material and sensor allowances and the same drive. Reducing the right mean should give more headroom in YZ. I predict that XY and XZ will be the right wins and all other left wins will persist **throughout the error class**. The target is at most two bits at cutoff 1014, with a single bit sufficient on one branch and no solution through 1013. First run the search and lock its result. Then check the six independent nominal fields and all nine comparisons under the same scoring rule. A new design cannot repair an ambiguous result in the old one. We will report them separately.

## Second output, before the new six-field challenge

The [independent YZ counterexample calculation](../results/yz-counter-fields.json) gives a right advantage in [0.01031866, 0.01032973], confirming the sign change. The earlier nominal comparison had the opposite sign.

For the [revised experiment](../results/revised.json) the engine predicts that XY and XZ choose right, and the other seven choose left. The smallest of the nine guaranteed margins exceeds 0.2529 with all declared spatial errors. The tree asks whether the real left coefficient at (2027,−2,1) reaches 0.465. Below that threshold choose left. Otherwise ask the same question of the right coefficient. If it is below threshold choose right, else left. We expect the first possible cutoff to be 1014 and the worst-case depth to be two. The computation used at most 76 signed trial waves for either field. These predictions precede the new nominal independent solves.
