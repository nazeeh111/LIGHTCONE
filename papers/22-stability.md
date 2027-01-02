# Can an independent excitation expose a wrong port decision?

A small residual of an indefinite system does not itself bound a design error. An almost invisible mode can have a very large response. Here we replace an assumed stability constant by a **probabilistic test on one extra right-hand side**, and exploit reciprocity to make the remaining uncertainty quadratic in a field defect. The risk refers only to a fixed list of digital matrices and a specified random experiment.

## Test fixed before drawing

The [registry](../results/yee-plan.json) fixes ten complex matrices, their port vectors and conversion factors. The two designs from the [first protocol](13-protocol.md) are 24 and 98 on all three meshes. The two from the [calibration protocol](15-transfer.md) are 22 and 189 on the three- and seven-cell meshes. These four layouts were selected before the field challenges. Several field observations are already known. This is a new **numerical verification** experiment. The prospective prediction times are the earlier public commits. The original predictions are that 24 beats 98 and then loses, and 189 beats 22 and then loses, from the three-cell to seven-cell mesh. The observable is smaller reflected power at 25.46 GHz.

The registration freezes all ten products of the [coefficient assembler](../lightcone/yee_stencil.py) before generating one set of random bits. The assembly uses a symmetry reduction and explicit conductor currents. The included real dielectric, finite padding, absorbing layers, edge averaging, symmetry and excitation are part of the experiment. The entries include rounding and the chosen units. Evaluate each using a solver and a separate [integer checker](../src/yee.cpp). If accuracy is inadequate we can improve the trial fields without changing the draw. Report unresolved comparisons. Do not change matrices or discard unfavorable draws.

## 1. Stability from a noisy application of the inverse

Use Euclidean vector norms, induced matrix norms and complex scalars. Fix a square matrix $A$ independently of a random vector $z$. Suppose for every fixed complex unit vector $q$ that

$$
 \Pr\{|q^*z|\le \beta\}\le \eta.
$$

For any proposed $w$, evaluate an upper bound $\delta\ge\|z-Aw\|$. If $\delta\ge\beta$, abstain. Otherwise return

$$
 M=\frac{\|w\|}{\beta-\delta}
$$

with the numerator rounded up. Except on an event of probability at most $\eta$, every accepted test implies that $A$ is invertible and $\|A^{-1}\|\le M$. For a singular $A$ take a fixed unit vector in the left nullspace. The good event precludes acceptance. Otherwise choose a unit left singular vector for the least singular value $s$. On the good event $\beta < |q^*z|\le s\|w\|+\delta$. The same good event works for **every** possible trial, including a trial computed by an adaptive, low-precision or inaccurate algorithm.

For comparison, [Halko, Martinsson and Tropp, Lemma 4.1](https://arxiv.org/abs/0909.4061) use random tests for a matrix norm. [Smetana, Zahm and Patera](https://doi.org/10.1137/18M120364X) estimate reduced-model errors with random dual solves. Here the unknown matrix norm is the inverse norm. We need an absolute defect on the auxiliary solve, an explicit finite distribution, and a useful observable even when $M$ is huge.

## 2. A finite distribution with a short replay file

Let $n\le 2^{24}$ and let $N$ be its next power of two, possibly $n$. Zero-pad a fixed unit vector to $N$. Use a Walsh–Hadamard matrix $H$ with entries ±1, so $H^T H=NI$. Draw independent signs $D$ for the first $n$ coordinates and sample $m=32768$ rows independently with replacement using a selection matrix $S$. Use independent complex $t_j$ whose two coordinates are uniform over the $2^{32}$ equal-cell midpoints in $[-1,1]$. Return the first $n$ coordinates of

$$
 z=D H^T S^T t /256.
$$

Unused signs can be fixed. The [code](../lightcone/excitation.py) adds repeated rows, applies integer butterflies and scales by a power of two. All components are exact multiples of $2^{-40}$. Per matrix the string needs $12m+\lceil n/8\rceil$ bytes. The structure is related to [subsampled randomized Hadamard transforms](https://arxiv.org/abs/1011.1595). Here only one fixed vector must avoid a small disk.

For any fixed unit $q$, write $v=HDq$. The sign tail estimate for its real and imaginary parts and a union bound give

$$
 \Pr\{\max_i |v_i|>13\}\le 4N\exp(-169/4).
$$

Indeed the sum of squared real coefficients for either part is at most one. Outside this exceptional event the sampled squared magnitudes lie in $[0,169]$ with mean one. The multiplicative Chernoff lower tail gives $\|Sv\|^2\ge m/2$ except with probability at most $\exp(-m/(8\cdot169))$. Thus $a=Sv/256$ has norm at least $1/2$.

Couple each midpoint with a uniform coordinate in its cell. The Euclidean difference of the joint draws is at most $\sqrt{2m}\,2^{-32}=2^{-24}$. The map $t\mapsto a^*t/\|a\|$ is a real projection onto two orthonormal coordinates up to isometry. The [marginal density theorem, Theorem 1.1](https://arxiv.org/abs/1507.07949) on a side-two cube gives a density bound of $2^{2/2}/2^2=1/2$. Hence at $\beta=1/8192$ the total failure probability per matrix is at most

$$
 4\cdot 2^{24} e^{-169/4}+e^{-32768/1352}
 +\frac{\pi}{2}\big(2/8192+2^{-24}\big)^2 < 10^{-7}.
$$

The [draw procedure](../tools/excitation_study.py) uses the OS random source. The theorem assumes independent uniform bits. A file or its hash cannot establish this assumption. Across the ten fixed matrices, taking prefixes for the signs and low bits for the indices gives the right marginal law. A union bound gives at most $10^{-6}$ risk of any false numerical acceptance from this test, with no independence required between matrices. This is a bound over fresh draws, not a posterior probability about a given file or device. A different matrix selected after seeing a draw needs a new argument or an independent draw.

## 3. Reciprocity turns the residual into a squared error

The normalized Yee operator is complex symmetric. Let $C$ be the discrete curl using stretched differences. Let $P$ select the metal edges. A ground impedance $i/(10^{12}k^2)$ is retained as a small diagonal in the current block $D_g$ with zero at the ideal conductor. Use

$$
 A=\begin{pmatrix}C^TC-k^2\epsilon & -P\\ -P^T&D_g\end{pmatrix}.
$$

This keeps the tiny ground voltage and large induced currents in separate equations. There is no conjugation in the transpose. The effective digital gradients and diagonal entries are multiples of $2^{-56}$. The real port source $b$ uses $2^{-40}$ units. The impedance is $Z=i\lambda b^T A^{-1} b$ with the positive per-grid scale $\lambda$ in the registry. The design comparison uses $|(Z-50)/(Z+50)|^2$.

For **any** trial $u$ and defect $r=b-Au$, expand the right side of

$$
 b^TA^{-1}b=b^Tu+u^Tr+r^TA^{-1}r.
$$

The final term is bounded by $M\|r\|^2$. If the computed defect $\hat r$ has error at most $e$, add $\|u\|e$ and use $R=\|\hat r\|+e$ for the residual bound. This correction can be much sharper than multiplying the original residual by $M\|b\|$.

An optional symmetric change $\Delta$ with $\|\Delta\|\le\tau$ is covered when $M\tau<1$. Apply the same identity to $A+\Delta$, using the Neumann series bound. Around $b^Tu+u^T\hat r$ the radius is

$$
 \|u\|e+\tau\|u\|^2+\frac{M}{1-M\tau}(R+\tau\|u\|)^2 .
$$

The registered experiment uses $\tau=0$. No estimate of material, discretization or radiation-condition error is implicit. The exact image of the resulting impedance disk under the fractional linear reflection map gives the reflected power interval. A disk reaching the pole or overlapping the alternative leaves the decision unresolved.

## 4. Arithmetic and trust boundary

Each trial component is an integer multiple of $2^{-p}$ for $40\le p\le 56$. The checker rounds the first curl once, then rounds the defect once, in that same unit. If $L$ bounds the largest sum of real and imaginary absolute values of any derivative entry, at most four such entries reach a second curl component. The Euclidean rounding bound is $\sqrt{2n}(1+4L)2^{-p-1}$. The checker calculates squared norms and the unconjugated corrected port product with signed integer accumulation. Range checks reject overflow risks. A separate rational calculation rounds square roots outwards.

This is a digital experiment. The proposed fields need not be trusted, but the coefficient assembly, checker implementation, random source and mathematics do. A compact log of integer sums can replay the arithmetic **conditional on those sums**. To repeat the residual check, regenerate trial fields and run the stencil again. Different linear algebra libraries may produce different trials. Matrix identifiers must match. Without this check, a digest of a field does not prove its residual.

## 5. From digital coefficients to an exact-arithmetic mesh

The [matrices](https://github.com/nazeeh111/LIGHTCONE/commit/aebb321992621af17d2d2ff76ddca3a3d5d2502c) and [draw](https://github.com/nazeeh111/LIGHTCONE/commit/e9f9f79c83c0c81daf5104d2521d6059312c6948) are public. The random bits occupy 952,194 bytes before base64 encoding. At the largest mesh the explicitly tested system has 4,471,824 complex unknowns. The corresponding original uncompressed Yee grid has 17,827,968 electric components. The difference comes from two exact reflection symmetries and adding explicit conductor currents.

A [second assembler](../tools/verify_yee_mesh.py) uses just integer and rational arithmetic for its error bounds. It checks the three spatial differences, masks, exact cell fractions touching each edge, ground rows, feed and normalization. With a [small dictionary](../results/yee-tables.json) of rounded constants, it regenerates every byte of the ten operator fingerprints. The nominal reference uses exactly the stated decimal constants, 25.46 GHz, a reference length of 1/6000 meter, and the exterior growth factor 6/5 up to width 3 in reference units. Depth is 25/3 units. The feed sheet has width 2 units. The complex stretch at distance $d$ in grid steps from the nearest end is $1-100i\max(0,1-d/10)^{7/2}$. The mirror central edge receives its $\sqrt{2}$ factor. The integer grid sizes, padding rule, boundary treatment, materials and physical drive remain fixed.

For a sign-corrected gradient coefficient $q$ and the corresponding ideal $t$, write $t^2=f/y$, with $f=1$ or 2 and $y$ the product of the two stretched cell lengths. Both $q,t$ occupy the first quadrant. Therefore

$$
 |t-q|\le \frac{|f-q^2y|}{|y|\max(\mathrm{Re}\,q,\mathrm{Im}\,q)} .
$$

The verifier bounds both stretch factors by integer square roots, and encloses $\pi$ by two alternating series in Machin's formula. At most four derivative entries occur in a row or column of the curl. Thus an entry error bounded by $d$ gives a curl norm error bounded by $4d$. The change in the curl product is bounded by $4d(2\lVert C\rVert+4d)$, to which we add the largest diagonal error. The operator norm allowances $\tau$ come to less than $1.46\times10^{-13}$, $4.80\times10^{-13}$ and $5.88\times10^{-13}$ on the three grids.

Let the port and conversion scale errors be bounded by $\xi$ and $s$. With $U\ge\|u\|$, the residual bound becomes $R+\xi+\tau U$. The difference of the stationary port expression adds at most $2\xi U+\tau U^2$. Thus for $c=b^Tu+u^T\hat r$ the physical impedance on this exact-arithmetic mesh is inside the disk centered at $i\lambda c$ with radius

$$
 (\lambda+s)\left[U(e+2\xi+\tau U)
 +\frac{M}{1-M\tau}(R+\xi+\tau U)^2\right]+s|c|.
$$

This extends the registered $\tau=0$ calculation using the same good event, without spending further probability. The open-domain limit remains unknown.

The [replay](../tools/verify_yee.py) checks the probability bound with positive Taylor sums. It rebuilds the random forcing via [packed big integers](../tools/check_forcing.py) and compares the reported digest. Instead of transforming the disk a second time, it extremizes $|Z-50|^2-t|Z+50|^2$ over the impedance disk to verify a lower or upper target $t$. It checks boundary and interior extrema. The [Lean checks](../proofs/Excitation.lean) cover the scalar stability gate, a symmetric bilinear identity, continuation, a quadratic remainder implication, the circle-level identity and final risk arithmetic. They assume the relevant analytic inequalities. Probability, array code, and electromagnetic assembly have separate arguments.

## 6. A discrepancy worth keeping

The [first registered results](../results/yee-nominal.json) bound the three-cell digital reflected power of layout 24 between 0.0371128723787541 and 0.0371128723836833. The initial field measurement, about 0.03711287238644, lies just outside. A [diagnostic](../results/diagnostic-24.json) takes the original full electric field, reconstructs the explicit currents and checks those same unknowns in the augmented equations. This preserves the original observations.

| Requested relative tolerance | Extra iterations | Uncorrected power from full fields |
|---:|---:|---:|
| $2\times10^{-11}$ | 32 from zero | 0.03711287238644 |
| $2\times10^{-13}$ | 12 | 0.03711287238161 |
| $2\times10^{-14}$ | 9 | 0.03711287238120 |

Changing the representation of the uncorrected port perturbed these numbers by less than $2\times10^{-15}$. All three independently corrected intervals agree, and tightening the solve put the uncorrected result inside the registered interval. This is evidence that iteration accuracy matters even for a tiny residual. The wider interval for the exact-arithmetic mesh also includes the original estimate. A difference of a few trillionths cannot explain this experiment's observed design reversal.

On the three-cell mesh, including coefficient and port allowances, layout 24 beats 98 by at least 0.00670365 in reflected power. In the second group, 189 beats 22 by at least 0.00625601. These statements use the probabilistic stability event. The challenger costs an additional volume solve per operator. The ranking prediction was already committed using small reduced models. A later check does not retroactively make that prediction free of modeling error.

## 7. Reproduce the checks

```sh
python3 tools/verify_yee_mesh.py
python3 tools/verify_yee.py results/yee-nominal.json
make
python -m tools.yee_study nominal --save build/yee-nominal.json
python3 tools/verify_yee.py build/yee-nominal.json
python -m tools.port_diagnostic 24 --save build/diagnostic.json
```

The first two commands verify the input and the conditional ledger. The next three repeat the actual numerical trials and integer checks. Every field trial stays in memory. Use an unused destination to recompute. A valid existing ledger is resumed by skipping its completed prefix. The matrix binding is strict. To work on a platform where assembly produces different last bits, fix a new local registry, generate new tables, then draw independently using the following sequence.

```sh
python -m tools.excitation_study fix --save build/plan.json
python -m tools.yee_coefficients --plan build/plan.json --save build/tables.json
python -m tools.excitation_study draw --plan build/plan.json --save build/draw.json
python -m tools.yee_study nominal --plan build/plan.json --draw build/draw.json --save build/fresh-run.json
python3 tools/verify_yee.py build/fresh-run.json --plan build/plan.json --draw build/draw.json --tables build/tables.json
```

A repeated draw or a changed operator is a separate experiment. The bound for the original registry alone does not cover selected results from repeated draws.

## 8. A verified reversal on two finite grids

[Layout 24 loses to 98 on the five-cell grid](../results/yee-all.json). The two grid-specific rankings remain disjoint after the allowances of section 5. The probability statement in section 2 covers these four fixed operators jointly with the other six registered operators.

| Grid | Layout 24 reflected power | Layout 98 reflected power | Lower power |
|---|---|---|---|
| Three cells per tile | [0.0371128723402, 0.0371128724222] | [0.0438165281885, 0.0438165282808] | 24 by at least 0.0067036557663 |
| Five cells per tile | [0.0849161683915, 0.0849161688157] | [0.0754501336725, 0.0754501340840] | 98 by at least 0.0094660343075 |

The five-cell inverse norm ceilings exceed 493 million. Nevertheless a squared signal defect below $4\times10^{-20}$ makes the port error small. The four five-cell field proposals took 162.13 process CPU seconds. All four independent integer stencil evaluations took 1.60 CPU seconds together. Initialization, the 30.76 CPU seconds of common setup, individual assemblies and separate replays are additional costs. The stability solve matters at least as much as field verification when budgeting a computation.

```sh
python3 tools/verify_yee.py results/yee-all.json
python -m tools.yee_study all --save build/yee-all.json
python3 tools/verify_yee.py build/yee-all.json
```

This is a difference between two controlled finite electromagnetic models of the same nominal geometry. A solver residual alone could not rule out a numerical artifact. This test bounds that mechanism under explicit assumptions. Radiation truncation, constitutive uncertainty, actual manufacture and the continuum ranking require additional evidence.
