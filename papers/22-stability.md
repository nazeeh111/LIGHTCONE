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
