# What must be fixed to predict when a quantum spin loses memory?

**A local correlation, an arbitrary exterior and a partition of 4,096 experiments**

For an open chain of 1,000,000,000,001 spin-½ sites, ask when a central spin's normalized autocorrelation first reaches one half. In [the stated model](../examples/memory.json) this happens between **0.793371474 and 0.793371482** in dimensionless time. The result remains valid after adding any time-independent Hermitian term acting entirely outside nine named sites. The original terms touching those sites stay fixed, including interactions crossing the boundary.

The [evidence](../results/first-crossing.json) uses nine successive commutators. Its last layer has 471 nonzero Pauli words. The calculation answers a question at infinite temperature. It constructs neither a full state vector nor the evolution of every spin. Large site count alone is a poor measure of difficulty for such local questions. Time, interactions, probe, desired error and state preparation all matter.

## 1. The experiment

Set $\hbar=1$ and use Pauli operators with eigenvalues ±1. For the central probe $P=X_s$, let

$$
 H=\frac{1}{8}\left(4\sum_j Z_jZ_{j+1} + 4\sum_j X_j + 2\sum_j Z_j\right),
 \qquad
 C(t)=2^{-N}\operatorname{Tr}\left(e^{itH}P e^{-itH}P\right).
$$

The sums stop at open boundaries. The input stores integer coefficients and a positive scale $s_0=4$. Each coefficient is divided by $2s_0$. General translated one-site and nearest-neighbor Pauli terms and individual replacements are allowed. The preparation is the infinite-temperature trace. Thus $C(0)=1$. Passing one half is a concrete memory threshold. It need not imply irreversible decoherence or a monotone signal at later times.

The problem is related to established work on [operator growth](https://arxiv.org/abs/1812.08657) and [recursion methods for quantum dynamics](https://arxiv.org/abs/2401.17211). We use standard orthogonal polynomials and Gaussian quadrature. Our contribution is a working chain of checks from finite local integer arithmetic to a bounded first event and a complete family of switch settings, including reuse decisions that can be inspected without the native kernel.

## 2. A finite prefix shared by many Hamiltonians

Use the normalized Hilbert–Schmidt inner product $\langle A,B\rangle=2^{-N}\operatorname{Tr}(A^*B)$. Pauli words, tensor products of identity and single-site Pauli matrices, form an orthonormal basis. Put $L=i s_0[H,\cdot]$. It is skew-adjoint. Each noncommuting Pauli term sends a word to one other word with an integer multiplier. Commuting terms contribute zero. The factors of two cancel.

Let $P_j=L^jP$. At order $j$ the support cannot extend beyond distance $j$ from the probe. The [native kernel](../include/lightcone/spin.hpp) accumulates equal words with signed integer coefficients. Squared norms use unsigned 128-bit sums. Checked overflow or a capacity stop discards the unfinished level. Removing a common integer factor before propagation and restoring its powers preserves the moments. The [independent checker](../tools/verify_spin.py) represents words with separate X and Z masks, handles phases from Pauli multiplication and recomputes the sums using unbounded Python integers.

**Prefix lemma.** If a Hermitian edit $V$ commutes with every $P_j$ for $0\le j<m$, then all powers through $P_m$ are unchanged under $H\mapsto H+V$. The induction step applies $L+i s_0[V,\cdot]$ to the previously unchanged word sum. The additional term vanishes. Commutation with every contributing word separately is sufficient. Any sum of edits satisfying that sufficient condition is allowed.

Let $S$ be the union of sites with nonidentity symbols in any contributing word for $j<m$. Every Hermitian operator supported on the complement of $S$ commutes with the entire prefix. It can be strong and spatially nonlocal. This leaves the first $2m$ moments fixed. Higher powers and the exact signal can change. The enclosure below must cover all such completions. A bond with one end in $S$ does not generally qualify.

## 3. Twice as many moments and a bound on every completion

For the Hermitian operator $A=iL$, use its spectral measure in the normalized vector $P$. Denote integration with respect to this probability measure by $I$. The spectrum of the commutator consists of scaled energy differences. Opposite differences have equal weight, since $P$ is Hermitian and the trace is uniform. Thus

$$
 C(t)=I[\cos(x t/s_0)],\quad
 \mu_{2j}=I[x^{2j}]=\|P_j\|^2,\quad \mu_{2j+1}=0.
$$

Let $p_j$ be the degree-$j$ monic orthogonal polynomial and $h_j=I[p_j^2]$ its squared norm. The symmetry gives $p_0=1$, $p_1=x$ and

$$
 p_{j+1}=x p_j-(h_j/h_{j-1})p_{j-1}.
$$

The implementation computes $h_j=I[x^j p_j]$ exactly. The verifier instead eliminates the moment matrix with entries $I[x^{a+b}]$. Its successive diagonal pivots equal the squared monic norms by Gram–Schmidt. A zero pivot closes the chain. We do not divide by it.

Compress multiplication by $x$ onto degrees below $m$ to obtain the Jacobi matrix. Its $m$-node Gaussian rule $G_m$ has nonnegative weights summing to one and integrates every polynomial through degree $2m-1$ exactly. To see exactness, divide such a polynomial by $p_m$. Its quotient has degree below $m$ so the integral of the multiple of $p_m$ vanishes. It also vanishes on all roots. On the remaining lower degrees the compressed operator has the correct moments, since successive multiplication starting from the constant stays in the retained space. The usual symmetric tridiagonal form has positive off-diagonals up to any closing pivot, so the quadrature nodes are real and simple. If $h_m=0$ the measure is already supported on the roots.

For $f(x)=\cos(xt/s_0)$ let $q$ be the polynomial of degree at most $2m-1$ matching its value and first derivative at the nodes. The Hermite remainder at any real $x$ is bounded by $p_m(x)^2 |t/s_0|^{2m}/(2m)!$. There is no dependence on an assumed spectral cutoff. Since $G_m f=G_m q=I[q]$,

$$
 |C(t)-G_m f|\le h_m\,\frac{|t/s_0|^{2m}}{(2m)!}.
$$

This difference bound applies to every completion preserving the prefix. It is not a claim that exterior influence is exactly zero. We select the smallest available bound across computed ranks, allowing a coarser rank to win.

## 4. A portable curve and a first crossing

In a monic basis, the retained matrix has off-diagonals 1 and $h_j/h_{j-1}$. These are nonnegative rationals. The powers in the cosine series can be propagated as nonnegative walks, dividing by the step index at each step to include the factorial. The proposal uses 192-bit fixed-point intervals, with outward rounding at every step. The checker repeats the walk calculation with 64 extra fractional bits. It tests the sum of coefficient errors and the first unused even Taylor term. The derivative remainder through the preceding odd degree bounds that term for every real argument.

For horizon $T$, store a rational polynomial in $u=(t/T)^2$. Add the spectral error scaled by $u^m$, a uniform rounding allowance and the first omitted term scaled by its corresponding power of $u$. All three are valid simultaneously for $|t|\le T$. The floating-point plot is a convenience. Exact evaluation uses rational arithmetic. At time zero the correlation is exactly one.

A half crossing requires an additional argument. From $\sin x\ge x-x^3/6$ for nonnegative $x$ and symmetry of the spectral measure,

$$
 C'(t)\le -\mu_2 t/s_0^2 + \mu_4 t^3/(6s_0^4),\qquad t>0.
$$

So we may shorten the search interval to a rational cap strictly below $s_0\sqrt{6\mu_2/\mu_4}$ when both moments are positive. The cap is only a sufficient condition for strict decrease. Increase the commutator order and seek two rational times whose enclosures lie strictly on opposite sides of the requested level. The checker verifies the derivative guard through the right endpoint and both inequalities directly. Continuity and strict decrease establish existence, uniqueness up to that endpoint and absence of any earlier crossing. If a bracket cannot be established the claim is unresolved. In all spin checkers this is an abstention. The checker validates positive claims and supporting moments. It does not establish that no other strategy could resolve the question, or that a reported execution history, reuse flag or stopping reason is authentic. A session that stopped early for arithmetic or capacity reasons retries the expansion on any local coupling edit, even when the completed prefix did not depend on the changed coefficient.

The [Lean development](../proofs/Spin.lean) proves preservation of iterates and derived moments under the prefix hypothesis, the finite rational weighted quadrature error implication assuming exactness and the pointwise envelope, and the rational strict-slope implication. The spectral theorem, Hermite interpolation argument, Pauli implementation and interpretation of real-valued time are separate mathematical and numerical obligations.

## 5. What changed in the experiment?

The [time-curve experiment](../examples/spin.json) asks for every time up to 2. At order 18, 46,144 words are nonzero in the last level. Nineteen sites occur in the preceding levels. The [checked interval](../results/spin-proof.json) at time 2 lies within [0.17627453314, 0.17627453316]. The total uniform radius is below $8.26\times10^{-12}$. Using the same last moment directly as a cosine Taylor remainder gives $1.9141\times10^{-8}$. The monic norm gives $9.3840\times10^{-13}$ for the spectral part alone. This is a comparison of bounds. Neither ratio is a speedup. At horizon 4 the same budget cannot establish the requested tolerance.

The [first-event experiment](../examples/memory.json) stops at order nine, protecting the central site and four neighbors on each side. A field change entirely outside this set preserves the first-event evidence. Changing the central Z coefficient from 2 to 4 instead advances the first crossing to between 0.68024477 and 0.68024479. [Tests](../tests/test_spin.py) compare mixed Pauli couplings with direct dense Hamiltonian diagonalization on small chains. A separate check adds a nonlocal three-spin term outside the protected region.

[Measured costs](../results/spin.json) on the M4 after imports include 2.27 s wall for the longer response, 86.38 s for its independent Python check and 26.62 s for 4,097 rational time queries. The corresponding process CPU times were 0.085 s, 1.96 s and 0.679 s. The checker was more expensive than the native proposal. At large orders the number of words can grow rapidly, and this implementation allows at most order 30 and two million intermediate keys. The trillion-site chain is implicit. On a short chain, a dense eigensolve may be more useful, especially for many unrelated probes or late times.

## 6. A family of altered physics

The [switch experiment](../examples/switches.json) deletes selected bonds or transverse fields close to the probe. A set bit applies its replacement. Try the weaker value of each free coupling first. A cut can make further choices irrelevant. For each solved configuration inspect the terms that could act on any word of the prefix. Keep those bits fixed. Every remaining switch commutes with that prefix, so the crossing bracket covers all simultaneous assignments of those bits. Partition the remaining cases by the first fixed bit that differs, considering nearby terms first.

For the supplied 12 switches, 49 such classes cover all 4,096 configurations. The [receipt](../results/switches-proof.json) contains a representative code, fixed-bit mask, local moments and decision per class. The checker reconstructs each input, tests every free switch on every contributing word, verifies the crossing, requires pairwise disjoint classes, and sums their cardinalities. The first crossings all lie between 0.77470107 and 0.79377165. A solve budget of one is insufficient. A mistaken mask, overlapping class or missing configuration invalidates an asserted complete answer.

### Timing controls

The [control run](../results/spin-controls.json) reconstructed all 4,096 decisions from scratch. Every rational bracket agreed exactly with its class assignment. A second baseline removed graph components disconnected from the probe and identified mirror-equivalent chains. This left 171 distinct questions. The [runner](../tools/spin_controls.py) uses the same accuracy and crossing routine throughout.

| Work after imports | Solves | Wall s | Process CPU s | Process energy J |
|---|---:|---:|---:|---:|
| Commutator classes | 49 | 40.13 | 0.761 | 0.283 |
| Connected components and reflection | 171 | 125.39 | 2.271 | 0.854 |
| Separate solves and bracket comparison | 4,096 | 3,122.84 | 54.164 | 20.328 |

In this run the class calculation took 3.12 times less wall time than the stronger graph baseline. The 77.8-fold ratio to all separate runs includes a class lookup and comparison on the separate side. Independent verification was excluded from each ratio. Replaying the compact record took a further 25.56 s wall and 0.552 s CPU in the [separate benchmark](../results/spin.json). This is one run on the M4 with large differences between process and elapsed time. Compiler time, repeated cold starts, idle energy and thermal stability are outside these figures. Nothing here establishes a speed advantage over a custom solver for an integrable chain.

This experiment is restricted to time-independent Hamiltonians, the specified local probe and an infinite-temperature trace. A different initial state, arbitrary gates or a complete wave function would require a different argument. The [API](../docs/api.md) and [reproduction guide](../docs/reproduction.md) describe the exact inputs and how to repeat the checks.
