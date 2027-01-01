# How narrow a spectral line can a local calculation resolve?

**A frequency interval for every compatible exterior of a quantum chain**

A measurement with finer resolution can make a local calculation inconclusive. At Lorentzian half-width 0.85, commutator order 18 fails a 25 parts per million target on the interval of angular frequencies from 0 through 8. At order 22, every global maximum in this band lies in **[1.013671875, 1.02734375]**. The full response interval at every frequency is narrower than **24.632 ppm of full scale**. This holds even after arbitrary time-independent Hermitian changes supported wholly outside the central 23 sites, with the interactions touching these sites fixed.

The calculation bounds a mathematical observable at infinite temperature. The line shape is a chosen instrumental weighting. There is no experimental line measurement or claim of a universal quantum simulation capability.

## 1. Define the observation before computing the dynamics

Use the open chain of $N=10^{12}+1$ spin-½ sites in the [input file](../examples/quantum-line.json). Let $P$ be Pauli Y at its center. With dimensionless time and $\hbar=1$ the Hamiltonian is

$$
H=\tfrac18\left(\sum_j Z_j Z_{j+1} + 4\sum_j X_j + \sum_j Z_j\right).
$$

For energies $E_a$ and $E_b$, give their difference the mass $2^{-N}|P_{ab}|^2$ in the energy basis. The resulting probability measure $\mu$ is even. Its cosine transform gives the normalized infinite-temperature autocorrelation. We ask for the response to a unit-height Lorentzian with half-width $\eta>0$ at angular frequency $w$,

$$
R(w)=\int \frac{\eta^2}{(x-w)^2+\eta^2}\,d\mu(x).
$$

A narrower line sees more detail. An interval enclosing $R$ has an absolute width on the scale from 0 to 1. It is different from both the instrumental half-width and the interval enclosing the maximizer.

The [local memory study](07-spin.md) proves that $n$ nested commutators fix the moments through degree $2n$. Specifically the even moment of order $2j$ is the squared normalized Hilbert–Schmidt norm of $(4i[H,\cdot])^jP$ divided by $4^{2j}$. Each term acting entirely outside all words through layer $n-1$ commutes with each such word. An induction preserves the first $n$ layers under every allowed exterior change. The original long-time evolution can still change.

The approach draws on [Weyl circles in moment problems](https://arxiv.org/abs/1506.06589) and recursion methods used to study [spin correlations](https://arxiv.org/abs/1603.06588). Here we combine exact support tracking, a check of an entire continuous band and a reverse question about achievable resolution. We do not extrapolate the unobserved recurrence coefficients.

## 2. An interval from an orthogonal projection

Write $z=w+i\eta$ and $G=\int(x-z)^{-1}d\mu(x)$. Then $R=\eta\operatorname{Im}G$. Let $p_j$ be the monic orthogonal polynomials for the known moments, $h_j=\int p_j^2\,d\mu$ their squared norms, and

$$
q_j(z)=\int \frac{p_j(x)-p_j(z)}{x-z}\,d\mu(x).
$$

Projection of the function $1/(x-z)$ onto the first $n+1$ orthogonal polynomials gives Bessel's inequality,

$$
\sum_{j=0}^n |p_j(z)G+q_j(z)|^2/h_j \leq \operatorname{Im}G/\eta .
$$

Use $A=\sum |p_j|^2/h_j$, $B+iC=\sum \overline{p_j}q_j/h_j$, $E=\sum |q_j|^2/h_j$. For each supplied instance [the checker](../tools/verify_spectroscopy.py) establishes the identity

$$
 B^2+C^2-C/\eta=AE .
$$

It eliminates the rational Hankel moment matrix and evaluates the identity and the output polynomials at $2n+1$ distinct values of $w^2$. Evenness follows from the parity of the monic polynomials and opposite parity of their companions. The total degree in $w$ is at most $4n$, so interpolation suffices. This route checks the specific identity needed without invoking a general circle theorem. With $G=x+iy$, completing squares gives

$$
[\eta(Ax+B)]^2+[\eta(Ay+C)]^2\leq\eta(Ay+C),
\qquad
\frac{-\eta C}{A}\leq R(w)\leq\frac{1-\eta C}{A}.
$$

The width is $1/A$. If a norm vanishes, its polynomial vanishes on the support and $G=-q_j/p_j$ gives exact closure. The roots of the orthogonal polynomial at closure are real support points, so its denominator is nonzero above the real axis.

The native solver stores exact Pauli moments, then constructs the functions using an orthogonal recurrence. The independent replay uses integer Pauli multiplication and rational elimination. A witness frequency with lower bound above a threshold, together with a strict upper bound below the threshold everywhere outside a candidate interval, encloses every maximizing frequency. Positive polynomial coefficients after interval substitution suffice for these inequalities. The solver can give up on tight or multiple peaks. The checker validates the reported bounds even when the target remains unresolved.

## 3. What one extra order buys

| Order | Half-width | Sites protected | Uniform width bound, ppm | Peak frequency at the requested precision |
|---:|---:|---:|---:|---|
| 18 | 1.00 | 19 | 17.502 | [499/512, 507/512] |
| 18 | 0.85 | 19 | 65.682 | Unresolved |
| 22 | 0.85 | 23 | 24.632 | [519/512, 263/256] |

The [last certificate](../results/instrument-check.json) bounds the maximum response between 0.551694817 and 0.551717131, rounded outwards. At $w=3/4$ the order-21 width exceeds 31.721 ppm. Earlier nonsingular prefixes have even smaller $A$ or the same $A$, so **22 is the minimum order for this disk-width test** on this input. Other bounds using more information could do better.

An inverse experiment asks for the infimum half-width allowing the uniform 25 ppm target. At [order 18](../results/spectral-resolution.json) it lies in [0.958722, 0.95872275]. At [order 22](../results/quantum-line.json) it lies in [0.84802575, 0.8480265]. For each upper endpoint a sign check works for every frequency. At the lower endpoint one adverse frequency fails for every positive linewidth up to that endpoint, checked as a second polynomial inequality. These statements concern the uncertainty width alone. They need no assumption that the measured response is monotone in frequency.

## 4. Controls and cost

In an [eight-site control](../results/remote-spin.json) we diagonalized complete Hamiltonians. New terms on the three unprotected sites include an interaction spanning the chain. Over 513 frequencies they changed the response by up to 0.004214 at half-width 0.2 and 0.000000134 at half-width 3. Both stayed inside their respective intervals. An edit on a protected site violated the previous bounds. This control checks the implementation on finite examples. The arbitrary-exterior conclusion follows from the commutator argument.

At order 22 the last moment has 157 bits. Checked signed 128-bit amplitudes and 256-bit squared norms extend the previous implementation, which stopped at 18. The [native calculation](../include/lightcone/spin_orbits.hpp) uses reflection only after comparing all relevant couplings. A two-word orbit stores the sum of its amplitudes, so its squared norm contribution is half the square of that sum. The last layer contained 352,613 nonzero words in 176,385 representatives.

Across four paired runs per method the median moment-generation time on the M4 was 15.29 wall seconds grouped versus 34.06 ungrouped, with 0.397 versus 0.889 CPU seconds. All moment sums, counts and dependency masks agreed. Building the spectral result took 23.48 wall seconds. The inverse question reused the moments and took 14.24 more. Independent checks took 652.76 and 728.85 wall seconds, about 32.3 CPU seconds combined. The highest recorded process footprint was 240.3 MB. Other concurrent work limited wall-time comparability. These counters are observations, outside the mathematical proof.

[Lean](../proofs/Spectroscopy.lean) checks the rational implications from the disk inequality and identity to the vertical bounds, and the peak exclusion implication. The Hilbert-space derivation, symbolic interpolation implementation and native program remain outside that formalization. [Reproduction instructions](../docs/reproduction.md) include the independent replay and a deliberately inconclusive case.
