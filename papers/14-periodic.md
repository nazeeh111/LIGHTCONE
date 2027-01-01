# When 110 successive electromagnetic grids pick the wrong design

**A comparison certificate for a dissipative, three-dimensional periodic medium**

Two materials respond to the same imposed electric drive. Which one dissipates more power? In a deliberately multiscale example, every cubic Fourier truncation from cutoff 2 through 111 favors the left material. The right material wins at 112. The left wins again at 113. Every cutoff from 114 onward, including the untruncated equations, favors the right.

The actual target is the difference, so the two designs need different calculations. A real vector field that limits one design from above and a second that limits the other from below suffice. Each pair also prices an unknown common material variation by a four by four matrix. The saved rational numbers are sufficient to check the ordering without rerunning the numerical optimizer.

This is a theorem about the stated periodic model and its Galerkin projections. The example was designed to stress resolution. It does not describe the open radiating antenna, an experimental sample, or the behavior of every Maxwell discretization.

## 1. A reproducible question

The [experiment](../examples/periodic.json) uses a dimensionless periodic box with side $2\\pi$ and normalized volume measure. Set the wave number to one and the positive loss coefficient $g$ to 0.18. Use the complex electric equation

$$
 (H+i g)E=b,\\qquad H=\\operatorname{curl}\\operatorname{curl}-\\epsilon(x).
$$

The real imposed drive $b$ has cosine waves at $(1,2,0)$ and $(0,1,2)$ with vector amplitudes $(-2,1,0)$ and $(0,1/2,-1/4)$. Compare normalized dissipated powers $P=-\\operatorname{Im}\\langle b,E\\rangle=g\\|E\\|^2$ with the inner product conjugate-linear on the left. This is a fixed-current experiment. The dielectric is real with uniform loss accounted for separately. The materials share the term $0.12\\cos(x+z)-0.09\\cos(y+z)$. Add the following to it.

| Material | Constant | Fine structure |
|---|---:|---|
| Left | 4.96 | $1.45\\cos(113x+y)$ |
| Right | 4.90 | $1.45\\cos(x+113y+2z)$ |

The rapid oscillation puts a longitudinal response beyond many conventional low spatial cutoffs. A high wave number does not by itself suppress this response. At mode $k$, curl curl acts as $|k|^2 I-kk^T$, which vanishes in the longitudinal direction. The drive and the lower spatial frequencies couple into that direction through the dielectric.

A cutoff $N$ retains **all** vector Fourier modes with $\\max_i |k_i|\\le N$ and uses exact multiplication followed by orthogonal projection. It has $3(2N+1)^3$ complex component slots before symmetry. It is a Galerkin experiment without sampling aliases. At cutoff 56 and below, no two retained wave vectors can differ by 113 along an axis. The high cosine is then entirely absent from the projected operator. Larger truncations can also remain misleading.

## 2. Results frozen before the independent field challenge

| Cutoffs | Nominal material, strict winner | With variation and a required lead of 0.1 |
|---|---|---|
| 2 through 111 | Left | Left |
| 112 | Right | Unresolved |
| 113 | Left | Unresolved |
| 114 through all higher integers and the continuum | Right | Right |

The second experiment allows one arbitrary real measurable permittivity perturbation common to both designs, bounded pointwise by 0.02 in magnitude. Each also admits its own independent real perturbation up to 0.001. These values are chosen inputs. No measurements establish them. The checker includes nonsymmetric perturbations, even though symmetry helps construct the trial fields.

[The complete record](../results/cutoffs.json) contains eight nominal and ten tolerance calculations. In the latter the untruncated comparison uses 38 signed wave vectors per trial, recorded as 19 inversion pairs. It proves a right lead above **0.1244**. The same witnesses with the shared error treated independently give a lower bound below zero. This last comparison measures the benefit of using a common error in this certificate. It does not establish impossibility for every other independent-error method.

Cutoffs 112 and 113 are genuine unresolved tests at the stated tolerance with 256 trial modes. At nominal values, order at 112 is especially delicate. The first certificate proves a positive lead of only 0.01208. A separately implemented solver will be challenged to reproduce the nominal ranking at 111, 112, 113, 114 and in a larger approximation to the continuous system. These calls and their signed bounds precede those calculations. The predictions were developed using this example. They are distinct from the unseen-geometry test in [report 13](13-protocol.md).

The M4 spent 2.149 process CPU seconds on the sweep and 0.121 on replay, or 60.15 and 3.48 elapsed seconds under concurrent workloads. Peak physical footprint was 82.5 MB. Initialization of the Python environment was outside these counters. A count of spectral slots is not a runtime comparison. A well-chosen reciprocal lattice also avoids many unexcited modes.

## 3. Why two real trials suffice

The argument uses classical [variational principles for waves in dissipative media](https://arxiv.org/abs/0807.1336) and the Fourier representation familiar from [periodic Maxwell methods](https://doi.org/10.1364/OE.8.000173). Our experiment combines complementary real trials, a common-variation price and simultaneous coverage of nested grids.

On the full complex vector $L^2$ space, the real symmetric Fourier multiplier for curl curl is self-adjoint on its maximal square-summable graph domain. Bounded real multiplication preserves self-adjointness on that domain. The imaginary shift $ig$ gives an inverse of norm at most $1/g$. The same conclusions hold for the finite orthogonal projections. This use of loss matters. Setting it to zero invalidates the argument.

Write $E=p-iq$ with real fields $p,q$. Then $Hp+gq=b$ and $Hq=gp$. At any real trials $u,v$ in the domain, define

$$
U(u)=g\\|u\\|^2+\\|b-Hu\\|^2/g,
\\qquad
L(v)=2\\langle b,v\\rangle-g\\|v\\|^2-\\|Hv\\|^2/g.
$$

Expanding and using symmetry gives

$$
U(u)-P=g\\|u-p\\|^2+\\|H(u-p)\\|^2/g,
\\qquad
P-L(v)=g\\|v-q\\|^2+\\|H(v-q)\\|^2/g.
$$

These identities hold for arbitrary trials, even if a floating solver stops early or a proposal came from another program. To prove that B beats A choose $u$ for A's upper bound and $v$ for B's lower. The gap is at least $L_B(v)-U_A(u)$. No rounding of estimated forward solutions is trusted.

## 4. From one trial to an interval of resolutions

Let $S$ be the smallest cube containing the drive and both trials. Choose a larger cube $T$ or the entire mode space. In the two squared terms use the projection onto $T$ of $b-H_Au$ and $H_B v$. For any intervening grid, the squared norms can only decrease when projected again. A smaller norm raises the lower bound and reduces the upper bound. Thus a **single signed inequality** covers all intervening grids. This argument says nothing about monotonicity of either true response.

For a finite Fourier trial, known medium and fixed drive, the full images have finite support. Only the drive, retained modes and shifts by each signed wave vector in the material law can be nonzero. Every other mode is zero by convolution, even in the continuum. The [independent program](../tools/verify_periodic.py) gathers this entire support and takes two cross products at each wave vector. It uses rational coefficients and integer trial amplitudes divided by a power of two.

## 5. A common material error is one unknown function

Let $r=b-H_Au$ and $h=H_Bv$, projected onto $T$. A real additive permittivity error shifts the first by $+\\delta_Au$ and the second by $-\\delta_B v$, with projection understood. The quadratic increase in their combined squared norms is bounded by $(a+d)^2(\\|u\\|^2+\\|v\\|^2)$, where $a$ bounds the common part and $d$ bounds either independent part. The independent linear contribution is bounded by $dB$, where $B=2(\\|u\\|\\|r\\|+\\|v\\|\\|h\\|)$.

For the shared variation the two linear contributions can cancel pointwise. For each Cartesian component form the real four-vector $z=(u,r,v,h)^T$ at that point. Let $J$ be symmetric with entries $J_{12}=1,J_{34}=-1$ and their transposes, all others zero. The common integrand is $\\delta z^T J z$. Find a rational symmetric matrix $M$ for which $M+J$ and $M-J$ are positive definite. Then

$$
 \\delta z^T J z \\le a z^T M z.
$$

Sum over components and integrate. The price is at most $a\\operatorname{tr}(MG)$, where $G$ is the four-vector Gram matrix of the fields. Projection causes no extra cross term since $r,h$ are already in $T$. Use the smaller of this bound and $aB$. The total penalty on the difference of powers is the sum of both linear costs and the quadratic cost divided by $g$.

The numerical search forms an approximate matrix from the absolute eigenvalues of $G^{1/2} J G^{1/2}$ with a regularized inverse scaling. The checker ignores that algorithm. It checks the two sets of leading principal minors by exact cofactor expansion, forms the exact Gram products by Parseval's identity and rounds the separate norm products outwards.

## 6. Selection, replication and limits

The [solver](../lightcone/periodic.py) starts with the drive. It minimizes each positive quadratic on a sparse space, scaling transverse and longitudinal coordinates by the corresponding homogeneous graph norms. Forcing the projected field residual to vanish can hide unresolved structure. Here the least squares objective also contains the residual just beyond the trial space. An unrepresented normal-equation gradient suggests additional waves. A score favors the two trials that currently give the better lower bound. Every expansion rechecks the exact inequality. Removing high shells can extend a certificate to smaller grids. All removals are rechecked.

[Lean](../proofs/Periodic.lean) proves componentwise rational inequalities for the two trials, the price of a bounded scalar perturbation and the final decision implication. It does not formalize the functional analysis, integration, code or assembly. The proof of the infinite statement above uses those additional mathematical steps. The independent checker validates every claimed lower bound from the data. It makes no assertion about elapsed times or the search history.

```sh
python3 tools/verify_cutoffs.py examples/periodic.json results/cutoffs.json
python3 tools/verify.py results/periodic.json --world examples/periodic.json
./lc run examples/periodic.json --evidence-only -o build/periodic.json
python -m tools.periodic_study examples/periodic.json --save build/cutoffs.json
```

The sign and required margin are explicit. Failure to prove a sufficient margin leaves the comparison open. No conclusion about fabrication, uncertain loss, a dispersive medium or a radiating boundary follows from these data.
