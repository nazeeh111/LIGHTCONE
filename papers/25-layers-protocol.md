# Can a model forget every interface?

The early periodic examples used finitely many Fourier harmonics and known orientations. A two-phase material can have jumps and infinitely many nonzero harmonics. We want to decide a comparison without knowing the order of the layers, their thicknesses or the exact shapes of the interfaces.

## Experiment fixed before the bound and reference calculations

On the three-dimensional periodic cube of side $2\pi$, solve $(\mathrm{curl}\,\mathrm{curl}-\epsilon+i g)E=b e^{i q\cdot x}$ with a single complex plane-wave drive. Use normalized volume integration. The higher power $g\lVert E\rVert^2$ wins. Fix the [two designs](../examples/layers.json). The wave vector is (1,2,2). A spatial phase distinguishes this drive from an earlier real cosine. The materials are real and binary. The positive loss $g=0.40$ is fixed.

For each material partition the axial coordinate into any integer number of equal slabs at least 4096. The two designs need not have the same slab count. Each whole slab must contain exactly half high material by volume. Within a slab the two phases may be arranged measurably in any order, with no smaller length cutoff. Let $p(s)$ be the fraction of high material across the section at axial coordinate $s$. Require that the axial average of $p(s)(1-p(s))$, divided by $1/4$, is at most 1/4000. Perfectly stratified sections have zero mixing. The full allowance includes one completely mixed slab out of 4096. The boundary of the large cube is periodic. No repeated small unit cell is required.

**Hypothesis.** The left material should dissipate more on an initial range of cubic Fourier Galerkin cutoffs beginning at 2. The right should dissipate more in the continuous problem. The comparison should hold by more than 0.05 in each direction under the entire contract. Find how many consecutive misleading resolutions can be certified, and report failures even with additional computation. The hypothesis comes from the arithmetic and harmonic averages of a layered medium. A formal limiting tensor alone gives no finite-scale guarantee.

## Independent field challenge

First publish the computed bound or abstention. Then use tangential electric and magnetic traces propagated through the true piecewise-constant materials, with an independent check on the field approximation. Use cubical Fourier truncation of the exact material for coarse controls. The comparison concerns specified continuous problems and specific Galerkin approximations. It does not test staircasing on an aliased grid.

At exactly 4096 slabs test three profiles on both axes. Each slab has four equal pieces. Choose one high pair among 01, 02, 03, 12, 13, 23 in that order.

1. Use 01 everywhere.
2. Choose one of the six pairs per slab using Python's `random.Random(461729)` and consecutive `randrange(6)` draws.
3. Use 01 in the first half of the domain and 23 in the second half.

Also test a three-dimensional change of the second stack. In slab 2048, counted from zero, switch to the complementary high pair on exactly half the transverse area. Use the two opposite quarters where the signs of the sines of the two other coordinates agree. This preserves the high fraction at every axial position on that slab at 1/2. Report explicitly whether this instance gets a full independent field solve or an enclosure from a nearby trial, and how much precision is lost.

This study targets information requirements. It does not assume that a capable specialist solver would ever allocate a dense three-dimensional grid for a planar stack.
