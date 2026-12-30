# What the antenna certificate guarantees

The target is the exact solution of the **archived binary64** principal system for a fixed tile layout. The checker independently constructs the active edges and the port from 21 lines of text. It compares the operator files to the run’s hashes. Hashes detect mismatched evidence relative to a trusted record. They do not authenticate the author.

Let A be the constrained block, R an approximate inverse and r the exact residual A j + B p of a trial current j. A GPU or any numerical library may propose R and j. Realify complex numbers into pairs of rationals. The induced maximum norm is the largest row sum of the absolute values of real and imaginary components. If d ≥ ‖I−RA‖∞ and d < 1, the square matrix is nonsingular. Indeed the geometric series for (RA)⁻¹ converges. For e = j_exact − j and w = −Rr, the error obeys e = w + (I−RA)e. The maximum coordinate gives ‖e‖∞ ≤ ‖w‖∞/(1−d). Every real row q of a complex observation therefore satisfies

    |q(e−w)| ≤ ‖q‖₁ d ‖w‖∞/(1−d).

[Lean](../proofs/Projection.lean) checks the last step from the row bounds, maximum and error identity for arbitrary finite rational rows, plus the scalar Schur and reverse-pivot identities. The proof uses Lean’s standard axioms. It does not verify the program that assembles A, nonsingularity via the geometric series, the C++ implementation, interval code, compilers or hardware.

## Arithmetic

For each matrix choose a binary shift so the largest scaled component has absolute value below 2⁴⁶. Truncate to signed integers. Each realified row of the omitted remainder has absolute sum at most 2n in scaled units. With U and V the integer versions of R and A, and t the sum of the shifts, the checker bounds the numerator of d by

    ‖2ᵗ I − UV‖∞ + 2n (‖U‖∞ + ‖V‖∞ + 2n).

The numerator uses the realified norm throughout. Divide by 2ᵗ. For n ≤ 4096, each real or imaginary product sum is bounded by 2¹⁰⁵, and summing both components across a row gives at most 2¹¹⁸ before adding the diagonal. Reject t outside [0,122]. These bounds leave space for the quantization remainder in signed 128-bit accumulation. Scaling assumes ordinary IEEE binary64 with subnormals and a representable largest scaled entry. The checker must be built without unsafe math transformations.

The remaining products use Python integers and common powers of two. This includes port weights as stored after reflection, the exact residual, its preconditioned correction, and the measured rows. Rational intervals propagate through the impedance, reflection coefficient, directivity and objective. Decimal model constants and a bracket for π are explicit. Converting endpoints to binary64 adds one outward step. A comparison with a reported float requires **both** endpoints of its enclosing interval to lie within the specified absolute tolerance. The resulting error budget is local to the archived system. No mesh, PML, material or manufacturing uncertainty is absorbed into that tolerance.


## Port provenance

The original cold log and the first full ranking record predate an explicit port field. A [separate reconstruction](../results/port-witness.json) records the binary64 weights at indices 991 and 1023. They are `0x1.0000000000001p+1` and `0x1.6a09e667f3bcdp+0`. The first is one step above 2 because it comes from the product of two rounded square roots. Both point certificates were rerun with these explicit values. Legacy records without a port use this exact pair. New records with a different port are rejected.
