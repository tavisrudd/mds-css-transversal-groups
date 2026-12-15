# Exact transversal logical groups of quantum MDS--CSS codes

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.21766797-blue.svg)](https://doi.org/10.5281/zenodo.21766797) · Originally published 2026-08-03 ([10.5281/zenodo.21766798](https://doi.org/10.5281/zenodo.21766798))

This source tree contains *Exact Transversal Logical Groups of Quantum
MDS--CSS Codes* and its paper-local verification package.

[Read the paper (PDF).](https://tavisrudd.github.io/mds-css-transversal-groups/mds-css-transversal-groups.pdf)

For an odd-prime linear `[2m,m,m+1]_q` MDS code, the paper proves that the
code conductor `Cond(C,C⊥) = (C^(star 2))⊥` has dimension zero or one and that
this dimension selects the exact fixed-coordinate, site-dependent projective
transversal logical group: `F_q^2 ⋊ SL_2(q)` when the conductor is nonzero and
`F_q^2 ⋊ T` otherwise.  Equivalently, the coordinatewise CSS endomorphism
algebra is `M_2(F_q)` or `F_q × F_q`.  Stabilizer-AME rigidity supplies the converse: every
tensor-product logical implementation is Clifford factor by factor.  The
linear `SL_2(q)` action has coherent Weil lifts, while its affine extension
retains the Heisenberg obstruction to scalar splitting.

For fixed parties over any prime power, the Frobenius orbit of the signed
complementary Pluecker-product tensor classifies equal-phase linear MDS--CSS
states under local unitaries. The reconstruction imports Loewy’s no-cut
principal-minor theorem; the quantum converse uses additive conductors and
the companion rigidity theorem. Lean proves that equality of projective association
tensors is equality of all principal minors. From the dimension and minimum distance
of the systematic code it also proves that each crossing block has rank equal to the
size of the smaller side. This verifies the irreducibility and rank hypotheses in
the application of Loewy’s theorem. Given that theorem, Lean derives fixed-coordinate
diagonal equivalence to the systematic row code or its Euclidean dual. Both branches
from matrix similarity are checked directly, including the dual generator
`[I | −A⁻ᵀ]`. The converse recovers a single scalar for every complementary coordinate
from a marked scaling of the code or its dual. Together these give the
ground-field biconditional. Over a finite field, Lean also proves that each
specified Frobenius power satisfies the projective tensor test exactly when
that same power satisfies the marked code test, allowing duality. Dividing
by the base coordinates gives one test per exponent below the field degree.
Only the implication from tensors to codes uses Loewy’s theorem. Lean constructs
the fixed-party product unitary from a marked twist or dual twist and proves the
Fourier dual-state identity for every half-dimensional linear code over a finite
field; this direction needs no MDS hypothesis. The reverse quantum implication
uses the manuscript’s conductor and rigidity arguments.

For six coordinates, nonzero code-to-dual conductor is exactly
self-association of the six-arc and hence the conic boundary.  On an explicit non-GRS pencil, one
degree-eight quotient classifies projective and monomial-code equivalence over
odd fields and local-Clifford and local-unitary equivalence over odd prime powers up to
Frobenius.  A separate worked example distinguishes error-syndrome geometry from
the parity-check conic criterion.  Orbit and double-coset lemmas replace the
largest finite searches in the pencil and transport arguments; exact
certificates independently replay the remaining six-point calculations.  The all-length
multiplier and group theorems are conceptual.

Build and verify from this directory:

```text
make check
python3 supplement/verify.py --replay
```

The TeX source, bibliography, figures, and evidence package are entirely
local to this root. No symlink or parent-relative TeX input crosses into the
companion AME-rigidity paper.

The formal source lives in the shared `RelativeConicArcs.AMELU` Lean namespace.
This paper's checked surface is exactly the transitive closure of the
import-only gate `RelativeConicArcs.Gates.MDSCSSTransversalGeometry`, and the
axiom dependencies of every declaration the paper cites are printed by
`RelativeConicArcs.Gates.MDSCSSTransversalGeometryAxioms`. A content-addressed
record of that closure — its modules, imports, terminal names, axiom facts,
exporter digest, and toolchain identity — is kept with the Lean development and
is summarized in `supplement/EVIDENCE.md`. The dictionary, multiplier-line,
syndrome, pencil quotient, Frobenius-sector, and abstract party-splitting
statements are kernel-checked. For every invertible systematic block, Lean
identifies the normalized signed complementary determinants with the balanced
principal minors and proves that the unbalanced minors vanish. Loewy's
reconstruction theorem and the passage to quantum equivalence enter in the
manuscript. The exact-carrier, classification, logical-phase, separator, and
transport results take their separately proved or certified inputs as explicit
hypotheses. Three six-party graph cardinalities and the two marginal-moment
consequences of the star count also have kernel proofs.

The source is licensed under CC BY 4.0. Public identifiers, remote creation,
push, deposit, and submission remain author decisions.

## AI assistance

This project was developed with extensive assistance from OpenAI Codex and
Anthropic Claude. Under the author's direction, the systems assisted
with proof exploration, literature research, symbolic and finite computation,
code and formal-proof development, verification, and manuscript drafting and
revision. The author checked the resulting arguments, computations, code, and
cited sources, reviewed and edited all AI-assisted material, and assumes
responsibility for all content.
