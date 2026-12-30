# Claim-level evidence report

All commands below run from `supplement/` in the standalone repository.  The
single full replay command is

```text
python3 verify.py --replay
```

It first checks the byte count and SHA-256 digest of every file the claims depend on,
then invokes each generator with `--check`.  Each generator reconstructs its
canonical JSON certificate in memory and requires byte-for-byte equality with
the tracked certificate.  No randomness, floating point, network access, or
external computer-algebra package is used.

The integrity-only command ends with
`verified 23 evidence artifact(s)`.  A successful full run additionally ends
with `replayed 11 evidence bundle(s)`; each generator reports a successful
comparison with its tracked certificate.

## Imported bundles

| Result | Exact paper-facing domain | Generator and certificate | Independent replay or invariant check |
|---|---|---|---|
| `thm:dictionary`, Clebsch/GRS separation | The displayed Clebsch `AME(6,11)` state versus every six-point GRS-derived state, allowing all party permutations; no classification of other non-GRS states | `2026-07-19-clebsch-ame-equivalence.{py,json}` | CSS shortening is checked against direct shortening of the full Lagrangian; all 924 GRS evaluation sets are enumerated, and a separate 950,400-candidate anchored LC test checks the standard extended-RS representative. |
| `thm:lc-pencil`, `cor:lu-lc-pencil` replay | The admitted non-GRS pencil over odd finite fields, with the exact excluded factors and exceptional branch/recovery collisions stated in the manuscript | `2026-07-23-holonomy-completeness.{py,json}` plus the hash-pinned pencil-arithmetic input | The manuscript's ten-orbit formula carries the holonomy claim; canonical classes, direct pairwise projectivity, explicit projectivities, direct-Lagrangian holonomy, and marginal moments are replayed over eight prime fields and four extension fields. |
| `thm:logical-phase`, `thm:q13-lu` replay | The fixed-party logical group in the theorem's odd-field six-arc domain, and the exact pair of q=13 classes in the collision bucket | `2026-07-23-ame-perfect-tensor-physics.{py,json}` | Candidate symplectic maps are checked against full Lagrangian row spaces; generators are independently closed; symbolic Gale identities are replayed at q=11,13,101; the q=13 copy contractions independently replay the double-coset-derived orbit sums. |
| `thm:lu-h3-grs` | Every odd good non-GRS H3 reduction versus the GRS locus; bad and GRS reductions are excluded | `2026-07-23-h3-ame-uniform-lu-separation.{py,json}` | Exact arithmetic in `Q(tau)` and exact `S_6` closure prove the formula; an independent q=19 replay compares chord-concurrency determinants with direct ranks of sums of shortened Pauli Lagrangians. |
| H3 orientation boundary | Every odd H3 reduction in the stated domain; this identifies the LC-forgettable pentad orientation and does not classify the fixed-permutation LU kernel | `2026-07-23-h3-pentad-orientation-lu.{py,json}` | Integral isoduality and complete q=11/q=19 projective permutation lists are checked computationally; the finite-Fourier code-duality lift follows independently from character orthogonality. |
| Four-copy rank-drop divisor replay | The admitted pencil, with characteristics 3/5 as boundary coincidences, 7 as component merger, and 11/13/41 as ramification phenomena | `2026-07-23-contraction-rank-drop-divisor.{py,json}` | Exact quotient-field row reduction and integral maximal-minor witnesses independently check the manuscript's double cosets and rank counts; direct finite-field Gaussian elimination replays every admitted parameter for q=7,11,13,17,19,23,29,31. |
| `thm:transport-divisor` replay | The four-copy contraction and its two divisor components, double-coset multiplicities, and stated exceptional arithmetic | `2026-07-23-four-copy-cover-holonomy.{py,json}` | A signed cycle-cover ledger and fraction-free determinant independently evaluate a representative determinant for each of the three double cosets of rank drop; a third replay compares the `24 x 21` section and `9 x 9` transport kernels for all 720 party assignments at six exact `(q,t)` pairs. |
| `cor:transport-characteristics`, determinant factorization | Every one of the 720 coordinate assignments, as identities in `Z[y]` with `y=(t-1)^2/t`; the printed table of 17 representatives, their orbit sizes and the symmetries that define the orbits | `2026-12-23-transport-determinant-factorization.{py,json}` | Each factorization is compared at more integers than the degree bound. All 720 determinants are evaluated directly, without using the symmetries. The passage from the factorization to the ranks is proved in the text. |
| `cor:transport-characteristics`, `thm:q13-lu`, direct ranks | All 720 assignments at every regular parameter over F_7, F_9, F_11, F_13, F_25, F_27 (F_3 and F_5 have none), and at every regular parameter with `(z-2)(9z-4)=0` over F_41 and F_49. This includes `t=-1` in characteristics 7, 11, 13 and 41. Other fields are not covered by this bundle | `2026-12-23-transport-rank-replay.{py,json}` | Gaussian elimination on the 24-by-21 matching matrix, built from the parity-check columns alone. It shares no code with the factorization bundle, and its rank-20 sets are compared with the factors recorded there. |
| `thm:h3-party-extension` replay and supplementary party-extension examples | The certificate contains twelve prime-field rows. The H3 and equivalent `z=1` rows independently check the manuscript's integral `S_5` theorem; six additional rows are supplementary examples rather than paper theorems. No arbitrary-six-arc or extension-field splitting claim is made. | `2026-07-25-ame-lu-party-extension-examples.{py,json}` | The checker exhausts all 720 party permutations per row after a complete fixed-kernel anchor normalization, checks the full CSS Lagrangian, records every normalized factor, and verifies explicit complements and parity actions. The six q=11 fixed-kernel, party-image, and total-group orders are independently compared with the separate perfect-tensor census. |
| `prop:additive-conductor`, `thm:additive-label-groups`, `prop:pencil-hermitian-gale` replay | Additive conductors of sixteen listed code pairs over F_4, F_8, F_9, F_16, F_27; fixed-coordinate label groups of the hexacode, the four Hermitian pencil points of F_9, one Euclidean and one zero-type control, and the zero-type pencil point t = 2a+1 of F_49 (label group of order 2016 with 96 semilinear elements); every regular pencil parameter over F_9, F_25, F_27, F_49, F_81, F_121, F_125, F_169. The theorems are proved in the text for every finite field; this certifies only the listed cases | `2026-11-26-additive-mds-conductors.{py,json}` | Each F_p-dimension from an explicit F_p-linear system is compared with the Galois-sector count from independent F_q Schur-product ranks; Hermitian label groups are enumerated over the whole additive label algebra; the F_49 label group is enumerated by solving for the Z-block forced by each X-block, a shortcut checked against full enumeration at the F_25 control; and the proof's explicit map is checked to be an injective homomorphism onto the directly enumerated unitary group of `[[0,1],[-1,0]]`; at every pencil point the code-to-dual sectors are compared with the roots of `D_tau` and the normalized matrix with its closed form. A separate SageMath/GAP replay outside this package found explicit isomorphisms with GU_2(2), GU_2(3), GU_2(7), Sp_2(9), GL_1(25) and GL_2(7). |

## Certificate and trust boundary

The JSON files certify the exact bounded enumerations, identities, ranks,
histograms, group closures, and finite-field replays described in the table.
They do not enlarge the theorem domains stated in the manuscript, prove a global
LU--LC conjecture, classify arbitrary minimal-support AME tensors, or show that
four copies are globally minimal.

The trusted computational boundary is Python 3 integer arithmetic, exact
rational and polynomial arithmetic implemented by the generators, deterministic
finite-field Gaussian elimination, canonical JSON serialization, and the
standard Pauli/stabilizer and copy-contraction dictionaries used in the paper.
The conceptual all-field arguments and the correspondence between these
computations and the manuscript statements remain mathematical proof
obligations in the text.

## Lean claim crosswalk

The shared Lean 4 source uses toolchain `v4.32.0-rc1` with the pinned Mathlib
revision recorded beside the development.  The formal companion has two
semantic roots:

- `RelativeConicArcs.Gates.MDSCSSTransversalGeometry`, an import-only gate
  whose transitive closure is this paper's checked surface; and
- `RelativeConicArcs.Gates.MDSCSSTransversalGeometryAxioms`, which imports only
  that gate and prints the axiom dependencies of every declaration cited here.

All declaration names below are in the `RelativeConicArcs.AMELU` namespace.

- In `AssociationPrincipalMinor`,
  `normalizedSystematicAssociationCoordinate_eq_principalMinor` identifies
  one signed complementary coordinate divided by its base coordinate with
  the corresponding principal minor.
  `normalizedSystematicAssociation_eq_iff_principalMinors_eq` proves the
  equivalence for the entire family of minors. The ambient hypothesis is
  invertibility of the systematic block over a field.
  In `ProjectiveAssociationCoordinates`,
  `signedComplementaryMinorProduct_eq_of_sameColumns` proves independence
  of order in either column list, and
  `systematicAssociation_proportional_iff_principalMinors_eq` expresses
  projective equality by one common nonzero scalar.
- In `SystematicAssociationCutRank`, `systematicAssociation_restriction_rank`
  computes the rank for arbitrary row and column sets. For complementary
  sets, `systematicAssociation_cutRank_of_isMDSCode2m` derives the smaller-side
  formula from the dimension and minimum distance of the systematic row code.
  `systematicAssociation_exists_ne_zero_across_cut` and
  `systematicAssociation_no_rankOne_cut` verify the two cut hypotheses in the
  application of Loewy's principal-minor theorem.
- In `MarkedSystematicCodeEquivalence`,
  `systematicRowCode_equivalent_of_diagonalSimilarity` and
  `systematicDualCode_equivalent_of_transposeDiagonalSimilarity` turn
  invertible diagonal conjugation into fixed-coordinate code equivalence.
  In `SystematicGaleRowCode`, `systematicRowCode_neg_inv_transpose_eq_dualCode`
  identifies the transpose branch's signed generator with the Euclidean dual.
  `systematicRowCode_equivalent_or_dual_of_proportional` composes the
  principal-minor, cut-rank and code-equivalence steps. It takes the universal
  no-cut principal-minor theorem as an explicit argument and compares
  tensors over the ground field before a Frobenius twist. Only the first
  row code needs the MDS hypothesis: the base coordinate forces the
  comparison block to be invertible.
- In `MarkedAssociationClassification`,
  `systematicAssociation_proportional_iff_markedEquivalent_or_dual` proves
  the ground-field biconditional with no-cut reconstruction supplied.
  `systematicAssociation_proportional_of_markedEquivalent` and
  `systematicAssociation_proportional_of_markedDualEquivalent` prove the
  code-to-tensor direction directly for arbitrary square systematic blocks.
  `systematicAssociationCoordinate_row_column_scaling` and
  `systematicAssociationCoordinate_galeDual_scaling` give the exact common
  factors. In the dual case a scaling onto a code on the same systematic
  half forces the starting block to be invertible.
- In `MarkedAssociationFrobeniusOrbit`,
  `systematicAssociation_galoisOrbit_iff_markedTwistEquivalentOrDual` gives
  the prime-field Galois orbit criterion for the two classical conditions.
  `systematicAssociation_normalizedFrobenius_iff_markedTwistEquivalentOrDual`
  compares the normalized signed coordinates for a specified bounded power.
  `systematicAssociation_boundedFrobenius_iff_markedGaloisEquivalentOrDual`
  ranges over all such powers, and
  `systematicAssociation_primeFieldOrbit_iff_proportional` gives the
  prime-field reduction. In `FieldTwistDualCode`, `fieldTwistCode_dualCode`
  identifies the twist of the Euclidean dual with the dual of the twist.
  The code-to-tensor direction for an individual
  automorphism applies over any field. The tensor-to-code direction uses
  the MDS source and the explicit no-cut reconstruction input.
- In `EqualPhaseFourierDuality`, `genericLocalAction_fourier_equalPhaseState_dual`
  proves the normalized positive-character Fourier transform carries an
  equal-phase state to the state of its Euclidean dual, exactly, for every
  half-dimensional linear code over a finite field. In
  `MarkedCodeStateLocalEquivalence`,
  `fixedPartyUnitaryTransport_of_markedTwistEquivalentOrDual` constructs the
  fixed-party product unitary for a marked twist or dual twist without an MDS
  assumption. `fixedPartyUnitaryTransport_of_systematicAssociation_galoisOrbit`
  composes this with the systematic tensor-orbit criterion, assuming source
  MDS parameters and the no-cut reconstruction theorem. The reverse quantum
  implication remains the manuscript conductor and rigidity argument.
- `Dictionary` and `StabilizerDictionary` cover the MDS--CSS and stabilizer
  dictionary, ending in `isAME_equalPhaseState_iff_isMDSCode634`,
  `cssLabelSpace_isPauliLagrangian`, and
  `equalPhaseState_hasMinimalComputationalSupport`.  The character realization
  `exists_pauliLabel_pairing_eq_dual` supplies the linear algebra behind the
  imported Pauli phase correction.
- `DiagonalIsoduality` proves the arbitrary-length multiplier and nullity
  theorems, including `diagonalMultiplierSpace_finrank_le_one` and
  `isDiagonallyIsodual_iff_finrank_eq_one`.  `EncoderTransversal` gives the
  hypothesis-explicit exact-carrier interface
  `fixedPartyProjectiveTransversal_eq_affineSpecialLinear_or_splitTorus` with
  its isodual and nullity dichotomies.
- `PencilClassification`, `LUPencilClassification`, `ExtensionFieldPencil`, and
  `SyndromeGeometry` cover the unconditional scalar quotient
  `pencilZ_eq_iff_samePencilYOrbit`, the classification and local-unitary
  terminals `admitted_nonGRS_pencil_classified_by_z` and
  `locallyUnitaryEquivalent_admitted_nonGRS_pencil_iff_pencilZ_eq`, the
  extension-field divisor algebra `twistedPencil_sectors_disjoint`, and the
  syndrome core `existsUnique_arcSyndrome_weight_three_on_support`.  The
  geometric and representation-theoretic bridges remain explicit structure
  fields.
- `MarginalMoment`, `LogicalPhase`, `FourCopyContraction`, `TransportDivisor`,
  and `PartyExtensionSplitting` formalize the algebraic or implication layers
  of the finite applications, ending in
  `not_locallyUnitaryEquivalent_of_ten_vs_atMostSix_concurrences`,
  `fixedPartyKernel_eq_specialLinear_or_splitTorus`,
  `q13_zFour_not_locallyUnitaryEquivalent_zTwelve`,
  `reducedTransportDivisor_eq_zero_iff_z`, and
  `genericPartyPermutationExtension_splits_iff`.  The finite ranks and six
  residual concrete complements are supplied by the certificates above; the
  integral icosahedral complement is manuscript-only.

The kernel checks the graph cardinalities `card_marginalTriples`,
`card_marginalStars` and `card_perfectMatchings`, as well as the consequences
`rankFourMultiplicity_eq_sixty_add_concurrency` and
`not_locallyUnitaryEquivalent_of_ten_vs_atMostSix_concurrences`.
The axiom audit records at most `propext`, `Classical.choice` and
`Quot.sound` for the cited declarations. A hypothesis-explicit terminal
checks only the deduction from its stated inputs: it does not prove the finite
rank, orbit, propagation, or geometric facts those inputs assert, which is why
the certificates in this supplement and the manuscript proofs remain load
bearing.

The broad `AMELUAggregate` closure mixes this development with the companion
rigidity paper's material and is not this paper's formal contract.

## Bibliography reproducibility

The compiled PDF is tracked; its bibliography is not stored separately.  The
`.bbl` that reaches the PDF is regenerated by `bibtex` from the tracked
`refs.bib` during `make check`, which is also the command that rebuilds the
PDF, so the printed references are reproducible from tracked bytes and from
that one command.  Every reference in the tracked PDF therefore has a tracked
source entry, and no build output carries bibliographic content that
`refs.bib` does not.
