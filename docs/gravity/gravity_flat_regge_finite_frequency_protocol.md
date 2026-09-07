# Exact finite-frequency flat Regge control: prospective protocol

Date: 2026-09-07. No new 600-cell background or matter prescription.

## Route decision and prior-art gate

P-WAVES remains the active physics goal. The corrected dust seed and the
intrinsic weak dictionary do not yet specify on-shell coarse/fine data or
moving matter. Choosing a coarse geometry constraint just to obtain a root
would not resolve that issue. The existing independently open flat control
can test elimination of auxiliary variables and physical wave classification
without that unresolved choice. It is a calibration, not a replacement of
the original carrier or evidence of its physical validity.

The map and gravity notes were searched for flat, finite frequency,
characteristic, dispersion, Schur reduction, tensor and hyperdiagonal.
`gravity_flat_regge_wave_control_result.md` certifies the leading symbol but
explicitly leaves the fixed axial finite-frequency problem open. Do NOT
rerun the old action-stencil construction or the curved branch-B census.

Primary sources inspected:

- [Hamber--Williams](https://aeneas.ps.uci.edu/ttmodes_prd.pdf), II.B,
  equations (2.39)--(2.40): hyperdiagonal absence at quadratic order and
  the weak-field Einstein correspondence.
- [Dittrich, arXiv:2105.10808](https://arxiv.org/pdf/2105.10808), section
  III and IV.B.5, printed pp. 10--11, equations (4.8)--(4.9): elimination
  of four body-diagonal variables and the Euclidean lattice metric block.
  Its main subject is AREA Regge, but IV.B.5 explicitly concerns LENGTH
  Regge. We do not import area degrees of freedom or Euclidean signs.

KNOWN: quadratic elimination, flat diffeomorphism nulls and lattice
Einstein propagation. CONTROL: the saved action-derived Lorentzian stencil.
OPEN before this calculation: its exact axial finite-frequency reduction,
all characteristic factors, root kernels and transverse observable ranks.
No claim of external novelty follows from a search or successful control.

## Complete hypotheses and data

Infinite translation-invariant Freudenthal hypercubic vacuum lattice,
all 24 simplices per cube, zero Lambda, signature (-,+,+,+), time step
1/2 and spatial steps 1, unchanged continued Regge action. Retain all 15
signed squared-edge variations and the 50 causal-curvature rows.

Use only the saved stencils from `gravity_flat_regge_wave_control.json`, SHA
b8f9e42e581c69a1b2fc99c9a65e7960ab543670af689ec084e8fc3285744d2d.
Their independent geometry audit is already accepted. Do not reconstruct
or rerun them. New independent checking concerns the decisive algebraic
reduction, not a second copy of their old geometric derivation.

Use temporal Bloch phase z and x phase w, with y=z_spatial=1. z,w are
nonzero Laurent variables. Reciprocity means transpose plus z->1/z,
w->1/w, not ordinary transpose at complex Bloch phases. The frozen
numerical spatial phase is w=(3+4*i)/5, selected in the previous protocol.
We additionally retain symbolic w to distinguish a dispersion relation
from a single frequency. No spatial-direction census is authorized.

No canonical time or speed is inferred from this supplied lattice. The
positive-frequency convention is omega=arg(z), Omega=2*omega in physical
coordinates, and k=arg(w); reversing the Fourier convention swaps partners.

## Primary reduction, fixed before execution

1. Parse H(z,w), K(z,w) and the geometric displacement Y from the frozen
   artifact. Check reciprocity and HY=KY=0 exactly. The known hyperdiagonal
   vector A=e_15 satisfies HA=0 but KA!=0 and remains in its own ledger.
   Removing it from a determinant is not gauge fixing or declaring it
   unphysical in the full nonlinear theory.
2. Of the 14 remaining edges, retain the 10 axis/face-diagonal variables
   (bit count <=2). Eliminate the four body diagonals (bit count 3) by
   THEIR equations: E=Hmm-Hma*Haa^-1*Ham. Record Haa and its determinant;
   retain every exceptional zero or pole. Check the exact block identity
   and EY_metric=0. Setting the auxiliaries to zero is a negative control,
   not an alternative accepted prescription.
3. Gauge-fix with the FOUR declared linear conditions
   q_2=0, q_3-w*q_1=0, q_6=0, q_10=0 (binary edge masks; bit 0 is time).
   Derive det(F*Y_metric) before using the chart. It is expected nonzero
   for w!=1, independent of z. If it has more exceptional sets, record
   them. Let Z include the six remaining independent coordinates. Form
   R=Z(-k)^T E Z(k), where the minus sign means reciprocal phases.
4. Factor det R EXACTLY over rational Laurent functions of z,w. Record
   every factor, multiplicity, denominator, gauge-chart and auxiliary
   exception. No scalar wave equation is inserted into H or used to select
   a favorable factor. At the frozen w classify ALL nonzero temporal roots.
   For polynomial degree <=4 use exact radicals; otherwise preserve exact
   algebraic roots and report any unfinished classification OPEN.
5. At every isolated root compute the full H kernel and curvature rank,
   distinguishing four gauge columns, A, and any ADDITIONAL null modes.
   Reconstruct the latter from R and the auxiliary equations, checking all
   15 original equations. Use gauge-invariant transverse observables
   (q_4-q_8)/2 and (q_12-q_4-q_8)/2; also record q_4+q_8. Test their rank
   on the new modes, and curvature rank modulo KA. A repeated determinant
   factor alone does not count polarizations or prove diagonalizability.
6. Disclosed literature-based expectation, not construction input: the
   axial massless lattice factor may be proportional to
   -4*(2-z-z^-1)+(2-w-w^-1). Compare only AFTER factorization and report
   equality or disagreement. If equal, derive its small-k limit using the
   SUPPLIED time/spatial steps. State the exceptional k range and finite
   phase/group speeds without calling them a newly selected c. If unequal,
   classify the actual factor; do not retune normalization or discard it.

Known controls before interpreting new roots: saved gauge/accidental-null
identities and scalar recurrence z+z^-1=2*cos(theta) with theta chosen by
cos(theta)=3/5. A shifted mass term must break a reconstructed massless
solution. An off-shell temporal phase z=2 must not be called oscillatory;
its full rank is recorded, not assumed from determinant multiplicity.

## Mechanically different corroboration, before acceptance

At the frozen w only, start from the saved full H, not primary E or R.
Keep all body diagonals. Remove A with its separate curvature ledger,
apply the same declared gauge section directly to the 14-variable action,
and construct the FULL 10-dimensional reduced polynomial matrix. Compute
Smith invariant factors over Q(i)[z] after clearing only Laurent powers.
Record powers of z separately as units on the nonzero-phase domain.
Compare the complete nonzero characteristic factors with the committed
primary only after this independent construction.

Direct full-matrix kernels at every root must reproduce the counts and
the two transverse observable ranks, if present, without importing primary
null vectors. Check a second legitimate gauge chart when z!=1, using the
temporal axis and temporal face diagonals; account for z=1 separately.
This detects spurious gauge-chart roots. Evaluate original H at the roots
at 80/120 digits with residual gates 1e-65 / 1e-105 as a convention check,
not an exact proof. Wrong mass and misclassified accidental null controls
must fail. No root or eigenvector is selected by closeness to a desired speed.

Register and commit both sources before their respective first executions;
commit primary output before independent comparison. Preserve failures
before diagnosis. Post-result literature audit and both route maps accompany
consolidation. No full suite, PDF, old roots or global 600-cell wave matrix.

## Outcome boundaries

A successful result is an exact known-background calibration of genuine
finite-frequency modes and action-based auxiliary elimination. It does not
derive a matter background, a fundamental tick, Lorentz symmetry at every
wavelength, nonlinear stability, G, Planck units or 600-cell gravitons.
The always-null curvature-carrying mode remains an unresolved limitation of
this quadratic orthoscheme control, even if two dispersive tensor modes exist.
