# Intrinsic refinement preserves weak constraints, not fine stationarity

Date: 2026-09-07.

## Result and physical meaning

**DERIVED EXACT, conditional:** for an intrinsic barycentric subdivision
with the same piecewise-flat metric and parent-constant density, the P1 mass
and endpoint-half Regge curvature functionals restrict exactly to the old
level. Thus every OLD P1 test of an old zero constraint remains zero.
Nevertheless the NEW nodal constraint equations are not all satisfied for
positive mass. These are compatible statements, not a numerical disagreement.

Primary exact matrices: **17/17**. Mechanically different integration and
all-edge geometric corroboration: **31/31**. Both first executions passed.
No new 600-cell root, full refined lattice, Hessian or spectrum was computed.

This supplies a usable same-measure, weak initial-state dictionary. It does
not supply an on-shell fine background, temporal evolution, particle motion,
an internal clock, effective action or physical gravitational waves. The
mechanism is known finite-element/Regge geometry, not a new physical law.

## Complete theorem hypotheses

K is a finite closed nondegenerate Euclidean piecewise-flat tetrahedral
3-manifold. Refine each tetrahedron into its 24 intrinsic barycentric
children, retaining exactly its old metric and gluing. Do not project new
vertices to a sphere and do not relax edge lengths. The corrected K0 seed
is an application; this subdivision is not the historical projected
edgewise K1. No congruence of parent tetrahedra is required.

Specify a nonnegative density rho_t constant on each parent tetrahedron,
with total positive mass M. Preserve that field under subdivision. Define
masses on each level by exact P1 hat integrals, m_v=integral rho*lambda_v dV.
The density is supplied data: coarse nodal moments alone need not specify
it uniquely. Refining these moments is not literal splitting of fundamental
point particles and is not a time-dependent matter transport law.

Use the time-symmetric spatial initial operator

    K_v = (1/2) sum_(edges e incident on v) l_e epsilon_e,
    C_v = K_v - 8*pi*m_v.

Its static-seed normalization is inherited. We do not claim to have
evaluated a complete refined Lorentzian action or new particle equations.
Let P take old continuous P1 test functions to their values at new vertices:
P_(barycenter(sigma),v)=1/|sigma| if v belongs to sigma, zero otherwise.

Then, as exact identities of linear functionals,

    P^T m_fine = m_coarse,
    P^T K_fine = K_coarse,
    P^T C_fine = C_coarse.

P is a test-function inclusion. Its transpose is not a canonical momentum
lift, inverse geometric map or an independently selected physical quotient.

## Proof: what subdivision preserves

An old hat function is affine on each parent and is exactly its fine nodal
interpolant. Integrating that equality against the unchanged density proves
the mass identity. It holds parent by parent and therefore survives arbitrary
allowed gluing and unequal parent densities and volumes.

Intrinsic subdivision creates no curvature away from the old hinges. An
old edge of length l and deficit epsilon becomes two half-edges with the
same deficit. On that edge the integral of a P1 test against epsilon*ds is
its endpoint average times l*epsilon. The three fine hat integrals at the
old endpoints and new midpoint have weights

    l*epsilon * (1/4, 1/2, 1/4).

An old affine test takes its endpoint average at the midpoint. Thus its
fine hinge integral equals its old integral. Summing proves the curvature
identity, including signed deficits. Subtract the mass identity for C.

This is the restriction of the known hinge-supported curvature measure,
not a claim that curvature is a smooth constant inside a flat tetrahedron.

## Why this is not a fine solution

New barycentric rank means the dimension of the parent face whose center
is inserted, NOT the rank labels in the earlier K0 construction.

Each child has one vertex of each rank and one twenty-fourth of its parent
volume. Consequently the mass assigned to each of the four ranks is M/4.
Only old vertices and old-edge midpoints receive curvature. If the old
global constraint K_total=8*pi*M holds, the exact rank totals are:

| New vertex class | Mass / M | K / (8*pi*M) | C / (8*pi*M) |
|---|---:|---:|---:|
| Retained old vertices | 1/4 | 1/2 | +1/4 |
| Old-edge midpoints | 1/4 | 1/2 | +1/4 |
| Old-face centers | 1/4 | 0 | -1/4 |
| Old-tetrahedron centers | 1/4 | 0 | -1/4 |

In particular, a center of a positive-mass tetrahedron has K=0 and m>0.
Its new hat detects a nonzero residual. That hat is not an old P1 test.
The global residual still sums to zero; if the old equations hold locally,
ALL coarse P1 tests vanish, not just the total.

**BOUNDED NEGATIVE:** exact same-metric intrinsic prolongation with this
positive density does not yield a full fine solution of the declared
spatial operator. Reopening requires changing a hypothesis: allowing fine
metric relaxation, an independently justified effective action or matter
prescription, or a stated weak solution/convergence criterion. It is NOT a
no-go for refinement, dust or 600-cell dynamics. Dropping the new equations
without justification would not repair the bare fine theory.

For the accepted corrected seed the result applies to its underlying
mathematical carrier without using rounded root values. Old constraints
hold numerically, so their fine coarse-projected residuals inherit the
same numerical limitation; an exact old root was not proved by that solve.

## Verification and hostile controls

The primary constructs the complete closed boundary of a 4-simplex and
its 30 barycentric nodes. It proves matrix identities for arbitrary parent
mass and hinge coefficients, not just a homogeneous vector. The local
proof above, rather than a finite control alone, supplies the generalization
to K0. All 24 reference determinant volume ratios equal 1/24 exactly.
The regular closed control has exact old balance, a nonzero fine residual
and exactly zero coarse projection. Unequal source weights and signed
hinges also obey the off-shell restriction identity.

The independent route imports neither primary functions nor its decisive
matrices. It integrates tetrahedral and interval hat polynomials and counts
face chains by factorials. It also reconstructs all 50 edge stars of 24
children of a skew rational tetrahedron, at 80/120 digits and with reflected
orientation. Angle sums recover the parent angle on all 12 old half-edges,
pi on 24 parent-face edges and 2*pi on 14 parent-interior edges. The largest
error is 8.5e-81 at 80 digits and 1.6e-120 at 120 digits. The geometric
partition argument proves zero deficits; tiny numerical residuals alone do
not constitute an exact proof. Gluing two sides of an old face gives 2*pi.

A total-preserving mass corruption fails the full affine dictionary;
an omitted half-edge factor fails the curvature identity; a corrupted
dihedral fails the frozen star tolerance. Reflection passes.

An additional adversarial control was disclosed in the independent source
before its first execution: remove 1/1000 parent mass from its center and
add 1/4000 at each of its four original vertices. Positivity and every old
affine moment survive, but the new center hat integral is wrong. Therefore
weak consistency ALONE does not select the fine mass prescription. Exact
quadrature of the supplied density does select it within the declared
class; the corrupted prescription is outside that class.

## Connection to self-reference, without changing the claim

The operational philosophical question is whether descriptions at different
resolutions agree on their shared physical data. Here we can answer one
small part exactly: they agree on the declared coarse constraint tests.
That does not select a unique law, nor make the same geometry an exact fine
solution. The affine-invisible control explicitly prevents that inference.

The productive next question is whether fine variables can be eliminated
using THEIR equations with prescribed coarse data, producing a consistent
effective dynamics. Such a construction must specify its coarse-data map,
matter measure and physical observable before solving. It must allow new
effective terms rather than fit the old action back to a preferred form.
No unique 600-cell, Fibonacci seed, A1=5 or absolute tick follows here.

## Prior art and status ledger

[Christiansen](https://arxiv.org/pdf/1307.3376), section 4.1, equations
(35)--(36), provides the hinge-measure formulation used above.
[Bahr--Dittrich](https://arxiv.org/pdf/0907.4323), section 4.1, equations
(4.1)--(4.5), gives the refined-boundary construction of an improved action.
That construction solves fine equations; it does not simply reuse a flat
subdivision as an on-shell fine state. Post-result searches with intrinsic
subdivision, P1 restriction, Galerkin and curvature-measure terminology do
not establish external novelty. This is a known-mechanism method control.

| Statement | Status |
|---|---|
| Exact mass and curvature-functional restriction under stated hypotheses | DERIVED EXACT |
| Same-metric positive-mass fine stationarity | DERIVED BOUNDED NEGATIVE |
| Choosing intrinsic subdivision and P1 source convention as physical | STRUCTURAL |
| Weak consistency selects the unique fine prescription | Refuted outside the full prescribed-measure quadrature hypotheses |
| New fine metric, effective action and matched evolving states | OPEN |
| Physical clock, freely moving matter, wave polarizations and constants | OPEN |
| External novelty or proof of the self-referential universe | OPEN, not established |

## Reproducibility and commit ordering

| Stage | Commit | Result |
|---|---|---|
| Complete prospective protocol and literature/map gates | `9be4736` | Before execution |
| Registered primary source | `8108d06` | Before execution |
| Primary artifact | `90b2853` | 17/17 |
| Registered independent source and disclosed extra adversarial control | `b007c37` | Before execution |
| Independent artifact | `3ef39e1` | 31/31 |

Registered sources are `verify_gravity_intrinsic_refinement_weak_constraint.py`
and `verify_gravity_intrinsic_refinement_weak_constraint_adversarial.py` in
`reproducible/`. Artifact SHA-256 values:

    primary:     71c64583afa3eadc09094575d0131963cad37e6030821f97e45da9f8aaf94441
    independent: 420c936afabab30e6d0c97215dd2b8b75b9b35a42509facb12952be8e78e1d87

No full suite, PDF build or old scientific rerun was performed. The
philosophical review prompted a new bounded dictionary audit; it did not
silently restart the rejected old histories. P-WAVES remains the only active
route, and real local dynamics remains the goal rather than this control.

Targeted consolidation checks pass: theory map `17/17` (42 routes, 46 hard
dependencies, one active gate), documentation layout `7/7`, and the actual
`run_all.py` coverage-guard prefix reports `281` unique registered verifiers.
Only that prefix was executed, stopping before DEFAULT_TIMEOUT and the
scientific runner. This is not a 281-test suite result. The new scientific
results remain the independently obtained `17/17` and `31/31` above.
