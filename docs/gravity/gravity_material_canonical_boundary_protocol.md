# Joint gravity-current boundary problem: prospective reduction protocol

Date: 2026-09-07. Starting state `f6cd443`.

## Repository and literature gate

The finite RT0 matter carrier has been accepted at 121/121 and 112/112.
Its 85 internal current variables and 23 outgoing redistributions are not
yet canonical boundary data. The existing geometric Legendre and Schur
machinery is retained, not rediscovered. Both maps and a wider search for
mass potential, current Schur complement, reflection current and symmetric
criticality find no completed coupled matter boundary construction.

**KNOWN:** [Brown](https://arxiv.org/pdf/gr-qc/9304026), (3.5), (3.7),
(3.10), (3.13) and section 3's boundary-value discussion, identifies number
density and velocity potential as a canonical pair. Exchanging coordinate
and momentum changes the boundary term/sign; it is not a new physical law.
[Dittrich--Hohn](https://arxiv.org/pdf/1108.1974), (2.1)--(2.5), gives
action additivity, elimination of bulk variables, pre/post momenta and
junction matching. Symmetric criticality has known conditions, discussed
by [Fels--Torre](https://arxiv.org/pdf/gr-qc/0108033). Here only the elementary
finite-group averaging argument for a differentiable finite action on an
invariant affine constraint space is used; no unrestricted continuum
symmetry-reduction theorem is imported. A direct Palais PDF fetch did not
return readable paper contents, so no detailed passage from it is cited.

**CONTROL:** frozen current incidence/bases and the accepted fine static
interior seed. Do not rerun their verifiers or earlier flat motion controls.
**OPEN:** the oriented global matter lift, boundary canonical variables,
and regular local elimination of the new current coefficients. No novelty
or physical wave claim is preregistered.

## Complete hypotheses

1. Use the existing rank-labelled K0 chambers and their intrinsic spatial
   barycentric subdivision, both previously fixed opposite product orders.
   There are 14400 old chambers with 24 children each. The accepted abstract
   spatial H4 action permutes chambers and preserves rank/type lengths.
   No ambient Euclidean reflection representation of a curved metric is
   required or assumed.
2. On each chamber product use the frozen 96-cell RT0 conserved-current
   carrier. The 72 lateral facet fluxes vanish in the FULL H4-invariant
   reflection sector. Verify that this follows from the current's
   transformation, rather than introducing impermeable walls silently.
   All local internal facets and all 48 temporal facets remain allowed.
3. Physical current is a vector density. Relative to a chosen orientation
   its associated ordinary 3-form picks up the orientation character under
   a reflection. Use chamber orientation signs and face ordering signs to
   assemble it. Treating it as an invariant untwisted ordinary 3-form is a
   deliberately rejected comparator. Closed currents with total mass M>0
   are retained; do not impose global exactness and erase the mass class.
4. The supplied parent masses are M/14400. Store current coefficients
   multiplied by 14400, so the 24 boundary child-type masses sum to M.
   The matter action is degree one in positive density, hence the global
   action is the single-chamber expression evaluated at these scaled
   fluxes. Verify the normalization, including the old P1 type weights.
5. Matter law is the accepted potential/irrotational dust action with the
   fixed 8*pi normalization. No advected labels or general vortical dust
   claim. Fixed total M means one mass constraint and a conjugate constant
   potential shift quotient, not 24 independent total masses.
6. The regularity theorem concerns a STATIC reference product
   `G_c=diag(h_c,-tau^2)`, arbitrary positive definite compatible spatial
   child metrics h_c, common tau>0, and strictly positive child-constant
   density. The initial seed is the saved fine spatial metric, not a new
   conformal root. Nearby q variations include all 165 edge-square types;
   future-timelike current and nondegenerate metric domains remain open
   restrictions, not conditions a Newton solver may ignore.

## Exact objects and predicted outcomes to falsify

### A. Global reflection lift

For a wall reflection fixing a facet, normal vector-density flux reverses.
An invariant field therefore has zero wall flux. With that condition the
copied local currents are distributionally conserved globally. Orientation
signs alternate between adjacent rank-coloured chambers; this is consistent
with the orientability of the existing S3 triangulation. Coxeter word parity
is a character since every defining relation is even. Do NOT replace this
abstract gluing by a product of flat developing reflections: curvature
holonomy need not vanish. Verify the four wall trace constraints and the
bad untwisted-form comparator explicitly.

At an invariant point, a finite-group invariant differentiable action has
`dS(v)=dS(average_g g*v)`. Thus solving ALL invariant equations gives full
stationarity for that invariant boundary problem. This requires the full
fixed tangent space, not a handpicked subset or arbitrary partition ansatz.
It says nothing about perturbation spectra, stability or generic histories.

### B. Boundary and internal current coordinates

Use the saved cell/facet incidence without rerunning its construction.
Write boundary mass deviations as `m_-=M/24+P*b`, `m_+=M/24+P*c`,
where P is the 24-by-23 matrix with the first 23 rows identity and final
row minus ones. Order matching bottom/top facets by their spatial child.
Construct an exact lift satisfying conservation and lateral zero:

```text
F = F0 + L_minus*b + L_plus*c + Z*z.
```

Z is the accepted 300-by-85 internal kernel. Derive the boundary lifts
without fitting. Changing a lift by Z times any matrix is a coordinate
change, not a different matter law. Verify every trace and closure.

Expected fixed-M dimension: 131=85+23+23. With only incoming mass fixed,
108=85+23 remain. These are finite coefficients, not physical mode counts.

### C. Static current regularity and the boundary kinetic form

At rest, the local matter Hessian, divided by 8*pi, is

```text
delta^2 S_c/(8*pi) = V_c/(rho_c*tau) * delta j_space^T h_c delta j_space.
```

It is positive and vanishes iff the spatial current variation vanishes.
Compute the exact rational map T from all 131 coefficients to the 288
spatial current components. Predicted ranks: rank(T)=108;
rank(T*internal inclusion)=85; rank(T*incoming-fixed inclusion)=108.
No singular-value threshold is allowed. Identify the full 23-dimensional
kernel explicitly as equal bottom/top density changes, one per spatial
child, with fixed total. Reject a proposed extra null with zero incoming
mass if the exact incidence contradicts it.

If confirmed, the internal 85-by-85 matter Hessian is positive definite
for EVERY static metric/density covered by the hypotheses. The finite
implicit function theorem then gives locally unique stationary internal
current z(q,b,c). This eliminates currents by their equations; it is not
setting them to zero off the static sector.

After eliminating z, the 46-by-46 boundary quadratic form should have
kernel b=c and block form `[K,-K;-K,K]` with K positive definite. Its mixed
block is therefore invertible: matter itself has a regular local Legendre
pair near rest on a prescribed geometry. This is NOT a theorem that the
COUPLED geometric Legendre block is regular.

### D. The actual coupled successor equations

Set `W(q,b,c)=S_Regge(q)+S_m(q,F(z(q,b,c),b,c))`. Its boundary pre/post
momenta are `p_pre=-W_old`, `p_post=W_new`, including the mass variables.
These are minus the corresponding Brown potential in the mass-coordinate
convention, with the fixed normalization. At an interface both mass and
its conjugate must match; mass conservation alone is insufficient.

Keep the 50 old and 50 new geometric boundary types and 65 internal types.
The unreduced coefficient inventory is 165+131=296, with 150 internal
variables (65 geometry plus 85 current) and 73 boundary coordinates per
slice (50 geometry plus 23 independent masses). Given incoming canonical
data, the full successor is therefore a 223-variable / 223-equation
problem. Eliminating only the 85 current variables leaves 138, not an
arbitrary truncation. These are inventories, NOT proved physical DOFs or
proof that the joint equations have a positive-height solution.

No mixed geometry/current Schur term may be dropped. The static action's
nonzero geometric seam remains; material regularity alone does not repair it.

## Independent audit and execution discipline

Primary: exact boundary lifts by rational incidence elimination and the
full transverse-current matrix rank/kernel. Independent: do not import
that matrix or its RREF. Use normal-flux matching for a purely temporal
current to connect cells; nonzero temporal normals should give exactly
24 four-cell components, each meeting one bottom and one top child facet.
This determines the kernel and its traces without the primary rank test.
Reconstruct boundary lifts through dual-tree flows and compare them modulo
the saved internal kernel. Check the boundary sign convention independently
by varying the sum of two abstract action blocks.

Commit protocol and registered sources before execution. Preserve failures
and artifacts before interpretation. No full suite, PDF, external push,
old scientific rerun, new static refinement or unrelated root census.
If the reduction passes, the next computation must use this explicit
coupled system, not another preliminary finite-current control.
