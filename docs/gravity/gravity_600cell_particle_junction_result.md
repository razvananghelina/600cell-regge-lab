# Result: an interior free-fall test cannot be imported onto a vertex

Date: 2026-09-06.

## Verdict

**DERIVED CONDITIONAL, independently corroborated:** regular interior
particle stationarity and the one-sided vertex crossing test are different.
The tempting inference "an off-center comoving path bends, therefore our
vertex dust is ruled out and central dust is selected" is not established.

On the four already stored physical two-slab examples, every noncentral
interior comoving probe fails stationarity. Two vertex paths fail the
cell-confined proper-time test; two pass, including branch B at v=3/2.
Passing this restricted test does not make branch B an Einstein--dust
cosmology. Its independently proved closed-dust correspondence no-go is
unchanged.

Primary **61/61**; mechanically different corroboration **26/26**. These
are assertion counts, not 87 independent physical experiments. Neither
verifier solves a new Regge root or integrates a new history.

## Complete hypotheses

Two successive homogeneous regular tetrahedral Minkowski frusta have
positive spatial edge lengths L0,L1,L2 and positive normal durations T0,T1.
Their common spacelike tetrahedron is glued by its identity isometry with
consistent future normal. A simultaneous cell relabeling is harmless.
The geometry is held fixed. A test mass m>0 follows two future timelike
segments between fixed endpoints, with its crossing point y on the common
tetrahedron varied. Both segments remain in their corresponding cells.

For an interior point there is an open neighborhood of allowed y. At a
vertex there are separate one-sided cones in the incident tetrahedra;
there is no assumed smooth common tangent chart through the curvature
skeleton. The result is not a theorem about all paths crossing other
cells, singular self-force, smoothing, or a fully coupled particle/Regge
action with independent particle coordinates.

The numerical examples inherit the unchanged zero-Lambda vertex-dust
action and accepted two-slab root artifact. They are not new solutions of
the enlarged matter variational problem.

## Interior theorem and its nonstatic exception

Use a unit-edge tetrahedron centered at zero and a fixed comoving vector u.
Define

```text
delta0=L1-L0, delta1=L2-L1,
w0=delta0/T0, w1=delta1/T1,
X0=L0*u, X1=L1*u, X2=L2*u.

S(y)=-m*[sqrt(T0^2-|y-X0|^2)+sqrt(T1^2-|X2-y|^2)].
```

At y=X1 its gradient is

```text
grad S = m*u*[F(w0)-F(w1)],
F(w)=w/sqrt(1-|u|^2*w^2),
F'(w)=(1-|u|^2*w^2)^(-3/2)>0.
```

Thus, at a strictly interior comoving point in the timelike domain,
stationarity holds exactly when **u=0 or w0=w1**. The second alternative
includes moving, nonstatic geometries. A statement that every noncentral
path fails would be false without the unequal-velocity hypothesis.

For one segment, with spatial displacement z and proper duration s, the
Hessian is

```text
m*[I/s + z*z^T/s^3].
```

It is positive definite. The action for both segments is strictly convex
on the intersection of their timelike balls. A nonzero interior gradient
therefore supplies an admissible direction increasing proper time.

The independent route does not differentiate S. It unfolds the two cells
and constructs

```text
y_straight=(T1*X0+T0*X2)/(T0+T1).
```

The straight path attains the Minkowski reverse-triangle bound. It passes
through X1 under precisely the same condition. Even if y_straight is
outside the tetrahedron, a sufficiently small step toward it from a
strictly interior X1 stays inside and improves the proper time.

## Vertex theorem: the full cone, not a sampled direction

Let u=v_a be a unit-tetrahedron vertex. Then |v_a|^2=3/8 and an arbitrary
crossing displacement into that tetrahedron is

```text
d=sum_(b!=a) alpha_b*(v_b-v_a),
alpha_b>=0, sum alpha_b<=L1,
v_a dot d=-(1/2)*sum alpha_b.
```

Let tau0,tau1 be the original vertex proper durations and
q_i=delta_i/tau_i. The derivative of S along each cone generator is

```text
(m/2)*(q1-q0).
```

Consequently, over this tetrahedron's admissible crossing points:

- **q1>=q0:** the vertex is the unique action minimum, hence the proper-
  time maximum in this restricted path class;
- **q1<q0:** sufficiently small inward displacements increase proper time,
  so the vertex fails even this necessary local test.

Equal q also gives a strict minimum away from d=0 by the positive Hessian.
Because q(w) is strictly increasing, the criterion is equivalently
w1>=w0. Every incident regular tetrahedron has the same cone calculation;
no count of sampled directions is used as a substitute for this proof.

The derivative-free corroboration instead expands the Minkowski intervals:

```text
s0(d)^2=tau0^2-2*delta0*(v_a dot d)-|d|^2,
s1(d)^2=tau1^2+2*delta1*(v_a dot d)-|d|^2.
```

The exact square-root tangent bound gives, for every admissible d,

```text
s0(d)+s1(d)-tau0-tau1
 <= (q1-q0)*(v_a dot d)
    -(1/(2*tau0)+1/(2*tau1))*|d|^2.
```

For q1>=q0 the right-hand side is strictly negative away from the vertex.
This is a whole-domain bound for the stated cell-confined class, not a
finite-difference inference. It does not establish the same bound for
arbitrary paths passing through additional cells.

## Existing examples, with no repeated branch search

All four positive-height physical second roots in the immutable composition
artifact were tested. The third stored incoming state has no such root.

| Incoming state | First slope q0 | Second slope q1 | Interior probe u=v_a/2 | Vertex, restricted class |
|---|---:|---:|---|---|
| v=1.5, lower second root A | 9.6180 | 0.0213 | not stationary | fails |
| v=1.5, upper second root B | 9.6180 | 31.2792 | not stationary | passes |
| v=3.0, lower second root | 1.5476 | 1.2109 | not stationary | fails |
| v=3.0, upper second root | 1.5476 | 18.9309 | not stationary | passes |

The interior probe is a test particle at a different location, not a
repositioning of the source while pretending to keep its action unchanged.
The q symbols here label consecutive actual slabs; they are not the
incoming parameter v or Liu--Williams' particle-position parameter v.

Primary checks used 80/120 digits; independent durations used 90/140.
The independent implementation reconstructs normal times from stored
lengths and proper struts, uses a different tetrahedron embedding, and
compares perturbed path lengths directly. It checks containment and
timelikeness before drawing a conclusion. Exact rational Lorentz boosts,
consistent metric-sign reversal, spatial relabeling, and full time
reversal do not alter the relevant decisions. Stored decimals are not
silently promoted to newly enclosed Regge roots.

## Prior art, and what is not claimed

[Liu--Williams](https://arxiv.org/pdf/1502.03000), IV.B, printed page 16,
motivates the distinction between cellwise straight and globally geodesic
comoving paths. Our calculation checks the regular interior case and
isolates the nonsmooth vertex question; it does not refute their complete
lattice-universe analysis.

The post-result search used "singular vertex", "proper-time maximizing"
and "Lorentzian gluing". The
[Kunzinger--Saemann Lorentzian length-space framework](https://arxiv.org/abs/1711.08990)
is relevant to formulating nonsmooth causal geometry. We have not checked
its hypotheses for this entire Regge star and import no global geodesic
theorem from it. Search absence proves no novelty.

| Claim | Status |
|---|---|
| Regular comoving stationarity iff center or equal w | DERIVED, stated interior domain |
| Exact all-cone criterion for cell-confined vertex crossings | DERIVED CONDITIONAL |
| Four old examples agree under distinct calculations | DERIVED COMPUTATIONAL CONTROL |
| Interior mismatch alone rules out vertex source paths | DERIVED NEGATIVE: invalid inference |
| Centers are uniquely selected among all source prescriptions | OPEN |
| Branch B solves the full singular particle equations | OPEN |
| The lower examples pass every free-particle crossing test | DERIVED NEGATIVE |
| Branch B's closed-FLRW correspondence no-go is repaired | NO |
| New local gravitational waves, c, G or particle physics | not obtained |

## Consequence for the next physics calculation

Do not switch to central dust because its scale bound is attractive or
because an interior probe failed. A defensible matter replacement still
needs an explicit variational or controlled continuum argument. A complete
singular-star calculation is possible future work, not something certified
by the present two-cell theorem.

The independent known-answer **flat-background tensor-wave control** is
the next active P-WAVES task. It can address physical observables without
waiting for a homogeneous source-selection theorem. The old branch-B raw
unit-circle census stays paused. No new homogeneous branch census is
authorized by this result.

## Provenance and reproduction

| Stage | Commit |
|---|---|
| Repository and primary-literature gate | `c043bf3` |
| Primary protocol | `41665ba` |
| Registered primary source | `543634a` |
| Primary 61/61 artifact | `97bf75f` |
| Independent protocol | `9d8bbe9` |
| Registered independent source | `4abe66d` |
| Independent 26/26 artifact | `7a7fe40` |

Artifact SHA-256:

```text
primary: 7ef935fb70a0014b75d63b955b7a5e3554a2fea4b59e1d1515186a7a4e94bc63
independent: 22d93e33bb889b56787d276b0921ecaee8b704e8f05de7033883252408706d47
inherited composition: d4e36141863bd2ae515b96eeeff4f50eb087016cca8cfb6f4b1e3355d6fba447
```

Run with `/home/razvan/science/.venv/bin/python`:

```text
reproducible/verify_gravity_600cell_particle_junction.py
reproducible/verify_gravity_600cell_particle_junction_adversarial.py
```

Both are registered. No full suite, PDF, new root solve or background job.
The objective of real local physics remains open.

The affected theory-map guard passes `17/17`, documentation layout `7/7`,
and the actual registry-only coverage prefix passes with `267` unique
registrations. This is not a claim of `267/267` suite execution. Both
authoritative maps and the Mermaid source are updated in this result's
consolidation; the rendered PDF/SVG remains the explicitly stale snapshot.
