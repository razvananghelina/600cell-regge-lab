# Result: flat Regge passes its Einstein-wave calibration

Date: 2026-09-06.

Update 2026-09-07: the formerly pending axial finite-frequency control is
[now completed and independently corroborated](gravity_flat_regge_finite_frequency_result.md).
The historical next-test wording below is superseded; do not rerun this
geometry/leading-symbol calculation. No physical 600-cell wave result follows.

## Verdict

**DERIVED EXACT / KNOWN PHYSICS CONTROL, mechanically corroborated:** the
complete long-wavelength metric symbol reconstructed from the flat Regge
action equals the linearized Einstein symbol with its fixed normalization.
No scalar wave equation or fitted coefficient was inserted. At nonzero
null momentum, two tensor polarizations survive modulo four coordinate
displacements and carry independent linearized Riemann curvature.

Primary **24/24**, independent **31/31**. These are assertion counts, not
independent physical experiments or full-suite results.

This is an external flat-lattice calibration, not a wave result on the
curved 600-cell. Exact finite-spacing dispersion has not yet been computed.
The background and matter problems are not solved by changing the carrier.

## Complete hypotheses

- Infinite translation-invariant hypercubic lattice, all 24 Freudenthal
  four-simplices in each cube; no periodic identification of time.
- Flat Lorentzian metric (-,+,+,+), time step 1/2 and spatial steps 1;
  a unit-step Euclidean background is a separate convention control.
- Zero Lambda, no matter, and all 15 positive-direction signed squared-edge
  variations retained. There are 50 hinge translation types.
- The repository's continued Regge action and angle convention, including
  its Lorentzian -i prefactor, without post-comparison sign changes.
- Metric perturbations are compared using the first variation of squared
  geodesic length integrated along the background straight edge.
- The Einstein identity is an order-two long-wavelength statement, not an
  exact finite-frequency equivalence or nonlinear convergence proof.

The lattice, signature, time/spatial ratio and action are external control
inputs. Recovering unit physical-coordinate light speed here would not
derive c or a fundamental tick.

## Full operators and the accidental null

The primary constructs exact translation stencils for H, the 15-by-15
action Hessian, K, the 50-by-15 causal-curvature derivative, and Y, the
15-by-4 geometric vertex-displacement map. Gram matrices and barycentric
normal derivatives give exact rational/algebraic coefficients. The checks
establish coefficient by coefficient

```text
H*Y=0, K*Y=0,
H_ij(offset)=H_ji(-offset).
```

At the frozen generic unit phases, both signatures give:

| Object | Exact rank | Null-space interpretation |
|---|---:|---|
| Displacement map Y | 4 | four independent coordinate changes |
| Curvature derivative K | 11 | precisely those four gauge directions |
| Action Hessian H | 10 | gauge plus one additional quadratic null |

The hyperbody-diagonal Hessian row and column vanish identically, yet this
edge has nonzero curvature response. Thus a Hessian null need not be gauge,
and curvature response alone need not identify a propagating wave. No edge
was deleted to obtain these results. The extra null is special to this
quadratic background problem, not a proved nonlinear gauge symmetry.

Every triangle containing the hyperdiagonal is right-angled in the flat
orthoscheme; its first area derivative with respect to that diagonal
vanishes. This supplies the elementary geometric mechanism.

## Complete Einstein-symbol identity

The fixed edge dictionary is

```text
delta q_b=(dX_b^mu*dX_b^nu*h_mu,nu)
          *exp(i*k dot b/2)*sinc(k dot b/2).
```

Contracting the entire H with it gives zero at orders zero and one. At
order two all ten coefficient matrices in the four-momentum quadratic
polynomial agree exactly with

```text
H_metric(h_a,h_b)=-(cell_volume/2)*h_a,mu,nu*G_linear(h_b)^mu,nu.
```

Normalization follows from `sum A*deficit=(1/2) integral R`, not fitting.
The Lorentzian physical covector is `p=(2*k_time,k_x,k_y,k_z)` because
the time step was set to 1/2.

The ten-component leading operator has rank six off shell, rank four at
the tested nonzero null covector and rank zero at zero momentum. At the
null covector its six-dimensional kernel contains four gauge vectors and
two independent plus/cross tensors. The latter have independent Riemann
responses. A mass contamination fails the control. This on-shell test,
not subtraction of convenient lattice counts, establishes the leading
two-polarization result.

## Mechanically different corroboration

The adversary extracts four existing geometry functions without running
an upstream verifier. It constructs a 16-cube patch and every origin-edge
and origin-hinge star, reversing local vertex order. Its angles come from
volume determinants and a complex logarithm; centered edge perturbations
replace the exact normal derivatives.

At 90/130 digits it checks all flat background deficits, every coefficient,
and the gauge/accidental-null distinction. At 130 digits the largest
Hessian discrepancies are `2.36e-44` and `1.69e-44`, below the fixed
`1e-40` allowance. It reads the primary artifact only after construction.

It also contracts the unexpanded sinc dictionary with its numerical H
and takes an even finite difference. At epsilon=1e-12, the full-matrix
Einstein errors are approximately `3.05e-24` and `2.94e-24`, within the
frozen allowance. Its target is computed by contracting the full Riemann
tensor. Wrong action sign and added mass are rejected. No numerical
coefficient is rationalized and no discrepancy was suppressed.

## Known prior art and next question

[Hamber--Williams](https://aeneas.ps.uci.edu/ttmodes_prd.pdf), II.B,
(2.31)--(2.40), provides the hypercubic weak-field correspondence and notes
the diagonal null below (2.39). [Hoehn](https://arxiv.org/pdf/1411.5672),
section 5, supplies the flat gauge-curvature identities; section 8
explicitly does not prove the continuum graviton interpretation for all
of its lattice curvature variables.

The post-result search found a precise next reference:
[Dittrich, arXiv:2105.10808](https://arxiv.org/pdf/2105.10808), IV.B.5,
printed pages 10--11, distinguishes four extra body-diagonal variables,
the hyperdiagonal null and a metric block, with a lattice-projector formula
in (4.8)--(4.9). Its Euclidean conventions must be checked before importing
a Lorentzian finite-dispersion formula. External novelty is not claimed.

The next fixed question is the exact finite-frequency characteristic
structure of this same Lorentzian control at spatial phase `(3+4i)/5`
in x and unit phases in y,z. Temporal phase is a variable. Freeze the
determinant reduction and root classifications before execution. Keep the
all-frequency null separate; its removal is not gauge fixing.

Only after calibration can the method be applied to a justified curved
background with a physical observable dictionary. Neither exists yet for
the proposed 600-cell wave sector. All earlier bounded no-gos remain in
force; no expanding roots are deleted. P-WAVES remains the sole active
route; physical c, G, Planck scales and matter remain OPEN.

## Provenance

| Stage | Commit |
|---|---|
| Prior-art/repository gate | `184e668` |
| Primary protocol | `4f6b961` |
| Registered exact source | `f55b0a5` |
| Primary 24/24 coefficient artifact | `39e4594` |
| Independent protocol | `98b57dd` |
| Registered finite-star source | `39fc0d0` |
| Independent 31/31 artifact | `49f372e` |

```text
primary SHA-256: b8f9e42e581c69a1b2fc99c9a65e7960ab543670af689ec084e8fc3285744d2d
independent SHA-256: 08e8b380e4d502fe4d81fb30264c6e135dd5db84927410bcad0d537d0ec146c0
```

Both `verify_gravity_flat_regge_wave_control.py` and its `_adversarial.py`
are registered. No full suite, PDF, curved-background census or background
process. The objective of real local physics on the proposed carrier is
not completed by this known control.

Affected governance checks pass: theory map `17/17`, documentation layout
`7/7`. The actual registry-only coverage prefix passes with `269` unique
registrations, not a `269/269` suite run. Both authoritative maps and the
Mermaid source include `CTRL-FLAT-REGGE`; the rendered PDF/SVG is unchanged.
