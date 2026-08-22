# Refinement-alignment correction: the original 600-cell link is missing

Date: 2026-08-22

Status: written after accepting the `K0 -> K1` tangential prolongation and
before constructing or evaluating the missing first link.

## The mismatch

The exact coarse constraint-quotient no-go concerns the original regular
600-cell boundary

```text
K_minus = K_600,  f=(120,720,1200,600).
```

The accepted nested displacement result concerns only

```text
K0 = P(sd K_600),
K1 = P(Esd_2(sd K_600)).
```

It proves an injective `7920`-dimensional tangential configuration map from
`K0` to `K1`.  It does not identify any direction of the original
`360`-dimensional tangential vertex carrier inside `K0`.  Therefore it cannot
yet support a claim that pseudo-constraint directions of the accepted coarse
Legendre map have been followed under refinement.

This is a framing omission in the active route, not a failure of the accepted
`K0 -> K1` theorem.  The latter remains a valid two-level configuration
result with its declared scope.

## Canonical candidate for the missing link

The vertices of `sd K_600` are the nonempty faces `F` of `K_600`.  With
original unit vertices `x_i in R^4`, radial projection fixes

```text
y_F = P(sum_(i in F) x_i).
```

For original tangents `u_i`, differentiation gives

```text
U_F = (I-y_F y_F^T) sum_(i in F) u_i
      / ||sum_(i in F) x_i||.
```

The sum and mean definitions have the same derivative after normalization.
Every singleton face `{i}` is retained, with `y_{i}=x_i` and `U_{i}=u_i`.
Thus restriction to singleton faces is an exact left inverse if the face map
is well defined.

No parent flag, vertex ordering, temporal staircase, Regge coefficient,
singular value or desired physics mode enters this formula.

## Known framework and existing controls

- Barycentric subdivision is canonical at the level of the face poset.  The
  accepted face-poset verifier already certifies the 600-cell face counts and
  containment relations.
- Radial projection of barycentric chambers of a regular spherical Coxeter
  complex is standard geometric structure, not a new physical principle.
- The need for embedding maps between discretizations before claiming
  cylindrical consistency is standard in Dittrich,
  [arXiv:1205.6127](https://arxiv.org/abs/1205.6127).
- The accepted `K0 -> K1` derivative and its complete fine-edge response are
  frozen in
  `gravity_600cell_nested_vertex_displacement_result.md`.

These facts motivate the construction.  They do not replace a complete
certificate of the source-to-`K0` link or its composition with `K0 -> K1`.

## Framing attack and strict scope

Even if the complete chain passes, it transports only spatial tangential
configuration fields.  The carrier dimension grows

```text
360 -> 7920 -> 59040.
```

An injection does not identify the new fine-only directions with old ones,
does not define an inverse momentum lift and does not transport a
normal/lapse generator.  It is the correct nesting structure for a finite
element-like configuration family, but not a physical quotient.

The complete chain also does not solve the background-matching problem.  At
unit physical volume radius, the existing homogeneous static constraints
select different finite-level total masses.  Requiring exact equality of
radius, mass and discrete stationarity at both levels may be inconsistent;
that normalization question must be audited separately after the geometric
chain is complete.

## Required correction gate

Before any matched-seed or Hessian calculation:

1. reconstruct the `2640` nonempty source faces both from the full face poset
   and by merging all complete flags;
2. certify nonzero face-sum denominators, flag-parent independence, tangency
   and both determinant classes of `O(4)` covariance;
3. certify the exact singleton-face left inverse and structural rank `360`;
4. compare the analytic derivative with direct centered differentiation of
   the nonlinear projected face map;
5. compose it with an independent reconstruction of the accepted normalized
   midpoint map `K0 -> K1`;
6. certify that restriction from `K1` to the original singleton chain is the
   identity and that the nonlinear two-link finite difference agrees;
7. detect a corrupted face weight and an omitted singleton.

Failure closes the claim that the present refinement family can track even
the spatial tangential part of the original coarse carrier.  Success supplies
only the missing geometric infrastructure and returns the active route to the
separate on-shell normalization question.

External novelty is **OPEN** and immaterial here.  The construction principles
are known; only the exact project-specific certificate is being tested.
