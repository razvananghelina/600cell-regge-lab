# Independent frozen-endpoint certificate audit

Date: 2026-09-09. Bind AFTER first primary preservation `1f6f3ae`.
Primary preregistration was `1c6359a`, first run 24/24, 5.226 seconds.
This protocol has no additional target geometry or optimizer.

Bindings:

- Primary artifact SHA256:
  `d7ed98e91a63cbabf24449ff58c9d112acadba71b73bf515252be795bf0e4691`.
- Primary source SHA256:
  `4e34c3e10c41dfaf963f6b0e83884f651e8d682228e62ea47c6da3acbcfd9571`.
- Primary protocol SHA256:
  `1eb554ace2b419de10d1699d13699d58b95496dab70e0ab4663e33475572672b`.

Retain every physical hypothesis and limitation of the
[primary protocol](gravity_material_dual_bound_protocol.md). In particular,
the two geometries are not coupled solutions, a small objective gap is not
a current-error estimate, and it does not certify absence of zero cells.

## Mechanically different decisive steps

Do not import the primary verifier, its reference-cell routine or the
nonlinear engine. Rebuild the 165 variable labels and saved-state mapping
from their declared combinatorial definitions. Reconstruct constant RT0
currents by integrating the contraction of the four-volume form on four
oriented facets: normal covectors are signed 3x3 minors divided by 3!, and
their 4x4 system determines the vector. Check the fifth facet, incoming
and wall variations, and every annihilator equation exactly. This is not
the primary omitted-vertex reconstruction formula.

Determine all ten symmetric metric entries from the ten edge equations
`delta_x^T G delta_x = signed_squared_length`, rather than conjugating a
vertex Gram matrix by E^-1. Reuse only frozen decimal data, interpreted
exactly as in the primary protocol. Use 140-digit outward intervals.

For each committed covector p, check `G+p p^T` by interval LDL elimination.
The spatial 3x3 block is positive definite. For a Lorentzian G with this
block, `G+p p^T` is positive definite iff `-p^T G^-1 p>1`:
the matrix determinant lemma gives det(G+p p^T)=det(G)*(1+p^T G^-1 p),
and its spatial principal block is positive definite. A positive pairing
with the independently reconstructed future current fixes the cone sign.
This route evaluates NO inverse metric, RREF projection or lambda formula.
Its role is to validate the certificate, not to reproduce its construction.

Compute the primal norm sum with the rebuilt metric, the exact rational
dual sum, and their objective gap. Require the sharper independent primal,
gap and relative-gap enclosures to lie within the committed primary
enclosures, and every reconstructed rational current to match. Preserve
all resulting bounds, not only Boolean conclusions.

## Controls and limits

Before targets: flat rest norm, exact zero-gap semidefinite certificate;
reversed covector fails sign; undernorm covector fails PSD; a steep but
nonannihilating covector is invalid. A rational nonorthogonal coordinate
change must preserve the pairing and PSD result. Verify facet integration
against a known constant vector on an exact simplex. On each target,
negating all p must fail the orientation gate, and adding one rational
unit to the first coordinate exposed by a nonzero variation must fail
an exact annihilator equation. These are adversarial certificate changes,
not physical perturbations or new states.

No tolerance-based replacement of exact zero, no new cutoff, no adjustment
of primal states, no physical acceptance if the audit passes. If a check
fails, preserve the first failure and leave the bound OPEN until resolved.
Commit this binding and registered source before execution; then preserve
the first artifact before consolidation. Existing first artifacts must
never be overwritten on a rerun.
