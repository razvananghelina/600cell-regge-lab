# Independent protocol: finite-star complex-angle reconstruction

Date: 2026-09-06. Primary artifact: `39e4594` (24/24), not yet accepted.

## Mechanically distinct decisive path

Do not import the primary verifier or its barycentric normal derivatives.
Use the established volume/complex-log angle functions from
`verify_gravity_600cell_dust_full_anisotropic_legendre_rank.py`, SHA-256
`834b97c85e386def853b6308e65e831c52d62d7cbcc4b23118602120d6c676e5`.
Extract only `log_minus`, `signed_volume_square`, `angle_record`, and
`area_data`, without executing any upstream verifier.

Construct an explicit finite patch of 16 coordinate cubes with lower
corners in {-1,0}^4, each containing all 24 staircase simplices. Reverse
the local vertex order relative to the primary chain implementation.
Collect all stars of positive edges based at the origin and all hinge
stars whose minimal vertex is the origin. This is a different assembly
from summing translation classes in one cube.

Keep the frozen Euclidean and Lorentzian embeddings. Compute angles from
volumes and the complex logarithm. Check the complete sums of background
angles, including their real branch constants, before linearization.
Differentiate by centered multiplicative perturbations of each signed
squared edge, dividing out its base value to recover a plain squared-
length derivative. Area gradients are similarly converted from logarithmic
to plain variables. Reconstruct every Hessian and causal-curvature stencil
coefficient independently.

Run at (decimal digits, differentiation step, coefficient tolerance)
`(90,1e-18,1e-32)` and `(130,1e-22,1e-40)`.
These thresholds are fixed before this run. Record the maximum errors,
the reconstructed signature and every nonzero or zero comparison. A
disagreement is OPEN and must be preserved before diagnosis.

## Full normalization and convention controls

Only after construction read the primary JSON, SHA-256
`b8f9e42e581c69a1b2fc99c9a65e7960ab543670af689ec084e8fc3285744d2d`,
and compare the union of all coefficient keys, including independently
computed numerical zeros. Do not rationalize these numerical coefficients.

Independently evaluate the exact edge-integral Fourier metric dictionary
with sinc and midpoint phases, without using the primary Taylor-moment
code. Use the fixed wave-covector direction k=(1,2,3,4) in lattice units
and amplitudes epsilon=1e-8,1e-12. The even second difference

```text
[Q(epsilon)+Q(-epsilon)-2*Q(0)]/(2*epsilon^2)
```

must approach the preregistered Einstein quadratic form. Compare the full
10-by-10 matrix, normalized by 1 plus its Frobenius norm. The frozen
allowance is `100*epsilon^2+1e-30`. This is a numerical control of the
primary exact coefficient identity, not a fitted extrapolation.

Reject a reversed Lorentzian action sign and a +I mass contamination;
retain Euclidean versus Lorentzian signatures as separate controls. Test
that both independent stencils annihilate geometric vertex displacements
and that the hyperbody null retains curvature. These decisions may be
compared with the primary only after the independent construction.

Output `gravity_flat_regge_wave_control_adversarial.json` from a registered
verifier. No physical finite-frequency dispersion is inferred from the
leading symbol; its separate protocol remains necessary. No full suite,
PDF, new homogeneous root search or paused 600-cell wave census.
