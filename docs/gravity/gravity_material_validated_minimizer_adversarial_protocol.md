# Independent audit of the material boxes and fixed-shape exclusions

Date: 2026-10-29. Primary preserved at `51f132f`, SHA256
`0bd23ce12fab44ee736936a941a57a15a2dc17ec591ca6056b6833a8346512fc`.
Primary 13/13 completes in 61.265 seconds. It reports two material-root
boxes and nonzero enclosures for all 115 free geometric rows at each
clock lift. These disclosed results are not yet accepted independently.

No Newton run is repeated. Verify the certificates, not the optimizer:

1. Reconstruct currents from integrated facet normals and the 108 exact
   flux columns using the accepted independent helper. Check the fifth
   trace, prescribed incoming fluxes and zero walls. Recover each metric
   from ten edge equations in physical reference coordinates, not the
   primary vertex-Gram conjugation. Rebuild all ten log-edge derivatives
   using columns of that edge-equation inverse.
2. Use the same exact rational center, inverse certificate and radius
   1e-60. At 160 interval digits independently enclose every current,
   gradient and Hessian. Obtain the latter through coefficients of
   `rho^2=-j^T G j`: rho_i=s_i/(2*rho),
   rho_ij=(s_ij-2*rho_i*rho_j)/(2*rho), and f_ij=-sum V*rho_ij.
   Recheck the full strict-domain and contraction inequalities. Reusing
   the proposed inverse is certificate verification, not trusting its
   correctness; it must satisfy the independent interval inequalities.
3. For gravity use barycentric facet conormals in the independent metric,
   `W_ab=nu_a G^-1 nu_b`, `v4=det(G)*det(E)^2/576`,
   `vfacet_a=16*v4*W_aa` and cosine=-16*v4*W_ab/denominator.
   This replaces the primary volume derivative. Keep the same Lorentzian
   branch and explicit nonnull-volume checks. Obtain triangle area
   derivatives through `(A/2)*trace(H^-1*dH)`, not the primary Heron
   edge formula. Retain every original hinge population and boundary term.
4. Bound the root's material geometry gradient using the independently
   reconstructed currents, metric derivatives and proper norms. Rebuild
   the clock multiplier and all 165 rows; select the same 115 only at
   the end. Require nonempty intersection of every independently enclosed
   gravity, matter and clock-lifted row with its primary enclosure. Do not
   require identical interval widths from different formulas.
5. Recheck the exclusion signs separately; all reported nonzero rows must
   independently exclude zero with the same sign. Record both rigorous
   maximum-residual bounds and the strongest row. Failure or disagreement
   leaves the exclusion OPEN, even if a point approximation looks good.

Known controls precede targets: an exact flat matter Taylor/Hessian
coefficient, rejection of a wrong sign, known inverse contraction and
invalid inverse, barycentric conormal-volume identity on a tilted rational
Lorentz simplex, and timelike/spacelike triangle inverse-Gram derivative
identities. These test formulas rather than a desired physical answer.

No primary source is imported. Old independent metric/flux helpers and
accepted combinatorics are reused and hash-bound. Neither primary current
iteration nor any coupled solver or full suite is run. Commit source and
registration before execution, preserve the first output and any failures.
This only audits the TWO fixed normalized shape rays. Other geometries,
the original boundary problem's global existence, a history and waves
remain OPEN regardless of success.
