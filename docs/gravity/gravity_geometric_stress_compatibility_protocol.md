# Rank-one stress and fixed-clock compatibility: prospective diagnostic

Date: 2026-10-29. Read the accompanying prior-art gate first.
Commit this protocol, source and registry before any new evaluation.

## Exact necessary condition

Let phi be continuous piecewise affine on the existing spacetime mesh,
zero at every old vertex, with arbitrary H4-invariant new values
alpha_s, s=1,...,15. It is only a test function. Change each SIGNED edge
square by epsilon*(phi_v-phi_w)^2. This preserves old geometry, matches
all shared edge data and gives exactly delta G_c=dphi_c dphi_c^T in
each simplex. Small epsilon of either sign is allowed in the open domain.
For the positive rho coordinate the change has a MINUS sign; for cross
and new spatial coordinates it has a PLUS sign. Cross-edge top endpoints
are determined from the actual staircase, not guessed from mask ordering.

Write b_e alpha=phi_v-phi_w, sigma_e=-1 for rho and +1 otherwise.
With g_e=partial S_g/partial log(q_e), define the symmetric 15 by 15 matrix

    K_g = sum_(free geometric e) (sigma_e*g_e/q_e) b_e^T b_e.

Old rows contribute zero. With r_c=sqrt(-j_c^T G_c j_c), V_c fixed,

    D_phi S_m = 4*pi*sum_c V_c*(j_c.dphi_c)^2/r_c >= 0.

Thus every solution of the ORIGINAL geometric equations must satisfy

    alpha^T K_g alpha = -4*pi*sum V_c*(j_c.dphi_c)^2/r_c <= 0

for every alpha. K_g must be negative semidefinite. This condition uses
no material stationarity, no gauge deletion and no continuum Bianchi law.
It is necessary, not sufficient, and is not a wave or stability matrix.

For alpha=1, phi=t, affine Stokes gives sum V_c*j_c^t=M. Cauchy--Schwarz
and the prescribed mean proper time give

    (sum V_c*j_c^t)^2 <= (sum V_c*r_c)*(sum V_c*(j_c^t)^2/r_c),
    -1^T K_g 1 >= 4*pi*M/T0,          sum V_c*r_c=M*T0.

This is a necessary condition for any choice of positive currents at
that geometry with the required clock. Since S_g is homogeneous of degree
one in signed edge squares, K_g is unchanged by uniform q -> L^2*q.
An actual strict violation would therefore exclude all positive common
scales of that fixed normalized shape, not only its saved current.
It would not exclude a different shape or the full boundary problem.

## Frozen inputs, procedure and outcomes

Use only the same original failed 60-digit iteration-24 forward/reverse
metrics. Exact saved decimals/exponentials have the established meaning.
Freeze the full-gradient independent artifact plus prior input hashes.
At 120-digit point arithmetic, reconstruct reference currents and metrics.
Use the stored independently evaluated full gradient (85 printed digits),
and subtract the explicit 96-cell matter stress matrix. Cross-check the
same subtraction using the original stored primary full gradient.
No fresh full action/Hessian or any root solve in this primary diagnostic.

Compute all 225 entries, every eigenvalue, the uniform-time quadratic
form and C=-T0*1^T K_g 1/(4*pi*M)-1. Store all of them. Classify signs
against 1e-30*max(1,max absolute matrix entry); classify C against 1e-30.
This is a NUMERICAL diagnostic, NOT an interval error bound. The stored
derivatives are corroborated numerical data, not exact decimal axioms for
the physical gravitational derivative. No theorem-level exclusion will
be claimed from this threshold alone. A nonpositive spectrum and C>=0
only mean this particular necessary test supplies no obstruction.

Known controls precede targets: exact affine rank-one metric update on
a generic rational simplex; wrong rho sign fails; dust norm derivative
has the positive 4*pi factor; equal proper rate saturates Cauchy--Schwarz;
unequal rates give a strict gap; a planted positive matrix direction
is rejected, a negative definite matrix passes, and a zero eigenvalue
remains unresolved by the numerical sign classifier.

On both actual meshes verify all 165 edge-orbit test vectors are unique,
all old vectors vanish, all 96 affine cell gradients agree with every
edge difference, and the all-ones cell covector is dt. Reconstruct the
stress matrix directly from these gradients. Record exact total flux,
positive current norms and the material Cauchy--Schwarz gap at the SAVED
current (its clock need not be exact). Verify both stored-gradient routes
give the same K_g to 1e-40 relative unit-floor error.

All outcomes, including an inconclusive or nonviolating result, are kept.
Preserve the first artifact before binding an independently implemented
direct-gravity audit. No threshold, direction or input is retuned. Existing
artifacts cannot be overwritten; failure gets its own preserved output.
Both coupled 0/2 outcomes remain unchanged.
