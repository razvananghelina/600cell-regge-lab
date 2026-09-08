# Off-static residual linearization execution ledger

Date: 2026-09-08. Starting consolidated result `28e81bc`.

The earlier goal turn made progress: both original Newton attempts ended,
their nonzero endpoint gradients were independently corroborated, all
artifacts were committed and the authoritative maps updated. The worktree
was clean before this diagnostic. Those solver sessions are terminal and
must not be restarted.

This separate test uses only their two saved iteration-24 states. It does
not change the equations or boundary data and does not accept another
iterate. Standard Jacobian checks are known numerical analysis, not a new
physical mechanism. See the prospective
[protocol](gravity_joint_turning_linearization_protocol.md).

At this source/protocol commit: primary NOT STARTED; independent NOT
STARTED. Primary analytic H/A and ray evidence must be preserved before
the separate independent difference audit is bound and executed. No
nonlinear search or physical result is claimed.
