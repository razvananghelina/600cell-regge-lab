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

## First primary execution preserved before independent comparison

Primary protocol/source: `f1096c9`. Session **63009** ended with exit **0**,
**9/9** checks. Complete primary artifact: `c9ad215`, SHA256
`81a1d691627f5cf741c9324e55296dc6de49e8f109205178d6a1eeecefb408e7`.
Both H/A matrices agree at 80/110 digits. All 18 diagnostic ray points
remain in the declared domain. No point was accepted as a new iterate and
the capped solver was not restarted. Independent corroboration is pending
at this binding/source commit; its source implements the already frozen
all-column difference and ray protocol.
