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

## First independent execution preserved and corroborated

Independent source/binding: `b6de12e`. Session **11914** ended with exit
**0**, **51/51** checks. First complete independent artifact: `5d3833f`,
SHA256 `1c3cb07f5acb3d962e79dcb3060a76e8ecc5fcff69d342acfbca533a2a60f4ee`.
The full Hessian, full residual Jacobian, clock row and all 18 nonlinear
ray residuals agree. All prior scientific artifacts and sources remain
byte-identical. Neither original capped search nor primary diagnostic was
rerun. Both new scientific verifiers are terminal.

The [consolidated result](gravity_joint_turning_linearization_result.md)
closes this diagnostic. It does not accept another iterate or a physical
history. The original 0/2 preparation outcome remains unchanged. Any new
globalization algorithm requires its own prospective protocol with the
same target equations, not a repeated derivative audit or silent cap
extension. At this consolidation no new search is running.

Targeted consolidation checks: map **17/17** (46 routes, 51 hard edges),
layout **7/7**, registry-only **301 unique entries**. No scientific
verifier was invoked in these checks; no full suite, PDF or push.
