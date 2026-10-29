# Support audit vertex ordering correction

Date: 2026-10-29. First independent attempt preserved at `3383edc`.

The first audit exited 1 with `execution_completed=false` after 22 completed
assertions. It fully corroborated the forward order. For the reverse order
it verified all affine traces, fixed incoming fluxes and all 480 strict
conormal signs, then raised a KeyError in staircase lookup. It is a failed
execution, not a 22/22 accepted audit.

The independent enumerator sorted `(mask,time)` pairs lexicographically,
whereas the saved carrier orders vertices by `(time,mask)`. These agree
for forward staircase simplices but differ for reverse ones. The failing
example contains exactly the intended five vertices in a different order.

Correction: index cell and facet IDENTITIES by frozensets of vertices.
Keep the stored oriented lists for normal integration and reconstruction;
do not reorder any metric, normal, flux, incidence or current basis. Add
an identity lookup control with the failing ordering pattern. All physical
hypotheses, 140-digit interval precision, chain construction, positive and
negative controls, and acceptance conditions remain unchanged.

The first artifact `gravity_material_spacelike_support_adversarial.json`
retains SHA256 `71c42d7d880004ec2068f1b69b718c165df05b016d4147ca01dfece1c4e49140`.
The corrected execution must use a distinct
`gravity_material_spacelike_support_adversarial_corrected.json` output,
bind this correction before execution, and never overwrite the first run.
The primary is not rerun. This repairs representation lookup only; it does
not establish the unexecuted reverse-chain result in advance.
