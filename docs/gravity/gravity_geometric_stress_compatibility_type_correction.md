# Independent stress audit: symbolic integer conversion correction

Date: 2026-10-29. The first independent run at `b74db8d` exited 1 after
14 completed assertions. It corroborated the forward gravitational matrix
and uniform-clock value, then failed BEFORE evaluating the stronger test:
SymPy passes symbolic integers to Matrix's callback, and its One object
does not implement Python's `bit_count`. The failure was preserved at
`3872931`, SHA256
`b0ce00b38c67fe3aa910910032034b863d218c42d644758b52e61dfda8c52fca`.
It is incomplete, not a successful 14/14 audit.

Convert the already integral index to Python int before bit_count. Add a
known rank-count callback control. This changes no matrix entries, input,+criterion, precision, algorithm, physical assumption or optimizer setting.
Use a separate `_adversarial_corrected.json` output and bind the failure
hash. Commit this correction before rerunning. The original primary and
failed independent artifact cannot be overwritten.
