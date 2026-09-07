# Finite-frequency control: execution ledger

## First execution, source 0dacb55

Status: **OPEN / failed execution**, not a physical result. The committed
source was executed once. The scalar known-answer assertion failed; all
other assertions reached through the gauge-section check passed (11/12).
The first determinant checkpoint raised
`TypeError: Object of type Integer is not JSON serializable`; the exception
handler encountered the same serialization error. The last intact JSON
checkpoint is `chart determinant before gauge restriction`, with 10/11
assertions recorded because the section check occurred after that save.

This ledger and the intact checkpoint are preserved before diagnosis or
source correction. No temporal-root result was saved or accepted.
