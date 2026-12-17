# KIT-295 outcome (the stage's result note; sections are added as the stage proceeds)

## Process deviations

1. **Predictions committed together with fixes (2026-12-01 to 2026-12-02).** The house rule (`predictions.md` header: predictions amended in their own commit) was not kept for the B and C requests: every prediction was committed before its send, but in commits that also carried runner fixes (1478cc4f, 35d1626e, 48420c7a and d9ddb6ee; the commit named in the coordinator's message, 2812711f, holds the KIT-165 fix and the KIT-166 note, and the B and C predictions are in 1478cc4f, as the lifecycle read 1 and 2 registers correct). No prediction was adjusted after its result. From the third dispatch on, predictions go in their own commit before the send.
2. **The step-P pins were written after the lifecycle sends**, not before (lifecycle read 1, point 7); the lifecycle preparations were unchanged from first run to pin.
3. **KIT-160 hash mismatch routed as a provenance check**, not a stop for the owner (coordinator ruling, recorded in the ledger as VAL-479).
