# KIT-237 route change for KIT-315 (VAL-561): predictions before dispatch

Change (journey-route-omics.R only): (1) lipid_auto sets `ruv_design = "legacy"` before `ruv_mode = "automatic"` at S6.1;
(2) S6.2/S6.1r lane value on lipid and metab selects `ruv_design = "none"` instead of `ruv_mode = "skip"` (trx keeps `ruv_mode = "skip"`).

Why: with KIT-315 the lipid/metab design radio is pre-selected on `none` (Skip) and the legacy radio offers Automatic/Manual only.
Without (1), lipid_auto would set a hidden radio and silently run Skip.

Predicted by step (head of kit-315 f91def56 against the same route on 0fa144f6):
- lipid_canonical, metab_lc: S6 rendered defaults observation reads ruv_mode as the legacy default and ruv_design = none (design
  radio visible); the press runs today's legacy Skip request: run, states and records identical to the old route. The RUV controls
  read-back line gains ruv_design = none. No other step changes.
- lipid_auto: S6.1 sets ruv_design = legacy then ruv_mode = automatic (read-back shows both); the one press runs the legacy
  Automatic RUV as before, so S6.1 outcome, states, S6.2 to S10 and exported files are expected identical to the earlier
  lipid_auto record; only the action log gains one set row (ruv_design) and the observation lines show ruv_design = legacy.
- S6.1r (only after a refusal, permissive): lane sets ruv_design = none; effect equals ruv_mode = skip before. Not expected to fire.
- trx_screen: unchanged, not in the Windows lane.
Failure signals: lipid_auto outcome with ruv_mode skip in the run record (the design set did not take); a refusal citing a
protected list (no list is held on this route).
Budget: one Windows job, at most 4.5 core-h; lanes lipid_canonical, lipid_auto, metab_lc.
