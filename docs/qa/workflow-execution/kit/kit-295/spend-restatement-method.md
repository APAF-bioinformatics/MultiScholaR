# D-05: the spend restatement method (written 2026-12-03; filled in after the redo)

**Rule.** Every counted request is sized on the redo's measured `f` and `A` of its own route, never on a ticket assumption and never on another route's `f`. No ceiling (VAL-471 (2)); the 260-minute script timeout is mechanical (item 7).

**Measured, per route, from the redo's `cells.tsv` and `journey-seconds.tsv`:**
- `A` = the wall seconds of the `none_alone` cell (one process, full journey, no parallel chunk).
- `f` = (the wave-1 wall seconds x the chunk count) / (the sum of the cells' own seconds), as the lifecycle's `checks.tsv` / `journey-seconds.tsv` record it; where the redo gives no `f` for a route the route's `A` and the sum of its cells' seconds give it.
- peak memory per cell (`vmhwm_mib`), for the chunk count (4 chunks unless the peak says otherwise).

**Per request (a set or a group of sets, in one job):** minutes = set-up + sum over its units of [ A_route x (number of options + extras) x unit_scale ] / (f_route x chunks), where `unit_scale` is the unit's size relative to the lifecycle unit (samples or features, as the route's A scales, measured on the redo when a second size is run; otherwise taken as proportional to the number of samples and labelled "proportional, unmeasured"); `core-hours = job minutes x 4 / 60`; a request above 260 minutes is split at the same unit boundaries (KIT-295 11), wave 1 then wave 2 (supplied) per set.

**Record.** `spend-restated-redo.tsv` has one row per request: route, sets, options, A, f, unit_scale basis, planned minutes, planned core-hours, the split if any. It is committed before the first counted send, with the redo's run ids as its inputs. Totals are reported, not capped.

**Filled in after the redo (placeholders):** per-route A and f (cox, ion1, tmt, tmt_tech, p15 DIA, p15 limpa, airway, Quartet, SEQC, Schurch, Z168, lipid_s0): <redo>; planned requests: <redo>; planned total core-hours: <redo>. The 2fe37708 measures (A: DIA 604 s, limpa 580 s, Cox 218 s, IonStar 187 s, TMT 223 s, airway 49 s, lipid 67 s, Z168 115 s; f from the preview and six-run records) are the trial figures and are replaced, not averaged.
