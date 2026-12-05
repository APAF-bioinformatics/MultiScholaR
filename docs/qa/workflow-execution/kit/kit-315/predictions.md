# KIT-315 predictions (written before code; ticket r1.1)

Base = staging plus KIT-312 (b89778cac); head = base plus KIT-315.

| Test | Base | Head | Mechanism |
|---|---|---|---|
| T1 gates | fails (lipid/metab gate FALSE with option unset) | passes | list removed |
| T2 request follows panel | fails (declared parameters dropped at `omicsRuvStep`) | passes | omic passed to the gate |
| T3 pre-selection | fails on the declared-panel path (inherits groups_all_features, badge); Skip legacy-radio assertions pass | passes | table `selected = none`, tier label hidden |
| T4 byte identity | passes | passes | none mapped to today's Skip request |
| T5 held list | fails (no panel to pre-select in) | passes after the KIT-312 last pass is merged | |
| T6 DA node | fails (node absent with option unset) | passes | gate |
| T7 prot/trx guard | passes | passes | tables unedited |

Dependents, expected named differences (option unset means the panel is now on for lipid/metab):
- `test-kit294-lipid-metab-ruv-default.R`: T1's rendered-radio default (`norm-ruv_mode`) and T4's `value="skip"` radio, because the legacy radio under the panel no longer offers Skip (it is the `none` entry); `ruv$modes` and `ruv$default` of the config are unchanged and keep passing; the settings assertions of T4 pass.
- `test-kit304-prot-ruv-default.R`: header assertions that lipid/metab keep today's tab, if any, fail.
- `test-omic-norm-module.R` html digests of the lipid/metab norm UI (VAL-470 class), `test-omic-design-module.R` unchanged expected.
- Stored references (gui-entry fixtures, oracles) are not edited: lipid/metab normalisation and DA tab structure and texts move; the default lipid/metab request, step identity and DA table do not (T4).
R CMD check: no new finding predicted. Install passes.

## Correction pass (after run 47317519402; head = merge of kit-312 7eac7f07 into kit-315)

Base for this run = staging f52f47ba2 plus the test file only (KIT-312 code not on base); head = kit-315 after the merge.
Changes to the tests: T4a is the guard only (request, step, identity); the head-only expectations are T4d. `kit315Journey` omits the RUV
step for Skip and holds no list. T5 is split: pre-selection by `omicNormRuvMarkTable(controls=)` (KIT-312's rule) and by the
radio-update probe, the held-list journey (supplied passes; Automatic and Manual refused) and Skip refused at the run start
(`omicsAssertNoProtectedListWithoutRuv`). A-03: with a held list lipid/metab pre-select `supplied_controls` (KIT-312's mechanism
reaches the opened panel unchanged: `omicNormRuvMarkTable` is called with `controls`); without one Skip stays.

| Test | Base (staging) | Head |
|---|---|---|
| T1, T2, T3, T6 | fail by the stated mechanisms | pass |
| T4a, T7 | pass | pass |
| T4b (no RUV step on either side), T4c | pass | pass |
| T4d | fails (gate off, no skip mapping) | passes |
| T5 (all three) | fail or error (no `controls` argument, no `omicsAssertNoProtectedListWithoutRuv`, no panel) | pass |

Ticket revision-history line to add (r1.2, section 1 outcome 3 and section 3.3): "r1.2 (2026-12-05; audit A-03): pre-selection in lipid/metab is Skip unless a supplied control list is held; with a held list `supplied_controls` is pre-selected (VAL-560 A, KIT-312's `omicNormRuvMarkTable(controls)`), with and without technical replicates; Skip with a held list is refused at the run's start (KIT-312 `omicsAssertNoProtectedListWithoutRuv`)."
