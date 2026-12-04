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
