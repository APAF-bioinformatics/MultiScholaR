## KIT-450 arm M (median)

Declared 2026-12-18 AEDT. Authority: ledger VAL-1136 item 4 (owner: "yes do it - will also solve why we had < proteins in ICU"; one further pre-declared arm, about 1 rh, result read either way). Analyst: Sonnet 5.5. Status: **ADDENDUM, final once its sha256 is committed in the coordinator's ledger row after an Opus plan audit. No script changed, nothing pushed, no runner job started.** Post hoc relative to KIT-447, KIT-450 B and C, and not blind: the C numbers below are read from this ticket's R2 and the results audit. Wording as in the ticket header ("met the declared prediction (post hoc, descriptive)"). Nothing here changes VAL-1031, VAL-1107, the KIT-447 outcome, or B and C readings. The sections of the ticket above are unchanged; this addendum reads sections 2 to 5, 8 and 9 as they stand except where it says "changed".

Read for this addendum: AGENTS.md; KIT-450.md (declaration rev 2, R1 to R3); the plan audit; the results audit (K450R-06 and the shift by decile); `R/func_prot_s4_norm_methods.R`, `R/func_lipid_s4_normalization_methods.R`, `R/func_metab_s4_transformation_methods.R`, `R/utils_omic_gui_config.R`; the kit-450 scripts, patch and workflow on `522650fdd`. No KC data and no benchmark file read.

### M0. What "median normalisation" is in the app (a finding that bounds this arm)

The app offers, for all three omics, exactly four between-sample methods: cyclic loess (default), quantile, "Scale (Median Absolute Values)" (`scale`) and none. **There is no median-centring option** (subtracting each sample's median) for proteins, lipids or metabolites; the only median-based option is `scale`. It calls `limma::normalizeMedianAbsValues`, which divides each sample's log2 values by a per-sample factor: `x / exp(log(median |x|_j) - mean_j(log median |x|_j))` (read from the installed limma source). It is a **multiplicative rescale of the log2 values, not a constant shift**. Its effect on a feature's value is `x * (1/c_j - 1)`, proportional to the feature's abundance; so on the ICU minus non-ICU log2 fold change, the change is about `x * delta`, where delta is the group difference in the per-sample factor. It is monotone in abundance with a fixed sign, as against cyclic loess, whose shift (K450R-06) runs from about -0.24 mid-range to about 0 at the top for proteins and from -0.20 to +0.04 for lipids. (KIT-177 D6 notes that `scale` depends on the table's unit when log2 values are below 0.)

Consequences, fixed now:
- The arm is the app's `scale` option, called "arm M" below, and is reported as **median-absolute-value scale, not median centring**. No new code path in `R/` is written, and none is declared.
- Whether it behaves as "a near-constant per-sample shift" is not assumed. It is measured (rule V, M5) and the readings are conditional on it.
- If the owner wants a true per-sample median centring, it needs a new code path in `R/` and a separate decision; not done here.

### M1. Purpose

To separate, per omic, "any between-sample normalisation changes the calls" from "the cyclic loess shift (abundance-dependent) changes the calls". Reference points are the counted run (cyclic loess) and the none arm of KIT-450 C. For proteins the question includes the shortfall of ICU "higher" calls (counted 56; none 105; authors' data in our design 118; textbook pipeline 113). Both outcomes are read and reported. A result near the none arm is as informative as one near the counted run, and neither is expected here.

### M2. Exact settings per omic

Three units, the benchmark's own `full-proteomics`, `full-lipidomics`, `full-metabolomics` (kind `full`, 100 patients, seed as in ticket section 2, one R process per unit, enrichment and membership skipped), through the app's own route (`prot_lfq`, `lipid_canonical`, `metab_gc`), at the same pins (BIND `32385fc1`, harness `4b3aeb60f`, `/opt/R/4.6.1/bin/Rscript`, snapshot library). One input differs from the counted twin: the between-sample normalisation method, set to `scale` by an arm override, `normalization-norm_method` for proteins, `norm-norm_method` for lipids and metabolites (as for none). Everything else is at the shipped defaults, as in C. The counted DA tables (artifact 16987820377, run 49764803820, hold stays) are the baseline. **No shipped-arm control unit is rerun**: C0 held with every difference 0 at the same pins and units, and the counted tables are the control. The instrument replacing it is M5 (settings record per unit beside the counted design record; sample set hash must equal the counted `f4e3b666...46b20d`; every other recorded setting must equal the counted one, as in 5.4).

### M3. Reused code and the declared changes

Reused unchanged: `lib447.R`, `schema.tsv` at `14dd18873`; `lib450.R`, `main.R`, `fetch-omes.sh`, `k450_measures` (M1 to M7 of ticket section 4), `selftest450.R`, the workflow's job C steps (fetch of the counted tables with the zip and table sha256 checks; guard; upload rules of 5.3).

Declared changes (all configuration of the arm; no result-bearing definition changes):
1. `run-job-450.patch`: a third unit arm, `scale`, which builds the same arm list as `nonorm` with the override value `scale`. One expression; `shipped` and `nonorm` unchanged. New patch and patched `run-job.R` sha256 recorded at the first push.
2. `runs.R` and `schema450.tsv`: the `arm` value `scale` is accepted and written (now `nonorm` or `shipped` only); tables use the arm label `scale`.
3. Workflow job C: reads a new `dispatch.json` field `arms` (default as before; this dispatch `"arms":"scale"`), runs the single `scale` unit per omic and no control unit; the fail-fast test of the first unit checks that the unit completed and that the rendered input reads `scale`, and (proteins) that the kernel method reads `scale`. For lipids and metabolites the `kernel_method` field is known not to be written (R2); its absence is **not** a stop and not a failure, as the matrix check stands in for it (M5). Order: protein, lipid, metabolite.
4. `selftest450.R`: the arm builder fixture covers the `scale` value.
Everything is pushed in one first push `"mode":"none"` (check job only), the hashes of every changed file are written to the ticket (R4), then the dispatch. Before the dispatch the coordinator confirms the ledger row.

### M4. Observables (the same as B and C, per omic: protein, lipid, metabolite)

On the arm-M DA tables, with the definitions of ticket sections 3 and 4:
- M1 calls by direction (BH and app call) and counts against T1, T3, TB and TB0.
- M2/M3 offset of arm M against TB (proteins) or TB0 (lipids, metabolites), its decile profile P1 on the declared abundance axis (cells with n below 5 are NA), its nominal interval and Spearman with abundance. TB and TB0 are the unnormalised references, so P1 is the shift arm M makes against no normalisation.
- `c_shift`-style **per-decile shift, counted minus arm M** (profile P2), over the features tested in both, with n per decile.
- M4 direction-split overlap (T1 and T3) including the lipid classes; M5 Spearman with T1, T3, TB; the undivided overlap.
- Run-private checks reported as aggregates: per sample the factor c_j (min, median, max over samples); the median over features and samples of |matrix after - matrix before|; the count of log2 values below 0 in the input (KIT-177 D6); the matrix after differs from the one before.
- The none-arm comparison profile (counted minus none, per decile) is the one in R2 and in the results audit; it is not recomputed. The none-arm artifact `k450-c` expires about 24 Dec and is not needed.

### M5. Instrument and validity rule V (fixed now; applies before any reading)

Instrument stop: settings or sample set differ from the counted unit by more than the method (and what follows from it), as 5.4. A failed unit is a mechanics case under VAL-54.

**Rule V (arm M is a usable separation).** Per omic, arm M "acts as a near-constant shift" when both hold: (a) |median of P1 offset| is at least 0.02 log2 units (it acted; protein P1 under cyclic loess is -0.19); (b) the range of P1 over the deciles with n at least 5 (max minus min) is at most 0.10 (cyclic loess's profile for proteins and lipids has a range of about 0.24, so 0.10 is under half of it). If V fails for an omic, arm M is **reported, and the tables of M6 give no reading for that omic**: the label is "arm M did not act" (a fails) or "arm M is itself abundance-dependent: it does not separate the two" (b fails). The numbers are the same either way.

### M6. Prediction rules and readings (fixed now; counts are BH calls within the omic)

Reference points: proteins, higher-in-ICU calls counted 56 and none 105 (gap 49); T3 `found_by_ours` (higher) counted 0.447 and none 0.755 (gap 0.308). Lipids, calls counted 303 and none 240 (gap 63). Each band is within 30% of the gap from an end: 14 calls (49), 19 calls (63), 0.09 (0.308).

Proteins (primary: the higher-in-ICU count H under arm M; secondary: T3 `found_by_ours` for higher, F). The reading needs V held for proteins and the secondary in the same band as the primary.

| Primary H | Secondary F | Reading |
|---|---|---|
| 70 or fewer | 0.54 or lower | **Any between-sample normalisation drives the shortfall**: a near-constant median-based shift also lowers the ICU "higher" calls. |
| 91 or more | 0.66 or higher | **Intensity-dependent normalisation drives it**: arm M leaves the calls near the none arm; the shortfall is specific to the shape of the loess shift. |
| 71 to 90 | any | Indeterminate. No cause named between the two. |
| 70 or fewer with F above 0.54, or 91 or more with F below 0.66 | | Indeterminate (primary and secondary disagree). |

Lipids (calls L; same rule on V for lipids; no secondary; the counted run has more calls than none, so the directions are reversed against proteins):

| Calls L under arm M | Reading |
|---|---|
| 284 or more | Any between-sample normalisation raises the call count: the excess comes with a median-based shift too. |
| 259 or fewer | The excess depends on the intensity-dependent shape of the loess shift; arm M stays near none. |
| 260 to 283 | Indeterminate. |

Metabolites: counted 32 and none 30 differ by two calls, so the calls cannot separate the two cases: **no reading from the call count**, whatever arm M gives (it is reported with counted and none). The shift profiles P1 and P2 are reported with rule V and nothing more.

Shape of the shift, reported next to the readings above (descriptive, no effect on the reading): P1's range (at most 0.05 "near constant", 0.15 or more "abundance-dependent", between "intermediate") and the sign of P1 across deciles for each omic. Because `scale` is proportional to the abundance, a monotone P1 with one sign is expected and is not a failure. P2 states what loess does beyond arm M. The results are not interpreted beyond this table.

Limits written now:
- Arm M is `scale` and does not isolate "a constant shift". Rule V is the test of whether it comes close. A reading in the first row of either table says "a median-based per-sample rescale does the same", not "any constant shift does".
- The cause tables name which normalisation shape moves the calls, not which call set is right, and say nothing about false discoveries. The "must not draw" statements 1 to 4 of ticket section 7 apply unchanged. The proteins' ICU shortfall is described for this cohort, contrast and build only; no recommendation on the default, which is the owner's decision.
- A result in the indeterminate band is reported as such and is not read toward either side. One cohort, one run.

### M7. Budget and attempts

- **Runner-hour ceiling 1.0 rh** (API sum of every job of every run dispatched or started by my pushes for this arm, failed, cancelled and Module CI included), of which about 0.15 h is the first push (settings and check; the prefetch only if the input cache has been evicted, about 0.2 h more) and about 0.3 to 0.4 h the three-unit job (C took 21 min for six units). Expected total 0.5 to 0.7 h. Hard cap: job limit 45 min; a dispatch that would carry the sum above 1.0 is cut to the remainder, and under 0.4 h left I stop and ask. This is inside VAL-1136's "about 1 rh" and does not draw on the 2.5 rh of the ticket.
- Attempts: one. A valid result is final and never rerun.
- **VAL-54** as in ticket section 8: a script or test mechanics failure with no result may be fixed and rerun under the four conditions (no result existed; the fix and its reason stated before the rerun; no expected value, threshold, comparison or stop rule changes; recorded with the pin of the changed file), at most three times, inside the ceiling. A result keeps one correction only for a defect found in it, with a prediction written before the dispatch and both versions reported; none planned. Any analysis added after the results are read is labelled "added after the results were seen" and needs the coordinator's go.

### M8. Outputs and data rules

Aggregate, schema-typed tables only, through the existing writer and guard (VAL-1114): `b_calls`, `b_offset`, `b_offset_decile`, `b_direction`, `b_spearman`, `b_overlap`, `b_class_share` and `c_shift` for arm `scale`; `instrument_c_settings` (plus the per-sample factor summary and the checks of M4 as typed fields); `instrument_c`; `sessionInfo.txt`, `stage-log.txt`. Per-feature data, DA tables and matrices stay on the runner; no KC data is read; nothing runs on the laptop; commits as `150747071+Bucket-Chemist@users.noreply.github.com` with no AI attribution lines; only `kit-450` is pushed; no `git stash`; the runner is polled at 120 s or slower; artifact retention 7 days.

### M9. Report back and next step

The M6 tables as written, V per omic, calls and offsets with the counted and none figures beside them, runner-hours by job against 1.0, the settings record and the checks of M4 and M5, and the limits of M6, by SendMessage to the coordinator. A Fable results audit follows. Holds of the ticket stay: `origin/kit-442` and artifact 16987820377 until the audit accepts.
