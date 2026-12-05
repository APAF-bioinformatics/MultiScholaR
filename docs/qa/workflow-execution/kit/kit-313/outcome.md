# KIT-313 code half: current decision record (implementer)

State: sections 3, 4 and 6 implemented on branch kit-313 (head b596fe6f plus this record). Request (b) is sent (run 47246084101) and its
tables were NOT read when this file was written; no other request is sent. Section 5 (validation) is not done here. KIT-312 is not merged:
the merged-head tests (T6b) are not run.

Open: read (b) and fix once; send (c) dependents and (d) R CMD check base against head on the final head; T6/T6b journey tests
(record, 0.9.1 record of each replay kind) are not written (they need the journey fixtures); 3.6 figures and `omicGuiRuvFirstPassCaution`
figures are unchanged until the validation run; 5.1 harness changes not prepared; merge origin/v0.9-staging with KIT-312 when it lands.

## Ledger rows, drafts (numbers blank)
- VAL-___ (engineering): the first-pass share and floor are declared parameters of a first-pass variant of each RUV declaration, selected when the
  request carries the share; the omic's default (provisional 0.75, floor 0) is added by `workflowRequestOperation` and `completeWorkflowAction`
  unless a record made before KIT-313 replays (marker `ruv_first_pass_controls`).
- VAL-___ (engineering): the joint statistic is the first canonical correlation of the centred W with the centred group indicators; the limits table
  is empty in this code; outside the domain a warning only, against the 95th percentile of 2,000 fixed-seed random-subspace draws.
- VAL-___ (engineering): the diagnostic "primary contrast" is the difference of the first two groups in sorted order.

## T6b deviation (D1)
T6b is an emulation for classic proteomics, DIA, transcriptomics (RUVg), lipidomics and metabolomics; see predictions.md, Deviation D1.
