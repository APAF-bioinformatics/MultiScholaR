# KIT-312 section C (GUI) predictions

Run k312-c-gui-1 (base f40b2c08 against head b622e6a9) was sent without a committed predictions file (recorded deviation).
Read from its tables: test-kit312-gui-control-list.R base absent (only-on-head), head 48/0/0; test-omic-design-module.R 10 failures on head (4 frame digests, 3 output lists... as listed in failures.txt); test-prot-04b-design-server-shared.R 2 on head (frame digest, output list); kit129-run-path (14), trx-ruv-designs (7), module-ci-trx-design (1 error) identical on base and head.

## k312-c-gui-2 (head = this commit, base f40b2c0878f9ad4a77e1b19f2dcd5adcf7c51b24)
Correction pass: the design-module and proteomics-design digests and output lists updated from run 1's tables; C8 and C9 added.
- test-kit312-gui-control-list.R: head all pass (C1 to C9); base absent (only-on-head). C9 is a characterisation: an identical builder value does not fire the commit.
- test-omic-design-module.R, test-prot-04b-design-server-shared.R: head pass; base fail on the old digests only where the base file differs (base+head file comparison: compare.tsv reads new-failure or fixed by the digests, which are the head's).
- Predicted to differ on head (stored gui-entry fixtures record the design tab's outputs `ruv_control_list_count` and the norm tab's `ruv_control_list_readonly`, ids and values; the fixtures stay as stored, drift accepted until the VAL-410 re-record):
  - test-gui-entry-proteomics.R, test-gui-entry-lipidomics.R, test-gui-entry-metabolomics.R, test-gui-entry-transcriptomics.R: failures where an oracle lists the design outputs (design `ruv_control_list_count` extra) or the norm tab's input/output ids (`ruv_control_list` replaced by `ruv_control_list_readonly`); failure messages name those two ids.
  - test-kit247-design-resave.R, test-kit277-resave-carried-through.R, test-kit256-tech-rep-selection-cleared.R, test-prot-design-log2.R: they drive the design tab through the gui-entry driver; failures, if any, are the same fixture comparisons (extra output / id); otherwise `same`.
- Everything else in those files: same as base.
