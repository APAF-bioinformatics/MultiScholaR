# KIT-437 series W: declaration (written before the lifecycle dispatch)

Branch `run-kit437-w`, package tree equal to `56c4d142e3c5ab3e1164b6260fd3595c00246290` (the workflow prints the count of files differing outside `.github`; it must be 0). Windows dispatches go one at a time.

- Purpose: peak working set and commit of one DIA journey (KIT-209 body, unchanged except the memory instrument) in the packaged bundle's R process, 8 and 300 samples, one repeat.
- Dispatch: `gh workflow run distributable.yml --ref run-kit437-w -f stage=library -f platform=windows -f k437_member=life` (L5b, L5a, W1), then `-f k437_member=W2` only if the L5 gates hold.
- Lane changes: Module CI removed (first commit); `distributable.yml` gains the input `k437_member` and one step after the internal-package check (no upload, no cache); `.github/k437/` holds the driver `k437-win-member.R`, and unmodified copies of `k209-journey.R` and `k209-corpus.R` from `origin/run-kit437-a` (`f9ada1eb9`).
- Instrument: `ps::ps_memory_info()` of the journey's own R process (wset, peak_wset, pagefile, peak_pagefile). Peak counters cannot be reset: per step the running maximum is reported, with the load-time peak and a `peak_hidden` flag. Results are `K437W` log lines; the log's sha256 is printed.
- Gates: L5b `stopped: time limit` (120 s on the 300-sample corpus); L5a KIT-285 plants in the journey process (held working set above baseline over 0.9 GiB; R heap above 900 MiB for the heap plant, below 100 MiB for the DuckDB plant), then 17 steps and the DA refusal; tree diff 0 files. Deviation from KIT-285: the plants share one process, so the gate reads the working set while the plant is held (the lifetime peak cannot separate two plants); the peak figure is reported beside it.
- Predictions (ticket members table): W1 working set 1.3 to 2.2 GiB, commit 1.0 to 1.8 GiB, wall 300 to 900 s, refused at `da` after 17 steps. W2 working set 3.5 to 6.5 GiB, commit 3.0 to 5.5 GiB, wall 3,000 to 7,000 s, 19 steps.
- Labelled in the legend: one process (the controller plus worker split of the shipped app is not reproduced); working set includes mapped file pages; no malloc_trim.
