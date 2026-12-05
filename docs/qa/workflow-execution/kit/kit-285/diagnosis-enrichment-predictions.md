# KIT-285 step 1 of the repair: the Windows diagnosis of the enrichment lane's second session — predictions, before the dispatch

Product defect on the path to 0.9.1 (the second app session's normalisation stays `pending` on Windows; run 46584244111). **Diagnosis only: no product change, no repair.**
Dispatch: `gh workflow run distributable.yml --ref kit-285 -f stage=full -f platform=windows -f k285_e2e_only=true` (the third guarded workflow change: an input that skips the GUI-entry lanes and the figure-path steps and runs the e2e lane `proteomics-enrichment` alone; the KIT-284 simulation passes).
Cost: the Windows job up to the lifecycle is about 37 job-minutes (the ticket's figure), the enrichment lane about 6 minutes for the first session and, in the second, up to the 900-second wait: about 27 minutes: expected 64 job-minutes = 4.3 core-hours, ceiling 90 = 6.0.

## What is captured (test tooling, written to `*.diag` files and printed whole by the e2e step as `E2EDIAG` lines)
At the start of the normalisation wait of each session, at 120 s, at 300 s and when the wait ends: all processes with parent, age, CPU and command line; the files under the lane's project folder and the R temporary folders whose names match worker, request, lock, pid, session, journal, handoff, accepted, pending, proposed, monitor or log, with size and
mtime, the text of the small ones and the tail of every log; the application's state digest (notifications, history, step status) and the browser driver's log (the application's console, where its `logger` and error messages go). The observation cap is raised (no truncation).
Limit: the application's in-memory reservation (`beginWorkflowGUIAction` / `finishWorkflowGUIAction`) is not readable from the test process; it is read through its effects: the notification "another heavy action is active" (class `workflow_execution_busy`), the failure notice of `fail()`, and the application's log.

## Classification declared before the run
- **(i) A lock or reservation left over from session 1 (S-6):** the second session's log or notifications show "another heavy action is active" or a sharing violation / "cannot open" on a file of the first session's project or store; or a lock or request file of session 1 present with an owner PID that is gone or still the first app.
- **(ii) The worker for session 2 never started or failed silently:** a request directory of session 2 with `request.rds` but no `worker-started.rds`; no worker `R`/`Rscript` process child of the app at the wait; the worker log empty or absent; the app's log silent.
- **(iii) A request or handoff path problem on Windows (temp or long paths):** an error in the app's log about a path, a missing file or a name too long; request or result files present at an unexpected place; the second session's project folder path longer or differently shaped than the first's.
- **(iv) Other:** none of these; the evidence is reported as read.
My prediction (the probability I give, not a reading): (ii) or (iii), because the application's own R process was idle (CPU +19 s in 240 s) while the test driver polled: the managed worker either did not start or its result was never taken up. (i) is the S-6 class the coordinator asked about first and is the alternative.
