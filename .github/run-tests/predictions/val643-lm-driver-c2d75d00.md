# VAL-643 driver fix: predictions (written before the run)
Base 09975b0a7 (original test file) versus head c2d75d00b02ce715be3366decac89e8b7813122a. File: test-omic-norm-module.R.
Head: the 74 failures caused by the change disappear; the file shows exactly the 89 failures base shows (part (a) 12 digests, the pre-existing (b) lipid/metab captures, the trx tests), same messages. Verdict expected: same or message-changed with equal counts (550 passed on base; head 550 passed, 89 failed). No new-failure.
Projection: 231 s per side plus setup, about 2 jobs x 10 min = 20 job-min = 1.4 core-h (ceiling 32 total; used 27.85).
