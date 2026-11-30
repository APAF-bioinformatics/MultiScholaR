# KIT-285 dispatch (b), the combined send: record of distributable run 46400065914 (lifecycle part)

`kit-285` at `62bf470f`, pin `d4e7c4e0`, `stage=library`, `platform=both`, `k285_memory=true`. Windows job 10:26:57Z to 10:43:41Z (16.7 min), Linux 10:26:58Z to 10:40:40Z (13.7 min): 30.4 job-minutes = 2.0 core-hours (lifecycle part expected 1.7, ceiling 4.0).
The parse gate was clean before the send. The lifecycle ran to the end on both platforms; every counted check is ok, as predicted:
- Windows: D1 provider sums equal the exact values 2^53 + n AND R's sum() (bit for bit); the comparison can fail; forced EARLY and LATE runs ok (outcome B again: 0x037f after `open_query_fast` and after the query; forced 0x027f read back immediately before the query; every word 0x027f or 0x037f);
  child R lines equal; perturbed query-module hash refused with `dia_rollup_unavailable`; D2 all 15 counted lines ok: native rollup output pages = R reference rollup's (`623ffe202b1a2df3`), physical and legacy filter pages identical, writer `fast_r`, no temporary file left, the comparison can fail. Windows S1/F1 input_sha256 `317fa4ca...` (M1's Linux value `de91ee6a...`: different).
- Linux: D1 exact values and sum(): ok; comparison: ok; child R lines equal: ok; the manifest, rollup, writer, engine checks: ok.
No stop rule fired. The memory step did not start: a mechanics fault of the workflow step (the second `-Arguments` element was bound as a positional parameter by `pwsh -File`), fixed in `9aecd74a4`; the memory part is re-sent on Windows alone (the lifecycle part is complete).
