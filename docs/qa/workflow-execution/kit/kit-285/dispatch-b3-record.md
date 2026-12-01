# KIT-285 dispatch (b), final instrument run: record of distributable run 46395467895

`kit-285` at `40104c0d`, pin `d4e7c4e0`, `stage=library`, `platform=both`. Result: NO RESULT. A syntax error of mine in `packaging/verify/check-internal.R` (an `if (is_windows) {` opened twice by my edit, one `}` short:
"Error: unexpected end of input") stopped the script at the end of its D1 block on Linux; the block runs as one expression, so nothing of D1 ran; the checks before it (manifest, rollup, writer, engine, query folder) were ok on Linux.
The Windows job would have failed identically; I cancelled the run after the Linux job's failure. This was the third and last instrument run; the syntax fault is fixed in the next commit (brace and parenthesis balance of every check script is now confirmed by a text count),
and no result has been produced for the recast forced observations, the exact-value assertions, or the repaired D2. A further run needs the coordinator's word.
