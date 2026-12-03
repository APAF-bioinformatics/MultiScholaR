# KIT-237 REAL run 2 at 5319416e03057d909ad4cf0a64544d6fcc808967 (2026-12-03; paper evidence; replaces the 2fe37708 run)
Predictions: predictions.md (0fa144f6). Request kit237-real2-20261203 on run-k237-journey; package paths byte-equal to 5319416e. Journey tables: journey-47037628074/ (210 CRLF + 8 LF hashes matched, 19 not compared by design).

| Run | What | Conclusion | Job min | Core-h |
|---|---|---|---|---|
| 47037633723 (v0.9-staging) | (a) stage full windows, encrypted | failure at GUI-entry lanes only | 167.7 | 11.18 |
| 47037628074 (run-k237-journey) | (b) journey WJ', gui_entry and e2e true | failure at GUI-entry lanes only; journey step success | 164.8 | 10.99 |
| 47037638602 (run-k237-linux2 at 5319416e) | (c) stage full linux 22.04 + 24.04 | failure at GUI-entry lanes only | 100.0 + 39.0 | 9.27 |
Total 31.44 core-h. One send each. No tag.

(a) Installer MultiScholaR-Setup-0.9.1.exe 820,295,006 bytes sha256 bcb9eabc4ddcf6536dd3f111e74f58870415dd59045ec0b01f031d957c7598f1; encrypted MultiScholaR-Setup-0.9.1.exe.enc 820,295,024 bytes sha256 2f686f1237ad9d477563f6b0cc937a30919cb48271f0f3b426620035906e3079; passphrase.rsa 512 bytes sha256 b2b1ffacb90d6c59a67c983ea2010402a713adc6ba19a27c4bef82f86c2a14f2; key SPKI c8b2e9c6...4787. Upload: artifact kit282-windows-installer-encrypted (id 15692961215, 820,295,834 bytes, run 47037633723, expires 2026-12-04T06:33Z). Not downloaded. About lines: "Commit: 5319416e..." (no test-build line). e2e (Windows a and b): lipid 88, metab 190, trx 16, DIA 42, DIA limpa 86, enrichment 98, TMT/LFQ 162, all pass; figure paths pass; lifecycle pass.
(c) Linux e2e ubuntu-22.04: lipidomics-canonical now 88/0 (the earlier skip is closed), metab 190, trx 16, DIA 42, DIA limpa 86, enrichment 98, TMT/LFQ 162. Nothing uploaded by design.
(b) Verdict: WJ' 60 pass 0 fail; WL' proven (24 pass, 1 recorded); WL-5 pass; outbound case 1. Only S9 (prot_lfq) and S5.4 (three lipid/metab) refused, as expected; S6 read-backs as before (design groups_all_features on prot_lfq and trx; skip on lipid/metab; automatic on lipid_auto).
GUI-entry lanes (red step in all three): Windows (a) = (b) = same 138 keys as the 2fe37708 run, key for key; ubuntu-22.04 equals the previous Linux key set outside trx_screen; lane counts unchanged (prot_dia 15/29, limpa 14/24, tmt/lfq/fragpipe 16/21, metab and lipid 19/16, trx_screen K7 error on Windows, 16/13 on Linux). KIT-307/308/309/309b moved no stored lane reference. Nothing new.
sva 3.60.0: in the install logs of all four jobs (sva_3.60.0 package URL and install lines).
