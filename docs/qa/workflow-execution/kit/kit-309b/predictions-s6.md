# KIT-309b S6 predictions (AUDIT-KIT-309 section 6), committed before the run
Change: limpa log line worded per VAL-535; NEWS:92 limpa clause separated; kit204 gains a dpcDE saved-path case. Base: staging dfadf9c6 plus the head's test files (kit204, kit309). Ceiling 5 core-h.
- test-kit204: head 89+ pass; base fails by value in the new limpa case (old wording).
- test-kit309-lipid-metab-app-route: same on both sides (171/0).
- test-module-ci-prot-da, test-prot-da-render-direct-shared, test-lipid-02ab, test-lipid-02b, test-metab-02aa (both files), test-workflow-omics-application-reads, test-kit308: same. No test pins the limpa log line (grep).
- R CMD check: 0/3/3 both sides, identical.
- Correction recorded (S6-04): run 47031413294 DID run R-02 despite the "NOT RUN" commit message of 73aa4a76; and the R-01 base prediction (kit204 fails on base) missed: the saved-results code was already right, kit204 was 89/89 same.
