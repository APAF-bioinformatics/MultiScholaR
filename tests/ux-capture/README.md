# UX capture and control test (test tooling only)

Nothing here is run by the test suite or changes the app. Runs happen on GitHub runners (branch `run-tests`).

`run-route.R <route> journey` drives one route and writes, per page and state: full-page PNGs at 1440x900 and 1366x768
(dark, the app's default), one light PNG per page, and a JSON of the page. Then per page: axe-core scan, Tab-key walk,
downloads. `run-route.R <route> early|after` is the control test in its own app sessions: every control operated before any data
(`early`) or after the journey (`after`, and `after2` in the other tab order so more is reached), into `controls.json`.
Each route and mode is its own run.

## Launch for a commit

    git worktree add /tmp/ux-launch -b ux-capture-run-<short> <commit>
    cd /tmp/ux-launch && git checkout origin/ux-capture-full-1224 -- tests/ux-capture
    git commit -m "tests: UX capture tool on <short>" && git push origin ux-capture-run-<short>
    tests/ux-capture/make-requests.sh <run-tests worktree> "$(git rev-parse HEAD)" <short>
    # in the run-tests worktree: git add .github/run-tests/requests/ux-capture-*-<short>.json, commit, push
    # results: .github/run-tests/fetch.sh ux-capture-<route>-<short>  (artifact "scripts", ux-out/)
