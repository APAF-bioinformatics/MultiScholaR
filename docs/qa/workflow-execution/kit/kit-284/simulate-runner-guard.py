#!/usr/bin/env python3
"""KIT-284 version of the KIT-282 simulation: also asserts that no expression is left in any script after substitution.

Run the plan job's `run:` blocks of distributable.yml the way a runner does (stdlib only).

GitHub replaces every ${{ ... }} expression in a `run:` text before the shell sees it. This script does the same
with the mapping below, then runs the "No cache and no upload" guard (bash --noprofile --norc -eo pipefail) on the
ORIGINAL file. Usage: simulate-runner-guard.py [workflow-file]   (default: .github/workflows/distributable.yml)
Prints one line per case: expected result, actual result.
"""
import os, re, subprocess, sys, tempfile

MAPPING = {
    "runner.temp": "/home/runner/work/_temp",
    "github.event_name": "workflow_dispatch",
    "github.event.head_commit.message": "",
    "github.ref": "refs/heads/v0.9-staging",
    "inputs.stage": "full",
    "inputs.platform": "windows",
    "inputs.parity_request": "",
    "inputs.encrypt_windows_installer": "false",
    "inputs.journey_request": "wl-example",
}
EXPR = re.compile(r"\$\{\{\s*(.*?)\s*\}\}")


def env_block(text):
    values, inside = {}, False
    for line in text.splitlines():
        if re.match(r"^env:\s*$", line):
            inside = True
        elif inside and re.match(r"^\S", line):
            break
        elif inside:
            m = re.match(r'^  ([A-Za-z_]+): "?(.*?)"?\s*$', line)
            if m and not m.group(2).startswith("#"):
                values[m.group(1)] = m.group(2)
    return values


def substitute(script, env):
    def one(m):
        e = m.group(1)
        if e in MAPPING:
            return MAPPING[e]
        if e.startswith("env.") and e[4:] in env:
            return env[e[4:]]
        raise SystemExit("unmapped expression in a run block: ${{ %s }}" % e)
    return EXPR.sub(one, script)


def plan_run_blocks(text):
    """The `run: |` blocks of the plan job, with the name of the step they belong to."""
    lines = text.splitlines()
    start = lines.index("  plan:")
    end = next(i for i in range(start + 1, len(lines)) if re.match(r"^  [a-z0-9_-]+:\s*$", lines[i]))
    out, i, name = [], start, ""
    while i < end:
        m = re.match(r"^      - (name|id|uses): ?(.*)$", lines[i])
        if m:
            name = m.group(2).strip('"') if m.group(1) == "name" else ""
        if re.match(r"^        run: \|\s*$", lines[i]):
            body = []
            i += 1
            while i < end and (lines[i].startswith("          ") or lines[i] == ""):
                body.append(lines[i][10:])
                i += 1
            out.append((name, "\n".join(body) + "\n"))
            continue
        i += 1
    return out


def guard_result(text):
    """Run the guard step on the file text; return (exit code, last output line)."""
    env = env_block(text)
    blocks = [b for b in plan_run_blocks(text) if b[0].startswith("No cache and no upload")]
    assert len(blocks) == 1, "the guard step was not found"
    # the substitution must be total, and the guard's own text must not hold an expression opening (only the file may)
    for name, body in plan_run_blocks(text):
        assert "${{" not in substitute(body, env), "an expression is left in the run text of: " + name
    assert "${{" not in blocks[0][1], "the guard's run text contains an expression opening: write the string from parts"
    script = substitute(blocks[0][1], env)
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(os.path.join(d, ".github", "workflows"))
        with open(os.path.join(d, ".github", "workflows", "distributable.yml"), "w") as f:
            f.write(text)
        r = subprocess.run(["bash", "--noprofile", "--norc", "-eo", "pipefail", "-c", script], cwd=d,
                           capture_output=True, text=True)
    lines = (r.stdout + r.stderr).strip().splitlines()
    return r.returncode, (lines[-1] if lines else "")[:150]


def mutate(text, old, new):
    assert text.count(old) == 1, "variant anchor not found once: " + old[:50]
    return text.replace(old, new)


def move_journey_upload_to_linux(text):
    start = text.index("      - name: journey-results\n")
    end = text.index("      - name: Results\n", start)
    block = text[start:end]
    text = text[:start] + text[end:]
    first_results = text.index("      - name: Results\n")  # the linux job's
    return text[:first_results] + block + text[first_results:]


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else ".github/workflows/distributable.yml"
    base = open(path).read()
    jret = "          retention-days: 30\n          if-no-files-found: error\n          path: journey-out/"
    jpath = "          path: journey-out/"
    jcond_tail = "steps.journey-upload-check.outcome == 'success' }}\n        uses"
    kret = "          retention-days: 1\n          compression-level: 0"
    kpath = "          path: ${{ runner.temp }}/k282-encrypted"
    cases = [
        ("as given", "pass", base),
        # KIT-284 variants
        ("journey retention removed", "fail", mutate(base, jret, jret.replace("          retention-days: 30\n", ""))),
        ("journey retention 14", "fail", mutate(base, jret, jret.replace("days: 30", "days: 14"))),
        ("journey retention 90", "fail", mutate(base, jret, jret.replace("days: 30", "days: 90"))),
        ("journey path the workspace", "fail", mutate(base, jpath, "          path: ${{ github.workspace }}")),
        ("journey path runner.temp", "fail", mutate(base, jpath, "          path: ${{ runner.temp }}")),
        ("journey path the app folder", "fail", mutate(base, jpath, "          path: ${{ env.LOCALAPPDATA }}/Programs/MultiScholaR")),
        ("journey path journey-out (no slash)", "fail", mutate(base, jpath, "          path: journey-out")),
        ("journey path dot", "fail", mutate(base, jpath, "          path: .")),
        ("journey stage condition dropped", "fail", mutate(base, "needs.plan.outputs.stage == 'journey' && steps.journey-check.outcome == 'success' && steps.journey-upload-check", "steps.journey-check.outcome == 'success' && steps.journey-upload-check")),
        ("journey-check clause dropped", "fail", mutate(base, "&& steps.journey-check.outcome == 'success' && steps.journey-upload-check.outcome == 'success' }}\n        uses", "&& steps.journey-upload-check.outcome == 'success' }}\n        uses")),
        ("journey-upload-check clause dropped", "fail", mutate(base, " && steps.journey-upload-check.outcome == 'success' }}\n        uses", " }}\n        uses")),
        ("journey || true", "fail", mutate(base, jcond_tail, "steps.journey-upload-check.outcome == 'success' || true }}\n        uses")),
        ("a sixth upload", "fail", base + "      - uses: actions/upload-artifact@v4\n"),
        ("journey upload moved to the linux job", "fail", move_journey_upload_to_linux(base)),
        ("journey step renamed", "fail", mutate(base, "      - name: journey-results\n", "      - name: journey-more\n")),
        # KIT-282 variants (still failing)
        ("k282 retention removed", "fail", mutate(base, kret, "          compression-level: 0")),
        ("k282 retention 14", "fail", mutate(base, kret, kret.replace("days: 1", "days: 14"))),
        ("k282 retention 90", "fail", mutate(base, kret, kret.replace("days: 1", "days: 90"))),
        ("k282 path packaging/electron/dist", "fail", mutate(base, kpath, "          path: packaging/electron/dist")),
        ("k282 path runner.temp", "fail", mutate(base, kpath, "          path: ${{ runner.temp }}")),
        ("k282 key pin changed", "fail", mutate(base, "if ($fp -ne 'c8b2", "if ($fp -ne 'c8b3")),
        ("k282 || true on the condition", "fail", mutate(base, "steps.e2e.outcome == 'success' }}\n        uses", "steps.e2e.outcome == 'success' || true }}\n        uses")),
        ("k282 lifecycle clause dropped", "fail", mutate(base, " && steps.lifecycle.outcome == 'success' && steps.e2e", " && steps.e2e")),
        # the substitution defect of 2026-11-30 put back: the simulation must catch it
        ("the old contiguous expression put back", "error", mutate(base, '"path: $" "{{ runner.temp }}/k282-encrypted"', '"path: ${{ runner.temp }}/k282-encrypted"')),
    ]
    bad = 0
    for name, expected, text in cases:
        try:
            code, last = guard_result(text)
            actual = "pass" if code == 0 else "fail"
        except AssertionError as e:
            actual, last = "error", str(e)[:100]
        if name == "as given":
            print("GUARD ON THE GIVEN FILE: %s: %s" % (actual, last))
            bad += actual != "pass"
            continue
        flag = "" if actual == expected else "  <-- UNEXPECTED"
        bad += actual != expected
        print("%-42s expected %s, got %s%s" % (name, expected, actual, flag))
    sys.exit(1 if bad else 0)


main()
