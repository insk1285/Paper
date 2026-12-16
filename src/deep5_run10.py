"""deep5 10-year pipeline on one PC: PubMed 2016-2025 -> PMC full text and citations -> analysis
-> validation -> author demand -> shortlist -> angles -> commit and push the summaries.

  python src/deep5_run10.py                    # run every step (each resumes where it stopped)
  python src/deep5_run10.py --wait-pid 1234    # first wait for a running collect job to end
  python src/deep5_run10.py --from analyze     # skip the download steps
  python src/deep5_run10.py --no-push          # commit nothing

Each step runs as a child process with PYTHONPATH=src; its output goes to data/deep5/run10_<step>.log.
The pipeline stops at the first failing step; rerunning resumes (every step is resumable or cheap).
Only research/icd/deep5 summaries are committed, never data/.
"""
import argparse, datetime as dt, os, subprocess, sys, time
from pathlib import Path

PY = sys.executable
LOG = Path("data/deep5")
STEPS = [
    ("collect", [["src/deep5.py", "collect"]]),                       # waits for the NCBI off-peak window
    ("pmc", [["src/deep5_pmc.py", "fulltext", "--aws-only", "--workers", "16"],  # AWS, fast
             ["src/deep5_pmc.py", "meta"]]),                          # Europe PMC, slow: run side by side
    ("pmc_extra", [["src/deep5_pmc.py", "fulltext", "--workers", "4"]]),  # open access per Europe PMC, no PubMed PMCID
    ("analyze", [["src/deep5.py", "analyze"]]),                       # all diseases + cross-disease compare
    ("validate", [["src/deep5_validate.py", "--years", "2016-2025", "--top", "15"]]),
    ("pmc_analyze", [["src/deep5_pmc.py", "analyze"]]),
    ("shortlist", [["src/deep5_shortlist.py"]]),
    ("angles", [["src/deep5_angles.py", "all", "--check", "15"]]),
]
NAMES = [s for s, _ in STEPS]


def alive(pid):
    if os.name == "nt":
        r = subprocess.run(["tasklist", "/FI", "PID eq %d" % pid, "/NH"], capture_output=True, text=True)
    else:
        r = subprocess.run(["ps", "-p", str(pid)], capture_output=True, text=True)
    return str(pid) in r.stdout


def say(*a):
    print(dt.datetime.now().strftime("%m-%d %H:%M"), *a, flush=True)


def run_step(name, cmds):
    env = dict(os.environ, PYTHONPATH="src", PYTHONUNBUFFERED="1")
    procs = []
    for i, c in enumerate(cmds):
        f = open(LOG / ("run10_%s%s.log" % (name, "_%d" % i if len(cmds) > 1 else "")), "a", encoding="utf-8")
        f.write("\n=== %s %s\n" % (dt.datetime.now().isoformat(timespec="seconds"), " ".join(c))); f.flush()
        procs.append((c, subprocess.Popen([PY, "-u"] + c, stdout=f, stderr=subprocess.STDOUT, env=env), f))
    ok = True
    for c, p, f in procs:
        rc = p.wait(); f.close()
        if rc: say("FAILED", name, " ".join(c), "exit", rc); ok = False
    return ok


def push():
    def git(*a, check=True):
        return subprocess.run(["git"] + list(a), capture_output=True, text=True, check=check)
    git("add", "research/icd/deep5")
    if not git("diff", "--cached", "--quiet", check=False).returncode:
        say("nothing to commit"); return
    msg = ["deep5 10-year run: PubMed 2016-2025, PMC full text, validation, shortlist, angles",
           "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n"
           "Claude-Session: https://claude.ai/code/session_011W3Scar9TMi2d2ePSL2jV3"]
    git("commit", "-m", msg[0], "-m", msg[1])
    git("pull", "--no-rebase", "--no-edit", "origin", "claude/project-thread-i3xzvp")
    for wait in (0, 10, 30, 60):
        time.sleep(wait)
        if not git("push", "origin", "HEAD:claude/project-thread-i3xzvp", check=False).returncode:
            say("pushed", git("rev-parse", "--short", "HEAD").stdout.strip()); return
    say("FAILED push (commit kept locally)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--wait-pid", type=int)
    ap.add_argument("--from", dest="start", choices=NAMES, default=NAMES[0])
    ap.add_argument("--no-push", action="store_true")
    a = ap.parse_args()
    LOG.mkdir(parents=True, exist_ok=True)
    if a.wait_pid:
        while alive(a.wait_pid):
            say("waiting for job", a.wait_pid); time.sleep(300)
    for name, cmds in STEPS[NAMES.index(a.start):]:
        say("start", name)
        if not run_step(name, cmds): raise SystemExit(1)
        say("done", name)
    if not a.no_push: push()
    say("pipeline complete")


if __name__ == "__main__":
    main()
