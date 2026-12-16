"""deep5 10-year pipeline on one PC: PubMed 2016-2026 -> PMC full text and citations -> analysis
-> validation -> author demand -> shortlist -> angles -> commit and push the summaries.

  python src/deep5_run10.py                    # run every step (each resumes where it stopped)
  python src/deep5_run10.py --wait-pid 1234    # first wait for a running collect job to end
  python src/deep5_run10.py --from analyze     # skip the download steps
  python src/deep5_run10.py --no-push          # commit nothing

Each step runs as a child process with PYTHONPATH=src; its output goes to data/deep5/run10_<step>.log.
The pipeline stops at the first failing step; rerunning resumes (every step is resumable or cheap).
Only research/icd/deep5 summaries are committed, never data/.
Europe PMC meta runs in the background from the pmc step; the main results are pushed without waiting for it,
and the late steps (pmc_extra, pmc_analyze_late, shortlist_late) run and push again once it ends.
"""
import argparse, datetime as dt, os, subprocess, sys, time
from pathlib import Path

PY = sys.executable
LOG = Path("data/deep5")
STEPS = [
    ("collect", [["src/deep5.py", "collect"]]),                       # waits for the NCBI off-peak window
    ("pmc", [["src/deep5_pmc.py", "fulltext", "--aws-only", "--workers", "16"]]),  # AWS, fast
    ("analyze", [["src/deep5.py", "analyze"]]),                       # all diseases + cross-disease compare
    ("validate", [["src/deep5_validate.py", "--years", "2016-2026", "--top", "15"]]),
    ("pmc_analyze", [["src/deep5_pmc.py", "analyze"]]),
    ("shortlist", [["src/deep5_shortlist.py"]]),
    ("angles", [["src/deep5_angles.py", "all", "--check", "15"]]),
]
# Europe PMC meta (citations, open-access flags) can take a day or more for 10 years of papers, so it runs in
# the background from the start of the pmc step and the main results are pushed without it. Once it ends,
# the late steps add the open-access papers without a PubMed PMCID and redo the PMC analysis, then push again.
META = ["src/deep5_pmc.py", "meta"]
LATE = [
    ("pmc_extra", [["src/deep5_pmc.py", "fulltext", "--workers", "4"]]),  # open access per Europe PMC, no PubMed PMCID
    ("pmc_analyze_late", [["src/deep5_pmc.py", "analyze"]]),
    ("shortlist_late", [["src/deep5_shortlist.py"]]),
]
NAMES = [s for s, _ in STEPS] + [s for s, _ in LATE]


def alive(pid):
    if os.name == "nt":
        r = subprocess.run(["tasklist", "/FI", "PID eq %d" % pid, "/NH"], capture_output=True, text=True)
    else:
        r = subprocess.run(["ps", "-p", str(pid)], capture_output=True, text=True)
    return str(pid) in r.stdout


def say(*a):
    print(dt.datetime.now().strftime("%m-%d %H:%M"), *a, flush=True)


ENV = dict(os.environ, PYTHONPATH="src", PYTHONUNBUFFERED="1")


def start_meta():
    f = open(LOG / "run10_meta.log", "a", encoding="utf-8")
    f.write("\n=== %s %s\n" % (dt.datetime.now().isoformat(timespec="seconds"), " ".join(META))); f.flush()
    return subprocess.Popen([PY, "-u"] + META, stdout=f, stderr=subprocess.STDOUT, env=ENV)


def run_step(name, cmds):
    env = ENV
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
    msg = ["deep5 10-year run: PubMed 2016-2026, PMC full text, validation, shortlist, angles",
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
    ap.add_argument("--no-meta", action="store_true", help="skip Europe PMC meta and the late steps")
    a = ap.parse_args()
    LOG.mkdir(parents=True, exist_ok=True)
    if a.wait_pid:
        while alive(a.wait_pid):
            say("waiting for job", a.wait_pid); time.sleep(300)
    main_names = [n for n, _ in STEPS]
    meta = None
    if a.start in main_names:
        for name, cmds in STEPS[main_names.index(a.start):]:
            if name == "pmc" and not a.no_meta:
                meta = start_meta(); say("meta started in background, pid", meta.pid)
            say("start", name)
            ok = run_step(name, cmds)
            for retry in range(5 if name == "collect" else 0):  # collect resumes; NCBI drops are transient
                if ok: break
                say("retrying", name, "in 5 min"); time.sleep(300); ok = run_step(name, cmds)
            if not ok: raise SystemExit(1)
            say("done", name)
        if not a.no_push: push()
        say("main results complete")
    if a.no_meta: return
    if meta is None:
        meta = start_meta(); say("meta started, pid", meta.pid)
    while meta.poll() is None:
        say("waiting for Europe PMC meta, pid", meta.pid); time.sleep(1800)
    if meta.returncode: say("FAILED meta exit", meta.returncode); raise SystemExit(1)
    late = LATE[[n for n, _ in LATE].index(a.start):] if a.start not in main_names else LATE
    for name, cmds in late:
        say("start", name)
        if not run_step(name, cmds): raise SystemExit(1)
        say("done", name)
    if not a.no_push: push()
    say("pipeline complete")


if __name__ == "__main__":
    main()
