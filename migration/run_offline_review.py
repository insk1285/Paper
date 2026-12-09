from pathlib import Path
import hashlib,json,shutil,subprocess,sys,tempfile
ROOT=Path(__file__).resolve().parents[1]
ARCHIVE=ROOT/"migration/evidence"
manifest=json.loads((ARCHIVE/"manifest.json").read_text(encoding="utf-8"))
expected=set()
for item in manifest["files"]:
    if not item["imported"]:continue
    path=ARCHIVE/item["path"]
    expected.add(item["path"])
    assert path.is_file(),str(path)
    assert path.stat().st_size==item["bytes"],str(path)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==item["sha256"],str(path)
actual={p.relative_to(ARCHIVE).as_posix() for p in ARCHIVE.rglob("*") if p.is_file()}-{"manifest.json"}
assert actual==expected and len(expected)==72 and len(manifest["source_runs"])==13
print("ARCHIVE_HASH_PASS",len(expected),len(manifest["source_runs"]),flush=True)
def source(run,name,file):return ARCHIVE/str(run)/name/file
with tempfile.TemporaryDirectory(prefix="icd-offline-") as td:
    work=Path(td)
    inputs={
        "pilot/icd_pubmed_counts.csv":source(48261013954,"icd-results","icd_pubmed_counts.csv"),
        "pilot/matched_gaps.csv":source(48261013954,"icd-results","matched_gaps.csv"),
        "questions/question_counts.csv":source(48262035004,"icd-question-results","question_counts.csv"),
        "abstracts/abstract_review.json":source(48296872962,"icd-abstract-review-pilot","abstract_review.json"),
        "integrated/integrated_review.json":source(48299731586,"icd-integrated-review","integrated_review.json"),
    }
    for name,src in inputs.items():
        dst=work/"input"/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,dst)
    subprocess.run([sys.executable,str(ROOT/"src/icd_archived_review.py")],cwd=work,check=True)
    result=json.loads((work/"results/archived_review.json").read_text())
    summary=result["summary"]
    assert summary["question_rows"]==144 and summary["technology_gaps"]==2
    assert summary["question_status"]["candidate_gap"]==2
    assert summary["validated_novelty_claims"]==0 and summary["new_literature_requests"]==0
    dest=ROOT/"migration/offline-output";dest.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(work/"results/archived_review.json",dest/"archived_review.json")
print("OFFLINE_REVIEW_PASS",flush=True)
