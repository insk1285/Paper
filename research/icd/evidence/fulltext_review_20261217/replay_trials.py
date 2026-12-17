"""Recompute candidate identities from the local clinical literature ZIP without network access."""
from pathlib import Path
import sys, io, hashlib, json, re, zipfile, csv

first={'N02':r'\b(?:iga nephropathy|iga nephritis|igan|berger.s disease)\b','G37':r'\b(?:mogad|mog[- ](?:antibody|igg|associated)|myelin oligodendrocyte glycoprotein)\b','Q99':r'\b(?:fragile[- ]x syndrome|fxs)\b'}
expanded={'N02':r'\b(?:immunoglobulin[- ]*a(?:\s*\(iga\))?[- ]*(?:nephropathy|nephritis|glomerulonephritis)|iga[- ]*(?:glomerulonephritis|nephropathy)|iga[- ]*n|berger[\u2019\x27]?s? disease)\b','G37':r'\b(?:mog[- ]?(?:ad|antibod(?:y|ies)|ab|igg|associated)|myelin[- ]oligodendrocyte[- ]glycoprotein)\b','Q99':r'\b(?:fragile[- ]x|fxs|martin.bell)\b'}
excluded={'NCT02197104','NCT02603926','NCT00584948'}  # FXTAS
def collect(raw):
    if hashlib.sha256(raw).hexdigest()!='7b59e083da6b291d828d18925bfd25f4785fc7ce3b55d970e9af2ec2ab34aa17':
        raise ValueError('Expected clinical literature archive from run 49846614973')
    hits=set()
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        for line in archive.open('trial_gap_review_queue.jsonl'):
            r=json.loads(line)
            if r['nct_id'] in excluded:
                continue
            for code in first:
                for mode,patterns in [('first',first),('expanded',expanded)]:
                    if any(re.search(patterns[code],cond,re.I) for cond in r['conditions']):
                        hits.add((code,r['nct_id'],mode))
                        break
    return hits

if __name__=='__main__':
    actual=collect(Path(sys.argv[1]).read_bytes())
    with Path(__file__).with_name('trial_candidates.tsv').open(encoding='utf-8') as f:
        expected={(r['context'],r['nct'],r['pass']) for r in csv.DictReader(f,delimiter='\t')}
    assert actual==expected, (actual-expected,expected-actual)
    print('Verified',len(actual),'clinical candidates')
