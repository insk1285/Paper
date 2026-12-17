"""Check frozen review tables against the source questions. Run inside the Paper checkout."""
import csv
import json
import re
from pathlib import Path

here = Path(__file__).resolve().parent
repo = here.parents[3]

def read(p):
    return json.loads(p.read_bytes())

def validate():
    inventory = read(here.parent / 'level1_learning_batch21/question_inventory.json')
    questions = {q['id']: q for q in inventory['questions'] if 'conditional' in q['effective_decision']}
    linked = read(here / 'citations.json')
    assert len(linked) == len(questions) == 22
    assert {q['id'] for q in linked} == questions.keys()
    for q in linked:
        orig = questions[q['id']]
        assert q['codes'] == orig['codes'] and q['source'] == orig['source']
        data = read(repo / orig['source'])
        row, = [v for v in data.get('questions', data['dossiers']) if v['id'] == q['id']]
        source = {s['id']:s['url'] for s in data['sources']}
        expected = [(k,source[k]) for k in row.get('evidence_ids',row.get('source_ids'))]
        assert expected == [(r['source_id'],r['url']) for r in q['refs']]
        for r in q['refs']:
            if r['checkpoint_pmid'] and r['key'].isdigit():
                assert r['checkpoint_pmid'] == r['key']
    refs = [r for q in linked for r in q['refs']]
    assert (len(refs), len({r['url'] for r in refs})) == (120,119)
    assert sum(r['checkpoint_pmid'] is not None for r in refs) == 8
    assert sum(not q['atlas_literature_candidates'] for q in linked) == 14
    papers = read(here / 'passages.json')
    assert len(papers) == len({p['pmid'] for p in papers}) == 8
    for p in papers:
        assert p['context'] in questions[p['question_id']]['codes']
        assert re.fullmatch('[a-f0-9]{64}',p['xml']) and p['locators']
        assert p['direct_validation'] is False
    with (here / 'trial_candidates.tsv').open(encoding='utf-8') as f:
        trials = list(csv.DictReader(f,delimiter='\t'))
    assert len(trials) == len({r['nct'] for r in trials}) == 288
    for r in trials:
        assert re.fullmatch('NCT[0-9]{8}',r['nct']) and r['url'].endswith('/'+r['nct'])
        assert r['context'] not in r['original_codes'].split(',')
    for code,n,posted,empty in [('N02',206,29,192),('G37',11,0,5),('Q99',71,22,64)]:
        group = [r for r in trials if r['context']==code]
        assert (len(group),sum(int(r['posted']) for r in group),sum(r['original_codes']=='-' for r in group)) == (n,posted,empty)
    assert sum(r['pass']=='expanded' for r in trials)==30
    print('OK: 22 questions, 120 citation edges, 8 passage reviews, 288 candidate trials')

if __name__=='__main__':
    validate()
