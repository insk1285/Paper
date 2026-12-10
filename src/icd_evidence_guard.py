"""Audit migrated ICD evidence packets without external requests or gate promotion."""
import argparse
import collections
import json
from pathlib import Path

PQTL_EXACT = {'pqtl', 'replication_pqtl'}
PQTL_GENERIC = {'exposure_qtl', 'target_qtl', 'replication_qtl'}

def disposition(role, item):
    source = item.get('source')
    if source == 'pQTL registry':
        if role in PQTL_EXACT:
            return 'protein_qtl_registry_only'
        if role in PQTL_GENERIC:
            return 'conditional_protein_qtl_option'
        return 'exclude_wrong_modality'
    if source == 'GEO':
        return 'generic_series_metadata_only'
    if source == 'GWAS Catalog' and item.get('status') == 'source_unavailable':
        return 'source_unavailable_not_zero'
    if source == 'Open Targets':
        return 'association_metadata_not_causal_evidence'
    return 'unverified_metadata'

def audit(packets):
    seen = set()
    counts = collections.Counter()
    rows = []
    for packet in packets:
        key = packet['code'], packet['question']
        if key in seen:
            raise ValueError(f'duplicate packet: {key}')
        seen.add(key)
        roles = set()
        for role in packet['requirements']:
            name = role['role']
            if name in roles:
                raise ValueError(f'duplicate role: {key} {name}')
            roles.add(name)
            sources = []
            for item in role.get('metadata', []):
                status = disposition(name, item)
                counts[status] += 1
                sources.append({'source': item.get('source'), 'disposition': status,
                                'verified_for_role': False, 'metadata': item})
            rows.append({'code': key[0], 'question': key[1], 'role': name,
                         'sources': sources, 'verified_for_role': False, 'status': 'hold'})
    return {'summary': {'packets': len(seen), 'roles': len(rows),
                        'metadata_dispositions': dict(counts),
                        'verified_roles': 0, 'validated_novelty_claims': 0,
                        'new_literature_requests': 0}, 'roles': rows}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    result = audit(json.loads(args.input.read_text(encoding='utf-8'))['review_packets'])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print('EVIDENCE_GUARD_SUMMARY', json.dumps(result['summary']))

if __name__ == '__main__':
    main()
