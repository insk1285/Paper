"""Chapter-balanced complete disease query bundles, no change in query inventory."""
import collections as C
def order_method_bundles(pending,all_rows,records,chapters):
    groups=C.defaultdict(list)
    for r in pending:groups[r["code"]].append(r)
    complete=C.Counter(r["code"] for r in all_rows if r["query_sha256"] in records and any(a.startswith("precision:tech_") or a.startswith("question:") and a!="question:recent_total" for a in r["metrics"]))
    def row_rank(r):
        m=r["metrics"]
        return (0 if "precision:tech_clinical_trial" in m else 1 if any(a.startswith("precision:tech_") for a in m) else 2,r["query"])
    # Finish a partially collected code before starting more code bundles.
    partial=sorted((c for c in groups if complete[c]),key=lambda c:(-complete[c],c))
    result=[]
    for c in partial:result.extend(sorted(groups.pop(c),key=row_rank))
    by=C.defaultdict(list)
    for c in groups:by[chapters[c]].append(c)
    queues={ch:C.deque(sorted(cs)) for ch,cs in by.items()}
    # Four codes per chapter per pass offers within-chapter comparators,
    # without consuming an entire tranche on one very large chapter.
    while queues:
        for ch in sorted(list(queues)):
            q=queues[ch]
            for _ in range(min(4,len(q))):
                c=q.popleft();result.extend(sorted(groups[c],key=row_rank))
            if not q:del queues[ch]
    if len(result)!=len(pending) or {r["query_sha256"] for r in result}!={r["query_sha256"] for r in pending}:raise ValueError("query ordering changed inventory")
    return result
