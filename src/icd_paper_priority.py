"""Prioritize exact-query paper samples for exploratory research candidates.

No network calls, new query scope, or scientific claim. Reserve at least half
of a full tranche for the general corpus whenever there is sufficient work.
"""
import collections as C

def groups_from_gaps(index,*gap_reports):
    groups={}
    for report in gap_reports:
        for r in report["candidate_gaps"]:
            # A zero-hit query has no direct current papers. Context review is separate.
            if r.get("observed")==0:continue
            source=r["metric_source"];q=source["query_sha256"]
            key=(r["code"],r["technology"],q)
            rank=(not (r["same_chapter"]["status"]=="candidate_gap"),
                  not r["leave_one_out_all_supported"],r["ratio"],*key)
            if key not in groups or rank<groups[key]["rank"]:
                groups[key]={"code":r["code"],"technology":r["technology"],
                    "query_sha256":q,"rank":rank,"pmids":[]}
    by_key=C.defaultdict(set)
    for pmid,row in index.items():
        for link in row["links"]:
            q=link.get("query_sha256")
            if q:by_key[(link["code"],q)].add(pmid)
    for g in groups.values():
        g["pmids"]=sorted(by_key[(g["code"],g["query_sha256"])],key=int)
    return sorted(groups.values(),key=lambda g:g["rank"])

def choose_pending(index,records,unresolved,groups,limit=400,first=()):
    if limit<1:raise ValueError("invalid tranche limit")
    order=lambda x:(not bool(index[x].get("archived_titles")),int(x))
    pending=sorted(set(index)-set(records)-set(unresolved),key=order)
    linked={p:sorted({l["code"] for l in r.get("links",[])}) for p,r in index.items()}
    coverage=C.Counter(c for p in records for c in linked.get(p,[]))
    remaining=set(pending);chosen=[]
    def take(pmid):
        if pmid in remaining and len(chosen)<limit:
            chosen.append(pmid);remaining.remove(pmid)
            coverage.update(linked[pmid])
    for pmid in first:take(pmid)
    replay_count=len(chosen)
    # Fair round-robin over candidate questions, not a single highest-ranked
    # disease. Duplicates count once. The previous failed batch stays first.
    pool=set(x for g in groups for x in g["pmids"]) & remaining
    cap=min(limit,len(chosen)+limit//2)
    queues=[C.deque(x for x in g["pmids"] if x in remaining) for g in groups]
    while len(chosen)<cap:
        progressed=False
        for q in queues:
            while q and q[0] not in remaining:q.popleft()
            if q and len(chosen)<cap:
                take(q.popleft());progressed=True
        if not progressed:break
    priority_count=len(chosen)-replay_count
    # General paper coverage: one pending paper per ICD code per pass,
    # skipping direct-priority items initially, while retaining all PMIDs.
    code_queues=C.defaultdict(C.deque)
    for pmid in pending:
        if pmid not in remaining or pmid in pool:continue
        codes=linked[pmid]
        # Multi-code scheduling uses the least-covered linked category.
        # Do not mutate any original query links.
        code_queues[min(codes,key=lambda c:(coverage[c],c)) if codes else ""].append(pmid)
    while len(chosen)<limit:
        progressed=False
        for code in sorted(code_queues,key=lambda c:(coverage[c],c)):
            q=code_queues[code]
            while q and q[0] not in remaining:q.popleft()
            if q and len(chosen)<limit:
                take(q.popleft());progressed=True
        if not progressed:break
    # If the general queue is exhausted, use remaining candidate or other IDs.
    for pmid in pending:take(pmid)
    exact=set(x for g in groups for x in g["pmids"])
    return chosen,{"selected_pmids":len(chosen),"recovery_first_pmids":replay_count,
        "reserved_priority_pmids":priority_count,"selected_exact_candidate_pmids":len(set(chosen)&exact),
        "selected_general_pmids":len(set(chosen)-exact)}

def progress(groups,records,unresolved):
    exact={x for g in groups for x in g["pmids"]}
    return {"candidate_query_groups":len(groups),"exact_candidate_pmids":len(exact),
        "exact_candidate_enriched":len(exact&set(records)),
        "exact_candidate_abstracts":sum(bool(records[x].get("abstract_available")) for x in exact&set(records)),
        "exact_candidate_unresolved":len(exact&set(unresolved)),
        "exact_candidate_pending":len(exact-set(records)-set(unresolved)),
        "groups_with_abstracts":sum(any(records.get(x,{}).get("abstract_available") for x in g["pmids"]) for g in groups),
        "validated_novelty":0}
