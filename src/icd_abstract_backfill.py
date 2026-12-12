"""Bounded legacy abstract backfill, sharing the existing serial EFetch budget."""
import collections as C
from icd_paper_priority import choose_pending
from icd_molecular_subtype import complete as subtype_complete

def eligible_backfill(records,holds):
    return {p for p,r in records.items() if r.get("abstract_available") and (not r.get("research_structure") or not subtype_complete(r)) and p not in holds}

def choose_mixed(index,records,unresolved,holds,groups,limit=400,first=(),discovery_groups=()):
    legacy=eligible_backfill(records,holds)
    new=set(index)-set(records)-set(unresolved)
    first_ids=list(dict.fromkeys(p for p in first if p in new or p in legacy))[:limit]
    exact={p for g in groups for p in g["pmids"]}
    priority=lambda p:(p not in exact,bool(records[p].get("research_structure")),not bool(records[p].get("limitation_term_cues")),int(p))
    old=sorted(legacy-set(first_ids),key=priority)
    first_old=sum(p in legacy for p in first_ids)
    first_new=sum(p in new for p in first_ids)
    remaining=limit-len(first_ids)
    # Reserve 20% of the full tranche for structure upgrades. If the
    # new-paper queue is exhausted, use spare capacity for legacy records.
    reserve=min(len(old),remaining,max(0,limit//5-first_old))
    reserve=max(reserve,min(len(old),remaining,max(0,remaining-(len(new)-first_new))))
    selected_old=old[:reserve]
    extra_limit=remaining-len(selected_old)
    # Dedicate at most 10% of the total PMID tranche to new subtype
    # discovery samples. Keep existing candidate statistics independent.
    discovery_ids={p for g in discovery_groups for p in g["pmids"]}
    eligible_new=new-set(first_ids);selected_discovery=[]
    queues=[C.deque(p for p in g["pmids"] if p in eligible_new) for g in discovery_groups]
    cap=min(extra_limit,max(0,limit//10-sum(p in discovery_ids and p in new for p in first_ids)))
    while len(selected_discovery)<cap:
        progressed=False
        for queue in queues:
            while queue and queue[0] not in eligible_new:queue.popleft()
            if queue and len(selected_discovery)<cap:
                p=queue.popleft();eligible_new.remove(p);selected_discovery.append(p);progressed=True
        if not progressed:break
    extra_limit-=len(selected_discovery)
    extra=[];selection={}
    if extra_limit:
        extra,selection=choose_pending(index,records|{p:{} for p in first_ids+selected_discovery if p in new},unresolved,groups,extra_limit)
    chosen=first_ids+selected_discovery+extra+selected_old
    if len(chosen)<limit:
        chosen+=old[reserve:reserve+limit-len(chosen)]
    if len(chosen)!=len(set(chosen)) or len(chosen)>limit:
        raise ValueError("mixed selection exceeded budget")
    return chosen,{"selected_pmids":len(chosen),"selected_new_pmids":sum(p in new for p in chosen),
        "selected_backfill_pmids":sum(p in legacy for p in chosen),
        "selected_exact_candidate_pmids":sum(p in exact for p in chosen),
        "recovery_first_pmids":len(first_ids),"legacy_backfill_pending_before":len(legacy),
        "reserved_subtype_discovery_pmids":len(selected_discovery),"selected_subtype_discovery_pmids":sum(p in discovery_ids for p in chosen)}

def apply_record(records,holds,record):
    p=record["pmid"]
    if p not in records:
        records[p]=record
        return
    old=records[p]
    if p not in eligible_backfill({p:old},holds):
        raise ValueError("unplanned record replacement")
    # Only add the new structure if the source abstract content is exactly
    # the same. Keep the previously obtained metadata and evidence unchanged.
    if record.get("abstract_sha256")!=old.get("abstract_sha256") or not record.get("abstract_available") or not record.get("research_structure") or not subtype_complete(record):
        holds[p]={"reason":"abstract_changed_or_unavailable_review_required",
            "prior_abstract_sha256":old.get("abstract_sha256"),
            "new_abstract_sha256":record.get("abstract_sha256"),
            "retrieved_at":record.get("retrieved_at"),"response_sha256":record.get("response_sha256")}
        return
    # Preserve an existing structure; add only the missing subtype evidence.
    structure=old.get("research_structure") or record["research_structure"]
    structure=structure|{"molecular_subtyping":record["research_structure"]["molecular_subtyping"]}
    records[p]=old|{"research_structure":structure,
        "structure_backfill_provenance":{"retrieved_at":record.get("retrieved_at"),"response_sha256":record.get("response_sha256"),"abstract_sha256":record.get("abstract_sha256")}}

def progress(records,holds):
    return {"structured_abstract_records":sum(r.get("research_structure",{}).get("status")=="section_cues_extracted" for r in records.values()),
        "legacy_abstract_backfill_pending":sum(p not in holds and r.get("abstract_available") and not r.get("research_structure") for p,r in records.items()),
        "subtype_abstract_records":sum(subtype_complete(r) for r in records.values()),
        "subtype_abstract_backfill_pending":sum(p not in holds and r.get("abstract_available") and not subtype_complete(r) for p,r in records.items()),
        "legacy_abstract_backfill_held":len(holds)}


def pending_learning(index,records,unresolved,holds,carryover=()):
    """Disjoint actionable/held states; completed metadata is not full-text learning."""
    new=set(index)-set(records)-set(unresolved)
    legacy=eligible_backfill(records,holds)
    if not isinstance(carryover,(tuple,list)) or len(carryover)!=len(set(carryover)) or not set(carryover)<=set(index):
        raise ValueError("invalid learning carryover identities")
    carried=[p for p in carryover if p in new or p in legacy]
    return {"metadata_pending_pmids":sorted(new,key=int),
        "abstract_backfill_pending_pmids":sorted(legacy,key=int),
        "carryover_pmids":carried,
        "source_review_pmids":sorted(unresolved,key=int),
        "structure_review_pmids":sorted(holds,key=int),
        "summary":{"metadata_pending":len(new),"abstract_backfill_pending":len(legacy),
            "actionable_pending":len(new)+len(legacy),"carryover_pending":len(carried),
            "source_review_hold":len(unresolved),"structure_review_hold":len(holds),
            "metadata_available":len(records),
            "metadata_with_no_abstract":sum(not r.get("abstract_available") for r in records.values()),
            "completed_current_abstract_rules":sum(bool(r.get("abstract_available")) and p not in legacy and p not in holds for p,r in records.items())}}

def choose_incremental(index,records,unresolved,holds,groups,limit=400,first=(),discovery_groups=(),carryover=(),prior_known_ids=None):
    """Mix unfinished work, new arrivals and missing abstract layers in one tranche.

    Recovery remains first; normal carryover is bounded to half the budget.
    Reserve one fifth for new arrivals when available. Existing mixed selection
    supplies the rest without re-fetching completed records or held PMIDs.
    """
    if limit<1:raise ValueError("invalid tranche limit")
    q=pending_learning(index,records,unresolved,holds,carryover)
    new=set(q["metadata_pending_pmids"]);legacy=set(q["abstract_backfill_pending_pmids"])
    old_ids=set(prior_known_ids) if prior_known_ids is not None else set(index)
    if not old_ids<=set(index):raise ValueError("prior paper index shrank")
    fresh=new-old_ids
    recovery=list(dict.fromkeys(p for p in first if p in new or p in legacy))[:limit]
    # Reserve room for fresh arrivals even when the previous tranche was cut short.
    remaining=limit-len(recovery)
    carry_limit=min(remaining,max(0,limit//2-len(recovery)))
    carried=[p for p in q["carryover_pmids"] if p not in recovery][:carry_limit]
    fresh_limit=min(remaining-len(carried),limit//5)
    fresh_ids=[]
    eligible=fresh-set(recovery)-set(carried)
    if fresh_limit and eligible:
        fresh_ids,_=choose_pending({p:index[p] for p in eligible},{},{},groups,fresh_limit)
    # Interleave prior unfinished selections and new arrivals so elapsed limits
    # do not postpone every new PMID to the end of a long tranche.
    a,b=C.deque(carried),C.deque(fresh_ids)
    prefix=list(recovery)
    while a or b:
        for _ in range(min(3,len(a))):prefix.append(a.popleft())
        if b:prefix.append(b.popleft())
    chosen,stats=choose_mixed(index,records,unresolved,holds,groups,limit,prefix,discovery_groups)
    # Keep an explicitly reviewed failed request intact. Distribute the selected
    # backfills through the rest instead of leaving them all after the new IDs.
    tail=chosen[len(recovery):]
    n=C.deque(p for p in tail if p in new);o=C.deque(p for p in tail if p in legacy)
    old_n=len(o);used=0;ordered=list(recovery)
    for i in range(len(tail)):
        if o and (not n or used*len(tail)<(i+1)*old_n):
            ordered.append(o.popleft());used+=1
        else:ordered.append(n.popleft())
    if len(ordered)!=len(set(ordered)) or set(ordered)!=set(chosen):
        raise ValueError("incremental selection lost or duplicated a PMID")
    stats.update(recovery_first_pmids=len(recovery),
        carried_selected_pmids=len(set(ordered)&set(q["carryover_pmids"])),
        reserved_fresh_pmids=len(fresh_ids),newly_indexed_selected_pmids=len(set(ordered)&fresh),
        older_metadata_selected_pmids=len(set(ordered)&(new&old_ids)),
        newly_indexed_pending_before=len(fresh),older_metadata_pending_before=len(new&old_ids),
        carryover_pending_before=len(q["carryover_pmids"]))
    return ordered,stats
