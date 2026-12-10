# ICD checkpoint recovery runbook

- Prior live run 48528566873: 882 planned, 0 attempted, outside_ncbi_window.
- Daily scheduled execution at 02:37 UTC (11:37 KST; 21:37 EST / 22:37 EDT the previous day). No live collection on PR or merge/push.
- Keep exact pinned plans (648 disease-scope baseline recovery + 234 provisional precision queries). Preserve existing 1.2 s request spacing, ET time window, source reconciliation and stop-on-source-error.
- Scheduled runs restore the most recent prior live checkpoint and verify plan digest and counts; a source_stop or source_reconciliation_required does not automatically retry. Manual dispatch requires exact latest prior live run ID and source review. Missing/expired artifacts fail closed.
- The scheduler may report success for an intentional defer/hold. Read result/summary.json; remaining > 0 is never collection complete.
- Legacy reconciliation remains mandatory before baseline collection. If the source repo cannot be independently reconciled, keep baseline held.
- Pinned plan and checkpoint artifacts have finite retention; persist verified checkpoints to durable storage before expiry. No changes to legacy repo or parallel external collectors.
