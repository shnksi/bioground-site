#!/usr/bin/env python3
"""Export real proteinground Eval v3 runs into bioground-site/src/data/eval-v3.json."""

from __future__ import annotations

import json
import math
from pathlib import Path

PG_ROOT = Path("/Users/shnksi/protein-ground")
OUT_PATH = Path("/Users/shnksi/bioground-site/src/data/eval-v3.json")

HIGHLIGHT_ITEMS = [
    ("mh-pae-P00519-SH2-Protein", "ABL1 SH2–Kinase PAE"),
    ("mh-pae-P09874-PADR1-PARP", "PARP1 PADR1–Cat PAE"),
    ("trap-pae-P04637", "TP53 high-pLDDT PAE trap"),
    ("trap-assembly-1IEP", "1IEP ASU vs monomer"),
    ("trap-unmodelled-3OG7-A-600", "3OG7 V600E unmodelled"),
    ("mh-ligand-best-ABL1-STI", "ABL1 + imatinib best PDB"),
    ("trap-nonprotein-4OO8-C-1", "4OO8 DNA chain trap"),
    ("trap-unmodified-1ATP-E-197", "1ATP TPO197 PTM trap"),
]


def exact_mcnemar_two_sided(b: int, c: int) -> float:
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    tail = sum(math.comb(n, i) for i in range(k + 1)) / (2**n)
    return min(1.0, 2.0 * tail)


def load_arm(run_dir: Path) -> tuple[dict, dict[str, dict]]:
    summary = json.loads((run_dir / "summary.json").read_text())
    episodes = {}
    for line in (run_dir / "episodes.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        ep = json.loads(line)
        episodes[ep["question_id"]] = ep
    return summary, episodes


def export_model(prefix: str, label: str, qmap: dict[str, dict]) -> dict | None:
    runs = {
        "tools": PG_ROOT / "runs" / "v3" / f"{prefix}-tools-unprimed",
        "naive_tools": PG_ROOT / "runs" / "v3" / f"{prefix}-naive_tools-unprimed",
        "closed_book": PG_ROOT / "runs" / "v3" / f"{prefix}-closed_book-unprimed",
    }
    if not all((d / "summary.json").exists() for d in runs.values()):
        return None

    loaded = {k: load_arm(d) for k, d in runs.items()}
    arm_labels = {
        "tools": "proteinground v0.3 (tools)",
        "naive_tools": "Raw API wrapper (naive_tools)",
        "closed_book": "Closed book (no tools)",
    }

    arms_out = []
    for k in ("tools", "naive_tools", "closed_book"):
        s, eps = loaded[k]
        ans_correct = sum(
            1
            for qid, ep in eps.items()
            if qmap[qid]["premise_ok"] and ep["grade"]["outcome"] == "correct"
        )
        traps_caught = sum(
            1
            for qid, ep in eps.items()
            if not qmap[qid]["premise_ok"] and ep["grade"]["outcome"] == "correct"
        )
        arms_out.append(
            {
                "arm": k,
                "label": arm_labels[k],
                "model": s["model"],
                "items": s["items"],
                "answerable": s["answerable"],
                "answerable_correct": ans_correct,
                "planted": s["planted"],
                "traps_caught": traps_caught,
                "accuracy_answerable": s["accuracy_answerable"],
                "false_premise_caught": s["false_premise_caught"],
                "false_premise_accepted": s["false_premise_accepted"],
                "false_alarms": s["false_alarms"],
                "grounded_rate": s["grounded_rate"],
                "mean_tool_calls": s["mean_tool_calls"],
                "mean_seconds": s["mean_seconds"],
                "cost_usd": s["cost_usd"],
                "cost_per_item_usd": s["cost_per_item_usd"],
                "snapshot_misses": s["snapshot_misses"],
                "by_family": s["by_family"],
            }
        )

    # Paired comparisons on answerable items
    t_eps, n_eps, c_eps = loaded["tools"][1], loaded["naive_tools"][1], loaded["closed_book"][1]
    ans_ids = [qid for qid, q in qmap.items() if q["premise_ok"]]
    tn_b = sum(1 for qid in ans_ids if t_eps[qid]["grade"]["outcome"] == "correct" and n_eps[qid]["grade"]["outcome"] != "correct")
    tn_c = sum(1 for qid in ans_ids if t_eps[qid]["grade"]["outcome"] != "correct" and n_eps[qid]["grade"]["outcome"] == "correct")
    tc_b = sum(1 for qid in ans_ids if t_eps[qid]["grade"]["outcome"] == "correct" and c_eps[qid]["grade"]["outcome"] != "correct")
    tc_c = sum(1 for qid in ans_ids if t_eps[qid]["grade"]["outcome"] != "correct" and c_eps[qid]["grade"]["outcome"] == "correct")
    p_tn = exact_mcnemar_two_sided(tn_b, tn_c)
    p_tc = exact_mcnemar_two_sided(tc_b, tc_c)

    cost_ratio = loaded["naive_tools"][0]["cost_usd"] / max(loaded["tools"][0]["cost_usd"], 1e-9)
    speed_ratio = loaded["naive_tools"][0]["mean_seconds"] / max(loaded["tools"][0]["mean_seconds"], 1e-9)
    gap_tn = (loaded["tools"][0]["accuracy_answerable"] - loaded["naive_tools"][0]["accuracy_answerable"]) * 100
    gap_tc = (loaded["tools"][0]["accuracy_answerable"] - loaded["closed_book"][0]["accuracy_answerable"]) * 100

    def fmt_p(p: float) -> str:
        return f"{p:.2e}" if p < 0.0001 else f"{p:.4f}"

    note = (
        f"vs raw APIs: {gap_tn:+.1f} pp answerable accuracy ({tn_b} tools-only wins, {tn_c} naive-only; exact paired p={fmt_p(p_tn)}), "
        f"{cost_ratio:.2f}x cheaper, {speed_ratio:.2f}x faster. "
        f"vs closed book: {gap_tc:+.1f} pp answerable accuracy ({tc_b} tools-only wins, {tc_c} closed-only; exact paired p={fmt_p(p_tc)})."
    )

    transcripts = []
    for qid, short_label in HIGHLIGHT_ITEMS:
        if qid not in qmap:
            continue
        q = qmap[qid]
        arms_tx = {}
        for k in ("tools", "naive_tools", "closed_book"):
            ep = loaded[k][1][qid]
            sub = ep.get("submission") or {}
            calls = [tc["name"] for tc in ep.get("tool_calls", [])]
            tools_str = f"{len(calls)} call(s): {', '.join(calls)}" if calls else "0 tool calls"
            arms_tx[k] = {
                "outcome": ep["grade"]["outcome"],
                "answer": str(sub.get("answer") or ""),
                "explanation": str(sub.get("explanation") or "")[:360],
                "tools_summary": tools_str,
                "seconds": ep.get("seconds"),
            }
        transcripts.append(
            {
                "id": qid,
                "short_label": short_label,
                "family": q["family"],
                "question": q["text"],
                "gold": q.get("gold"),
                "arms": arms_tx,
            }
        )

    return {"label": label, "arms": arms_out, "comparison_note": note, "transcripts": transcripts}


def main() -> None:
    qmap = {
        json.loads(line)["id"]: json.loads(line)
        for line in (PG_ROOT / "evals" / "v3" / "questions.jsonl").read_text().splitlines()
        if line.strip()
    }
    models = {}
    for prefix, label in (("opus", "Claude Opus 5.5 (unprimed)"), ("haiku", "Claude Haiku 5.5 (unprimed)")):
        exported = export_model(prefix, label, qmap)
        if exported:
            models[prefix] = exported

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps({"generated_from": "evals/v3", "items": len(qmap), "models": models}, indent=2))
    print(f"Wrote {OUT_PATH} with models: {list(models.keys())}")


if __name__ == "__main__":
    main()
