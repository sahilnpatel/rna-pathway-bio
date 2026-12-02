"""Run discovery, optional association tests and optional bounded model reviews."""
import argparse
import hashlib
import json
import os
import tempfile
from pathlib import Path

from association import associate
from discover import discover
from review import review
from study_audit import audit as audit_study

HERE = Path(__file__).resolve().parent
RNA_NAMES = {"circ": "circRNA", "mir": "miRNA", "gene": "mRNA"}


def make_packets(candidates, associations):
    """Partition complete evidence by stage so every submitted record gets reviewed."""
    records = {stage: [] for stage in ("identity", "evidence", "inference")}
    for candidate in candidates:
        ids = {name: candidate[key] for key, name in RNA_NAMES.items()}
        records["identity"].append(dict(ids, host_gene=candidate["host"], species="human"))
        for edge, field in (("circ_mir_evidence", "circ"), ("mir_gene_evidence", "target")):
            for item in candidate[edge]:
                records["evidence"].append(dict(ids, **{
                    field + "_source": item["source"], field + "_evidence": item["evidence"],
                    "cohort": item["context"],
                }))
        records["inference"].append(dict(ids, status="candidate_triplet",
            method=candidate["source_relationship"] + " / " + candidate["context_status"]))
    for row in associations.get("tests", []):
        record = {RNA_NAMES[row["left_type"]]: row["left"], RNA_NAMES[row["right_type"]]: row["right"],
                  "cohort": row["cohort"] + " / " + row["histology"], "n": row["n"],
                  "method": "within-stratum Spearman permutation; BH across all planned tests",
                  "status": row["status"]}
        for src, dest in (("rho", "r"), ("p", "p"), ("q", "q")):
            if row[src] is not None:
                record[dest] = row[src]
        records["inference"].append(record)
    # Each supervisor sees all stages for this batch. A large packet is held
    # for subdivision, never silently truncated or represented as fully reviewed.
    return {"stages": {stage: {"counts": {"batch_candidates": len(candidates),
        "records": len(rows)}, "records": rows} for stage, rows in records.items()}}


def packets(candidates, associations):
    if not candidates:
        return
    nodes = [{(key, c[key]) for key in RNA_NAMES} for c in candidates]
    tests = [t for t in associations.get("tests", []) if any(
        {(t["left_type"], t["left"]), (t["right_type"], t["right"])} <= triplet for triplet in nodes)]
    packet = make_packets(candidates, {"tests": tests})
    if (max(len(s["records"]) for s in packet["stages"].values()) > 25 or
            len(json.dumps(packet, ensure_ascii=True)) > 64000) and len(candidates) > 1:
        mid = len(candidates) // 2
        yield from packets(candidates[:mid], {"tests": tests})
        yield from packets(candidates[mid:], {"tests": tests})
    else:
        yield packet


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--circ", type=Path, default=HERE/"example-circ.csv")
    parser.add_argument("--targets", type=Path, default=HERE/"example-targets.csv")
    parser.add_argument("--expression", type=Path)
    parser.add_argument("--study-evidence", type=Path, help="Candidate-specific evidence for the nine study criteria")
    parser.add_argument("--live-review", action="store_true")
    parser.add_argument("--max-review-batches", type=int, default=1)
    parser.add_argument("--out", type=Path, default=Path("discovery-results.json"))
    args = parser.parse_args()
    inputs = {"circ": args.circ, "targets": args.targets}
    if args.expression:
        inputs["expression"] = args.expression
    if args.study_evidence:
        inputs["study_evidence"] = args.study_evidence
    if args.out.resolve() in {p.resolve() for p in inputs.values()}:
        parser.error("output path collides with input")
    report = discover(args.circ, args.targets)
    report["input_sha256"] = {name: hashlib.sha256(p.read_bytes()).hexdigest() for name,p in inputs.items()}
    candidates = report["candidates"]
    for c in candidates:
        left = {e["source"] for e in c["circ_mir_evidence"]}
        right = {e["source"] for e in c["mir_gene_evidence"]}
        c["source_relationship"] = "shared_source_record" if left & right else "cross_source_join"
    assoc = associate(candidates, args.expression) if args.expression else {"status": "no_expression_supplied"}
    report["associations"] = assoc
    evidence = json.loads(args.study_evidence.read_text()) if args.study_evidence else {}
    report["study_audit"] = audit_study(report, evidence)
    report["qualifying_candidates"] = [
        {field: row[field] for field in ("circ", "mir", "gene")}
        for row in report["study_audit"]["candidates"] if row["status"] == "pass"
    ]
    audit = {"status": "not_requested"}
    if args.live_review:
        batches = list(packets(candidates, assoc))
        audit = {"status": "held", "planned_batches": len(batches), "batches": []}
        if not batches or len(batches) > args.max_review_batches:
            audit["reason"] = "No candidates or configured batch budget exceeded"
        else:
            for number, packet in enumerate(batches, 1):
                result = review(packet)
                audit["batches"].append(dict(result, batch=number))
                if result["status"] != "reviewed":
                    break
            else:
                audit["status"] = "reviewed"
    report["review"] = audit
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=args.out.parent, mode="w", delete=False) as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")
    os.replace(f.name, args.out)
    print(f"{len(candidates)} candidate triplets; review {audit['status']}; saved {args.out}")
    return 2 if audit["status"] == "held" else 0


if __name__ == "__main__":
    raise SystemExit(main())
