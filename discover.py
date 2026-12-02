"""Join human circRNA and mRNA interaction records through exact mature miRNA arms.

Rows must use pre-normalized identifiers in one namespace/build for each circRNA.
Symbol syntax is checked locally. Providers must resolve HGNC aliases before import.
Junction IDs use 0-based half-open coordinates (start < end).
"""
import csv
import re
from collections import defaultdict
from pathlib import Path

CIRC_FIELDS = {"circ", "host", "mir", "evidence", "context", "source"}
TARGET_FIELDS = {"mir", "gene", "evidence", "context", "source"}
CIRCBASE = re.compile(r"hsa_circ_[0-9]{7}")
JUNCTION = re.compile(r"GRCh(37|38):chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M):([0-9]+)-([0-9]+):[+-]")
MATURE_ARM = re.compile(r"hsa-(?:miR|let)-[0-9]+[a-z]*(?:-[0-9]+[a-z]*)*-[35]p")
SYMBOL = re.compile(r"[A-Z0-9]+(?:[-.][A-Z0-9]+)*")
EVIDENCE = {"predicted", "experimental", "curated"}
UNKNOWN = {"unknown", "unspecified", "pan-cancer", "any", "general", "unreported", "not specified", "unspecified human"}
EXCLUDED_SYMBOLS = {"FNDC3B", "MCM5"}
EXCLUDED_MIR = "hsa-miR-885-3p"


def valid_circ(value):
    junction = JUNCTION.fullmatch(value)
    return bool(CIRCBASE.fullmatch(value) or
                (junction and int(junction[2]) < int(junction[3])))


def read_edges(path, circ_side):
    fields = CIRC_FIELDS if circ_side else TARGET_FIELDS
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        if set(reader.fieldnames or []) != fields or len(reader.fieldnames) != len(fields):
            raise ValueError(f"{path}: expected columns {', '.join(sorted(fields))}")
        for row in reader:
            location = f"{path}, line {reader.line_num}"
            if set(row) != fields or any(v is None or not v.strip() for v in row.values()):
                raise ValueError(f"{location}: missing, blank, or extra field")
            row = {key: value.strip() for key, value in row.items()}
            if not MATURE_ARM.fullmatch(row["mir"]):
                raise ValueError(f"{location}: use an arm-specific mature human miRNA ID")
            symbol = row["host" if circ_side else "gene"]
            if not SYMBOL.fullmatch(symbol) or not any(ch.isalpha() for ch in symbol):
                raise ValueError(f"{location}: invalid gene symbol {symbol!r}")
            if circ_side and not valid_circ(row["circ"]):
                raise ValueError(f"{location}: invalid circBase ID or stranded junction")
            if row["evidence"] not in EVIDENCE:
                raise ValueError(f"{location}: unknown evidence type {row['evidence']!r}")
            yield row


def annotations(records):
    return [dict(zip(("evidence", "context", "source"), record)) for record in sorted(records)]


def contexts(records):
    return {context.casefold() for _, context, _ in records} - UNKNOWN


def discover(circ_path, target_path):
    """Return all distinct connected triplets with source-level evidence on each edge."""
    hosts = {}
    circ_edges = defaultdict(set)
    targets = defaultdict(lambda: defaultdict(set))
    excluded = {"circ": 0, "target": 0}
    for row in read_edges(circ_path, True):
        circ, host, mir = row["circ"], row["host"], row["mir"]
        if hosts.setdefault(circ, host) != host:
            raise ValueError(f"{circ} is assigned conflicting host symbols")
        if host in EXCLUDED_SYMBOLS or mir == EXCLUDED_MIR:
            excluded["circ"] += 1
            continue
        circ_edges[circ, mir].add((row["evidence"], row["context"], row["source"]))
    for row in read_edges(target_path, False):
        gene, mir = row["gene"], row["mir"]
        if gene in EXCLUDED_SYMBOLS or mir == EXCLUDED_MIR:
            excluded["target"] += 1
            continue
        targets[mir][gene].add((row["evidence"], row["context"], row["source"]))

    candidates = []
    for (circ, mir), left in sorted(circ_edges.items()):
        for gene, right in sorted(targets.get(mir, {}).items()):
            left_context, right_context = contexts(left), contexts(right)
            shared = sorted(left_context & right_context)
            context_status = "unresolved"
            if shared:
                context_status = "shared"
            elif left_context and right_context:
                context_status = "cross_context"
            candidates.append({
                "circ": circ, "host": hosts[circ], "mir": mir, "gene": gene,
                "circ_mir_evidence": annotations(left),
                "mir_gene_evidence": annotations(right),
                "shared_contexts": shared, "context_status": context_status,
                "claim": "candidate_triplet",
            })
    return {"candidates": candidates, "excluded_rows": excluded}
