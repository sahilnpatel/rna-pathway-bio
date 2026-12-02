"""Specimen-paired, within-cohort/histology associations of measured RNAs.

Each cohort must supply comparable normalized measurements for each assay, use
one primary tumor specimen per patient, and harmonize feature identifiers before
import. The program can check declared identifiers and assay classes, not audit
the upstream assay or normalization. Provide deidentified input locally.
"""

import csv
import hashlib
import math
import random
from collections import defaultdict


ASSAYS = {
    "circ": "circ_bsj_normalized",
    "mir": "mature_mirna_normalized",
    "gene": "mrna_normalized",
}
FIELDS = {"cohort", "histology", "patient", "specimen", "sample_type",
          "assay", "feature", "value"}
PAIR_TYPES = (("circ", "mir"), ("mir", "gene"), ("circ", "gene"))
PERMUTATIONS = 1999
MIN_PAIRS = 10


def _read(path):
    strata = defaultdict(lambda: defaultdict(dict))
    patient_specimen = {}
    specimen_owner = {}
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or set(reader.fieldnames) != FIELDS or len(reader.fieldnames) != len(FIELDS):
            raise ValueError("Expected the exact normalized expression CSV header")
        for line, row in enumerate(reader, 2):
            if None in row or any(value is None or not value.strip() for value in row.values()):
                raise ValueError(f"Blank or malformed expression record on line {line}")
            row = {key: value.strip() for key, value in row.items()}
            if row["sample_type"] != "primary_tumor" or row["assay"] not in ASSAYS.values():
                raise ValueError(f"Unsupported sample type or assay on line {line}")
            try:
                value = float(row["value"])
            except ValueError:
                raise ValueError(f"Invalid numeric expression on line {line}") from None
            if not math.isfinite(value):
                raise ValueError(f"Nonfinite expression on line {line}")
            cohort, histology = row["cohort"], row["histology"]
            patient, specimen = row["patient"], row["specimen"]
            if patient_specimen.setdefault((cohort, patient), specimen) != specimen:
                raise ValueError(f"Multiple specimens for one patient on line {line}")
            if specimen_owner.setdefault((cohort, specimen), (patient, histology)) != (patient, histology):
                raise ValueError(f"Inconsistent specimen metadata on line {line}")
            measures = strata[cohort, histology][row["assay"], row["feature"]]
            if specimen in measures:
                raise ValueError(f"Duplicate specimen measurement on line {line}")
            measures[specimen] = value
    if not strata:
        raise ValueError("Expression input contains zero measurements")
    return strata


def _centered_ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    ranks = [0.0] * len(order)
    start = 0
    while start < len(order):
        end = start + 1
        while end < len(order) and values[order[end]] == values[order[start]]:
            end += 1
        centered = (start + end - len(order)) / 2
        for i in order[start:end]:
            ranks[i] = centered
        start = end
    return ranks


def _test(first, second, seed):
    common = sorted(first.keys() & second.keys())
    result = {"n": len(common), "rho": None, "p": None, "q": None}
    if len(common) < MIN_PAIRS:
        return dict(result, status="insufficient_pairs")
    x = _centered_ranks([first[s] for s in common])
    y = _centered_ranks([second[s] for s in common])
    denominator = math.sqrt(sum(v*v for v in x) * sum(v*v for v in y))
    if denominator == 0:
        return dict(result, status="constant_feature")
    dot = sum(a*b for a, b in zip(x, y))
    rng = random.Random(seed)
    extreme = 0
    for _ in range(PERMUTATIONS):
        rng.shuffle(y)
        permuted = sum(a*b for a, b in zip(x, y))
        extreme += abs(permuted) >= abs(dot)
    return dict(result, status="tested", rho=dot/denominator,
                p=(extreme+1)/(PERMUTATIONS+1))


def associate(candidates, csv_path):
    """Return aggregate RNA pair results. The circ/gene pair is coexpression only."""
    strata = _read(csv_path)
    pairs = {
        (left, candidate[left], right, candidate[right])
        for candidate in candidates for left, right in PAIR_TYPES
    }
    tests = []
    for (cohort, histology), measurements in sorted(strata.items()):
        for left, first, right, second in sorted(pairs):
            key = (cohort, histology, left, first, right, second)
            seed = hashlib.sha256(repr(key).encode()).digest()
            test = _test(measurements.get((ASSAYS[left], first), {}),
                         measurements.get((ASSAYS[right], second), {}), seed)
            tests.append(dict(cohort=cohort, histology=histology, left_type=left,
                              left=first, right_type=right, right=second, **test))

    tested = sorted((row for row in tests if row["status"] == "tested"), key=lambda row: row["p"])
    running = 1.0
    for rank in range(len(tested), 0, -1):
        row = tested[rank-1]
        running = min(running, row["p"] * len(tests) / rank)
        row["q"] = running
    return {
        "tests": tests,
        "summary": {"planned": len(tests), "tested": len(tested),
                    "strata": len(strata), "min_pairs": MIN_PAIRS,
                    "permutations": PERMUTATIONS, "p_floor": 1/(PERMUTATIONS+1)},
        "interpretation": (
            "Two-sided Spearman permutation tests within cohort and histology. "
            "Benjamini-Hochberg adjustment covers all planned unique pairs and strata; "
            "ineligible pairs count as p=1 for adjustment only. Analyses are unadjusted "
            "for clinical and technical covariates. Each pair uses its own overlapping "
            "specimens. Expression co-variation cannot establish physical binding, "
            "miRNA activity, sponging, causal direction or clinical utility. "
            "A sponge need not change total mature miRNA abundance."
        ),
    }
