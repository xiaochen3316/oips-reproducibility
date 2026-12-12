"""Recompute manuscript recovery metrics from archived candidate geometry and modules."""
import argparse
import csv
import hashlib
import math
from collections import defaultdict
from itertools import groupby
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent


def rows(name):
    with (ROOT / (name + ".csv")).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def distance(record, prefix, atoms):
    point = tuple(float(record[prefix + axis]) for axis in "xyz")
    return min(math.dist(point, atom) for atom in atoms)


def interface_value(d):
    knots = [(4, 100), (8, 70), (16, 22), (26, 10)]
    if d <= 4:
        return 100
    for (a, x), (b, y) in zip(knots, knots[1:]):
        if d <= b:
            return x + (y - x) * (d - a) / (b - a)
    return 10


def score(row, weights):
    values = [float(row[k]) for k in ("C_cons", "G_geo", "P_lig", "O_rel_formal", "Q_evidence")]
    if row["active_interface"] == "True":
        revised = interface_value(float(row["interface_distance_A"]))
        values[3] += 0.20 * (revised - float(row["D"]))
    pairs = [(v, w) for v, w in zip(values, weights) if math.isfinite(v)]
    return sum(v * w for v, w in pairs) / sum(w for v, w in pairs)


def first_hit(entries, cutoff):
    # The earliest tied group with positives determines the full rank distribution.
    before = 0
    for _, group in groupby(sorted(entries, reverse=True), key=lambda x: x[0]):
        block = list(group)
        hits = sum(d <= cutoff for _, d in block)
        if hits:
            n = len(block)
            return [(before + i, math.comb(n - i, hits - 1) / math.comb(n, hits))
                    for i in range(1, n - hits + 2)]
        before += len(block)
    return []


def verify_sources():
    cross = rows("data/version_source_rows")
    membership = rows("records/cluster_v2_membership")
    features = rows("records/features")
    excluded = rows("records/excluded_unmappable_records")
    require(len(features) == 1742 and len(excluded) == 178, "Source counts")
    require(len(cross) == len(membership) == 1564, "Mapped records")
    mapped = {r["raw_row_id"]: r["cluster_v2_id"] for r in membership}
    require(len(mapped) == 1564 and mapped == {r["raw_row_id"]: r["new_candidate"] for r in cross}, "Record IDs")
    missing = {r["row_id"] for r in excluded}
    require(not missing.intersection(mapped) and set(mapped).union(missing) ==
            {r["row_id"] for r in features}, "Missing record IDs")
    require(len({r["same_tool_unit_id"] for r in membership}) == 1418, "Within-tool units")
    old, new = defaultdict(set), defaultdict(set)
    for r in cross:
        old[r["old_candidate"]].add(r["raw_row_id"])
        new[r["new_candidate"]].add(r["raw_row_id"])
    shared = set(map(frozenset, old.values())) & set(map(frozenset, new.values()))
    require((len(old), len(new), len(shared)) == (733, 720, 688), "Candidate history")
    print("Records 1742 | mapped 1564 | units 1418 | historical 733 | primary 720 | identical memberships 688")


def rankings():
    atoms = defaultdict(list)
    for r in rows("data/reference_heavy_atoms"):
        atoms[r["pdb"]].append(tuple(float(r[k]) for k in "xyz"))
    result = defaultdict(lambda: defaultdict(list))
    components = {r["candidate_id"]: r for r in rows("data/candidate_components_720")}
    candidates = rows("records/cluster_v2_candidates")
    require(len(candidates) == len(components) == 720, "Candidate count")
    for c in candidates:
        r = components[c["cluster_v2_id"]]
        pdb = r["pdb"]
        d = distance(c, "medoid_center_", atoms[pdb])
        require(abs(d - float(r["DCA_A"])) < 1e-5, r["candidate_id"])
        for method, weights in [("continuous", [22,18,24,24,12]), ("no_orel", [22,18,24,0,12]),
                                ("equal", [1,1,1,1,1])]:
            result[method][pdb].append((score(r, weights), d))
        result["support"][pdb].append((int(c["tool_support_count"]), d))
    native = rows("data/p2rank_native")
    require(len(native) == 83, "P2Rank count")
    for r in native:
        pdb = r["pdb"]
        d = distance(r, "", atoms[pdb])
        require(abs(d - float(r["DCA_A"])) < 1e-5, pdb + " P2Rank")
        result["p2rank"][pdb].append((-int(r["native_rank"]), d))
    return result


def summarize(ranked, cutoff):
    reference = {(r["method"], r["pdb"]): r for r in rows("data/distance_cases_720")}
    print(f"DCA <= {cutoff} A | Top-1 Top-3 Top-5 MRR mean preceding entries")
    for method, cases in ranked.items():
        require(len(cases) == 21, method)
        metrics = []
        for pdb, entries in sorted(cases.items()):
            dist = first_hit(entries, cutoff)
            top = [sum(prob for rank, prob in dist if rank <= k) for k in (1, 3, 5)]
            mrr = sum(prob / rank for rank, prob in dist)
            preceding = sum((rank - 1) * prob for rank, prob in dist) if dist else len(entries)
            if cutoff == 4:
                target = reference[method, pdb]
                for value, key in zip(top + [mrr, preceding + 1], ["Top1_expected", "Top3_expected",
                                      "Top5_expected", "MRR_expected", "first_hit_rank_expected"]):
                    require(abs(float(target[key]) - value) < 1e-7, f"{method} {pdb} {key} {value} vs {target[key]}")
            metrics.append(top + [mrr, preceding])
        a, b, c, m, n = zip(*metrics)
        print(f"{method:12} {sum(a):5.2f} {sum(b):5.2f} {sum(c):5.2f} {mean(m):.4f} {mean(n):.3f}")


def panels():
    seven = rows("additional_16/seven_assembly_case_summary")
    three = rows("additional_16/three_two_source_case_summary")
    six = rows("additional_16/six_archived_diagnostic_case_summary")
    require([len(seven), len(three), len(six)] == [7,3,6] and
            len({r["PDB"] for r in seven + three + six}) == 16, "Additional cases")
    require([sum(int(r[k]) for r in seven) for k in ("top3_4A_assembly","top3_4A_pooled_lower",
            "top3_4A_pooled_upper")] == [5,4,4], "Assembly panel")
    for k in ("fixed", "equal", "omit_interface"):
        require([r["PDB"] for r in three if int(r[k])] == ["3TCT"], k)
    require([r["PDB"] for r in six if int(r["strict_native_support_center_fail_pairs"])] == ["4FBP"], "Diagnostics")
    print("Additional panels: assembly 5/7 vs 4/7 | two-tool 1/3 for each rule | diagnostic pattern 4FBP")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cutoff", type=int, choices=[3,4,5], default=4)
    args = parser.parse_args()
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name)
    verify_sources()
    summarize(rankings(), args.cutoff)
    panels()
    print("PASS")
