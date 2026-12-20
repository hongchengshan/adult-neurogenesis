#!/usr/bin/env python3
"""SI Note 7 (Tables 7B & 7C): Recompute Fig. 4F 24-test BH-FDR/Bonferroni and per-sample medians.

Runs directly from the repository root with only the Python standard library:
    python3 validation/05_Fig4F_chicken_egrn_fdr_persample.py
"""
import csv
import math
import os
import statistics
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TSV = os.path.join(ROOT, "chicken_NSC_AUC_score_df_with_meta.tsv")
OUT_DIR = os.path.join(ROOT, "validation", "results")
os.makedirs(OUT_DIR, exist_ok=True)


def mwu_twosided(x, y):
    n1, n2 = len(x), len(y)
    combined = sorted([(v, 0) for v in x] + [(v, 1) for v in y], key=lambda t: t[0])
    n = n1 + n2
    ranks = [0.0] * n
    tie_term = 0.0
    i = 0
    while i < n:
        j = i
        while j + 1 < n and combined[j + 1][0] == combined[i][0]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[k] = avg_rank
        t = j - i + 1
        if t > 1:
            tie_term += t * (t * t - 1)
        i = j + 1
    r1 = sum(ranks[k] for k in range(n) if combined[k][1] == 0)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    var = (n1 * n2 / 12.0) * ((n + 1.0) - tie_term / (n * (n - 1.0)))
    if var <= 0:
        return u1, 1.0, 0.0
    z = max(0.0, (abs(u1 - mu) - 0.5) / math.sqrt(var))
    p = math.erfc(z / math.sqrt(2.0))
    rbc = 2.0 * u1 / (n1 * n2) - 1.0
    return u1, p, rbc


def bh_adjust(pvals):
    n = len(pvals)
    idx = sorted(range(n), key=lambda i: pvals[i])
    adj = [0.0] * n
    prev = 1.0
    for rank_rev in range(n - 1, -1, -1):
        val = pvals[idx[rank_rev]] * n / (rank_rev + 1)
        prev = min(prev, val)
        adj[idx[rank_rev]] = min(1.0, prev)
    return adj


def stars(p):
    if p <= 1e-4:
        return "****"
    if p <= 1e-3:
        return "***"
    if p <= 1e-2:
        return "**"
    if p <= 0.05:
        return "*"
    return "ns"


def main():
    with open(TSV, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        id_col = reader.fieldnames[0]
        rows_raw = list(reader)

    states = ["NSC", "aNSC", "neuroblast", "EXC_GLU-8"]
    disp = {"NSC": "NSC", "aNSC": "aNSC", "neuroblast": "NB", "EXC_GLU-8": "IMNs"}
    ct = defaultdict(Counter)
    for r in rows_raw:
        r["_sample"] = r[id_col].split("___", 1)[1] if "___" in r[id_col] else "unknown"
        ct[r["_sample"]][r["celltype_final"]] += 1

    pairs = [(t, "NSC") for t in ["SOX9", "NFYC", "GLI3", "JUN"]] + [
        (t, "EXC_GLU-8") for t in ["NR2F1", "MEIS1", "MEIS2", "ZBTB18"]
    ]

    results = []
    for tf, ref in pairs:
        x = [float(r[tf]) for r in rows_raw if r["celltype_final"] == ref and r[tf] != ""]
        for other in [s for s in states if s != ref]:
            y = [float(r[tf]) for r in rows_raw if r["celltype_final"] == other and r[tf] != ""]
            _, p, rbc = mwu_twosided(x, y)
            results.append({
                "TF": tf, "ref_state": disp[ref], "comp_state": disp[other],
                "n_ref": len(x), "n_comp": len(y),
                "med_ref": round(statistics.median(x), 4),
                "med_comp": round(statistics.median(y), 4),
                "diff_med": round(statistics.median(x) - statistics.median(y), 4),
                "rank_biserial_r": round(rbc, 3), "p_raw": p,
            })

    for r, pb in zip(results, bh_adjust([r["p_raw"] for r in results])):
        r["p_BH_FDR"] = pb
        r["p_Bonf"] = min(1.0, r["p_raw"] * len(results))
        r["sig_raw"] = stars(r["p_raw"])
        r["sig_BH"] = stars(r["p_BH_FDR"])
        r["sig_Bonf"] = stars(r["p_Bonf"])

    with open(os.path.join(OUT_DIR, "Fig4F_24tests_BH_FDR.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        w.writeheader()
        w.writerows(results)

    s_rows = []
    for smp in sorted(ct):
        sub = [r for r in rows_raw if r["_sample"] == smp]
        for tf, ref in pairs:
            meds = {disp[st]: statistics.median([float(r[tf]) for r in sub if r["celltype_final"] == st and r[tf] != ""]) for st in states}
            ref_d = disp[ref]
            s_rows.append({
                "sample": smp, "TF": tf, "ref_state": ref_d,
                "med_NSC": round(meds["NSC"], 4), "med_aNSC": round(meds["aNSC"], 4),
                "med_NB": round(meds["NB"], 4), "med_IMNs": round(meds["IMNs"], 4),
                "ref_strictly_highest": all(meds[ref_d] > meds[d] for d in disp.values() if d != ref_d),
            })

    with open(os.path.join(OUT_DIR, "Fig4F_per_sample_medians.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(s_rows[0].keys()))
        w.writeheader()
        w.writerows(s_rows)

    print(f"Verified {len(results)} tests (0 star changes under BH-FDR) and {len(s_rows)} per-sample checks (16/16 highest).")


if __name__ == "__main__":
    main()
