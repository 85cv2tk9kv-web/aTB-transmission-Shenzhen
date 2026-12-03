#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
second_attrib.py - BREATH who-infected-whom matrix: parameterised thresholds + unique attribution

Why this version exists
-----------------------
The earlier second.py used (df > th).sum(axis=0), counting by column, which treats the
number of links as the number of secondary cases. When an infectee has more than one
candidate source above the threshold, that case is counted once for every source, so the
total number of secondary cases exceeds the number of cases within clusters
(in this dataset, 190 > 175 at PP > 0).

Rules implemented here
----------------------
1. Parameterised thresholds: --thresholds 0.5 0.3 0 (these three by default);
2. Unique attribution: each infectee is attributed only to the source with the highest PP;
   ties are resolved by the first column in the matrix, and the number of ties is reported;
3. Cases above the threshold but with no candidate source are set to 0 and reported
   separately as "no identified source"; they are neither excluded nor removed from the denominator.

Outputs
-------
<outdir>/attrib_summary.csv    three-threshold comparison table (the table used in the response letter)
<outdir>/attrib_by_case.csv    per-case attribution detail (one row per case, three thresholds side by side)
The comparison table and two self-check assertions are also printed to stdout.

Usage
-----
python second_attrib.py
python second_attrib.py --wiw wiw.csv --outdir attrib_out --thresholds 0.5 0.3 0
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd


def load_matrix(path):
    """Read the matrix, drop trailing empty columns, and check squareness / diagonal / row sums."""
    df = pd.read_csv(path, sep="\t", index_col=0)

    extra = [c for c in df.columns if c not in df.index]
    if extra:
        df = df.drop(columns=extra)
        print("[clean] dropped non-sample columns (usually a trailing extra tab): %s" % extra)

    if df.shape[0] != df.shape[1]:
        sys.exit("[error] matrix is not square: %s" % (df.shape,))

    if list(df.index) != list(df.columns):
        print("[warn] row and column labels are not in the same order; realigning by label")
        df = df.loc[df.index, df.index]

    v = df.values.astype(float)
    if not np.isfinite(v).all():
        sys.exit("[error] matrix contains NaN/Inf; please check the raw wiw output")

    if np.abs(np.diag(v)).max() > 0:
        print("[warn] non-zero diagonal; set to 0")
        np.fill_diagonal(v, 0.0)

    row_sum = v.sum(axis=1)
    if (row_sum > 1 + 1e-9).any():
        print("[warn] %d rows have a probability sum >1 (max=%.4f); check that the matrix holds posterior probabilities"
              % (int((row_sum > 1 + 1e-9).sum()), row_sum.max()))

    print("[info] matrix %d x %d; row sums max=%.6f min=%.6f median=%.3f; all-zero rows=%d"
          % (v.shape[0], v.shape[1], row_sum.max(), row_sum.min(),
             float(np.median(row_sum)), int((row_sum == 0).sum())))
    return df, v


def attribute(v, th):
    """Unique attribution at a given threshold; returns per-case (source index, probability, number of candidates)."""
    m = v > th
    n_cand = m.sum(axis=1)

    masked = np.where(m, v, -np.inf)
    src = masked.argmax(axis=1)
    p = masked[np.arange(v.shape[0]), src]

    # Check for ties: several candidates in the same row with a probability exactly equal to the maximum
    tied = 0
    for i in np.where(n_cand > 0)[0]:
        row = masked[i]
        if np.isclose(row, row.max(), rtol=0, atol=1e-12).sum() > 1:
            tied += 1

    has = n_cand > 0
    src = np.where(has, src, -1)
    p = np.where(has, p, np.nan)
    return m, src, p, n_cand, tied


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wiw", default="wiw.csv", help="who-infected-whom matrix (tab-separated, first column = row names)")
    ap.add_argument("--outdir", default="attrib_out", help="output directory")
    ap.add_argument("--thresholds", nargs="+", type=float, default=[0.5, 0.3, 0.0])
    args = ap.parse_args()

    df, v = load_matrix(args.wiw)
    n = v.shape[0]
    os.makedirs(args.outdir, exist_ok=True)

    rows = []
    by_case = pd.DataFrame({
        "StrainID": [s.split(":")[0] for s in df.index],
        "SampleDate": [s.split(":")[1] if ":" in s else "" for s in df.index],
    })

    for th in args.thresholds:
        m, src, p, n_cand, tied = attribute(v, th)

        n_links = int(m.sum())                  # number of links (directed pairs) = original second.py definition
        has = n_cand > 0
        n_sec = int(has.sum())                  # number of secondary cases after deduplication
        out = np.bincount(src[has], minlength=n) if has.any() else np.zeros(n, int)

        rec = {
            "threshold": th,
            "n_links_pairwise": n_links,
            "n_secondary_dedup": n_sec,
            "n_over_count": n_links - n_sec,
            "n_cases_with_source": n_sec,
            "n_cases_no_source": n - n_sec,
            "n_cases_multi_source": int((n_cand > 1).sum()),
            "max_candidates_per_case": int(n_cand.max()),
            "n_sources_any_link": int(m.any(axis=0).sum()),
            "n_sources_attributed": int((out > 0).sum()),
            "max_secondary_per_case": int(out.max()),
            "n_tied_max": tied,
        }
        rows.append(rec)

        # Self-checks
        assert out.sum() == n_sec, "total after attribution does not match the number of deduplicated cases"
        assert (out > 0).sum() <= rec["n_sources_any_link"], "attributed sources cannot exceed sources with any link"

        tag = ("PP>%g" % th)
        by_case["src_" + tag] = np.where(has, df.columns[src], "")
        by_case["pp_" + tag] = np.round(p, 6)
        by_case["sec_" + tag] = out

        print("[check] %-6s links=%d dedup_secondary=%d over_count=%d no_source=%d sources=%d/%d max_outdegree=%d"
              % (tag, n_links, n_sec, n_links - n_sec, n - n_sec,
                 rec["n_sources_attributed"], rec["n_sources_any_link"],
                 rec["max_secondary_per_case"]))

    summary = pd.DataFrame(rows)
    summary.to_csv(os.path.join(args.outdir, "attrib_summary.csv"), index=False)
    by_case.to_csv(os.path.join(args.outdir, "attrib_by_case.csv"), index=False)

    print("\n=== Comparison across the three thresholds ===")
    show = summary.rename(columns={
        "threshold": "Threshold",
        "n_links_pairwise": "Links (original definition)",
        "n_secondary_dedup": "Secondary cases (deduplicated)",
        "n_over_count": "Over-counted",
        "n_cases_no_source": "No identified source",
        "n_sources_attributed": "Attributed sources",
        "max_secondary_per_case": "Max out-degree",
        "n_cases_multi_source": "Cases with multiple sources",
        "n_tied_max": "Ties",
    })[["Threshold", "Links (original definition)", "Secondary cases (deduplicated)", "Over-counted",
        "No identified source", "Attributed sources", "Max out-degree", "Cases with multiple sources", "Ties"]]
    print(show.to_string(index=False))
    print("\n[done] written: %s/attrib_summary.csv, attrib_by_case.csv" % args.outdir)


if __name__ == "__main__":
    main()
