#!/usr/bin/env python3
"""Target-level recall uncertainty from the reported Table 9 means."""
import argparse
import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
METHODS = ("Stage-Dock (c = 0.94)", "Hyperband (2 brackets)",
           "SR (b = 8)", "SH (b = 8)", "LUCB (b = 8)")


def read_table(path):
    section = path.read_text(encoding="utf-8").split("## Table 9.", 1)[1]
    section = section.split("## Table 10.", 1)[0]
    targets, values = [], []
    for line in section.splitlines():
        if not line.startswith("|"):
            continue
        cells = [cell.strip().replace("**", "")
                 for cell in line.strip("|").split("|")]
        if len(cells) == 8 and cells[1].isdigit() and cells[2].isdigit():
            targets.append(cells[0])
            values.append([float(cell) for cell in cells[3:]])
    data = np.asarray(values, dtype=float)
    if data.shape != (14, len(METHODS)) or len(set(targets)) != 14:
        raise ValueError("Expected 14 distinct targets and five methods in Table 9")
    if not np.all(np.isfinite(data) & (data >= 0) & (data <= 1)):
        raise ValueError("Invalid recall values")
    return data


def summarize(data, n_resamples=100_000, seed=0):
    # same target indices for every method, so the pairing is preserved
    idx = np.random.default_rng(seed).integers(
        0, len(data), size=(n_resamples, len(data)))
    boot = data[idx].mean(axis=1)
    bounds = np.quantile(boot, [0.025, 0.975], axis=0)
    delta = data[:, [0]] - data
    delta_boot = boot[:, [0]] - boot
    delta_bounds = np.quantile(delta_boot, [0.025, 0.975], axis=0)
    rows = []
    for i, label in enumerate(METHODS):
        row = dict(method=label, n_targets=len(data),
                   recall_mean=f"{data[:, i].mean():.6f}",
                   recall_sd=f"{data[:, i].std(ddof=1):.6f}",
                   recall_ci_low=f"{bounds[0, i]:.6f}",
                   recall_ci_high=f"{bounds[1, i]:.6f}")
        row.update(delta_mean=f"{delta[:, i].mean():.6f}" if i else "",
                   delta_ci_low=f"{delta_bounds[0, i]:.6f}" if i else "",
                   delta_ci_high=f"{delta_bounds[1, i]:.6f}" if i else "")
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "docs/RESULTS.md")
    parser.add_argument("--output", type=Path,
                        default=ROOT / "docs/tables/table11-recall-uncertainty.csv")
    args = parser.parse_args()
    rows = summarize(read_table(args.results))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(row)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
