"""Regenerate the scan_2d parity fixture under inst/extdata.

Runs the canonical Python scan_2d (par2-circadian) on the 300-gene GSE11923
subset already used for the fit_ar2 parity test (hourly, CT18-CT65) and records
every output column. tests/testthat/test-scan-2d.R compares R against it.

Usage:
    PYTHONPATH=/path/to/par2discovery python3 data-raw/make_scan2d_reference.py
"""

import csv

import numpy as np

from par2 import __version__, scan_2d

SERIES = "inst/extdata/gse11923_subset.csv"
OUT = "inst/extdata/python_scan2d_reference.csv"
COLUMNS = ["gene", "n", "eigenvalue", "root_type", "timescale", "unstable",
           "residual_eigenvalue", "residual_timescale",
           "amplitude", "acrophase", "p_value", "q_value", "class_2d"]


def cell(value) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    if isinstance(value, float):
        return "NA" if value != value else repr(value)
    return str(value)


def main() -> None:
    with open(SERIES) as handle:
        reader = csv.reader(handle)
        header = next(reader)
        rows = list(reader)
    times = [float(h.removeprefix("CT")) for h in header[1:]]
    m = np.array([[float(v) for v in r[1:]] for r in rows])
    res = scan_2d(m, times, gene_names=[r[0] for r in rows])
    with open(OUT, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(COLUMNS)
        for r in res:
            writer.writerow([cell(r[c]) for c in COLUMNS])
    print(f"wrote {len(res)} genes; par2-circadian {__version__}")


if __name__ == "__main__":
    main()
