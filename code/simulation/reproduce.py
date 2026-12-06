import csv
import glob
import math
import os
import sys

EXACT = ["truth", "p_matched", "check_matched", "p_did"]
CLOSE = ["est_matched", "lo_matched", "hi_matched"]


def load(root):
    rows = {}
    for f in glob.glob(os.path.join(root, "*", "*", "reps_*.csv")):
        with open(f, newline="") as io:
            rd = csv.DictReader(io)
            if "truth" not in rd.fieldnames:
                continue
            for r in rd:
                rows[(r["cell"], int(r["rep"]))] = r
    return rows


def close(a, b, tol=1e-8):
    if a == b:
        return True
    x, y = float(a), float(b)
    if math.isnan(x) or math.isnan(y):
        return math.isnan(x) and math.isnan(y)
    return abs(x - y) <= tol * max(1.0, abs(x), abs(y))


def main(v11, v12):
    a, b = load(v11), load(v12)
    keys = sorted(set(a) & set(b))
    bad = {k: 0 for k in EXACT + CLOSE}
    first = {}
    for key in keys:
        for k in EXACT:
            if a[key][k] != b[key][k]:
                bad[k] += 1
                first.setdefault(k, (key, a[key][k], b[key][k]))
        for k in CLOSE:
            if not close(a[key][k], b[key][k]):
                bad[k] += 1
                first.setdefault(k, (key, a[key][k], b[key][k]))
    print(f"v1.2 rows {len(b)}  shared with v1.1 {len(keys)}  v1.2 only {len(set(b) - set(a))}")
    for k in EXACT + CLOSE:
        print(f"{k:16s} differences {bad[k]}" + (f"  first {first[k]}" if k in first else ""))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
