import csv
import glob
import os
import statistics
import sys

rows = sys.argv[1]
out = sys.argv[2]
res = []
for d in sorted(glob.glob(os.path.join(rows, "*"))):
    vals = []
    for f in glob.glob(os.path.join(d, "reps_*.csv")):
        with open(f, newline="") as io:
            vals += [float(r["truth"]) for r in csv.DictReader(io)]
    res.append([os.path.basename(d), len(vals), repr(statistics.mean(vals))])
with open(out, "w", newline="") as io:
    w = csv.writer(io)
    w.writerow(["cell", "replications", "mean_truth"])
    w.writerows(res)
