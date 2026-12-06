import argparse
import csv
import glob
import math
import os
import statistics

RULES = [("matched", "p_matched"), ("differenced", "p_differenced"), ("combined", "reject_combined"),
         ("calibrated", "reject_calibrated"), ("did", "p_did"), ("early", "p_early"),
         ("combined_early", "reject_combined_early"), ("calibrated_early", "reject_calibrated_early")]


def num(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")


def verdict(p, se):
    lo, hi = p - 1.96 * se, p + 1.96 * se
    if lo >= 0.025 and hi <= 0.075:
        return "calibrated"
    if lo > 0.075:
        return "anti-conservative"
    if hi < 0.025:
        return "conservative"
    return "indeterminate"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = []
    for cdir in sorted(glob.glob(os.path.join(a.dir, "*"))):
        if not os.path.isdir(cdir) or os.path.basename(cdir) == "plan":
            continue
        rows = []
        for f in sorted(glob.glob(os.path.join(cdir, "reps_*.csv"))):
            rows += list(csv.DictReader(open(f, encoding="utf-8")))
        if not rows:
            continue
        K = len(rows)
        ev = [r for r in rows if r["evaluable"] == "1"]
        base = {"cell": os.path.basename(cdir), "K": K, "evaluable_rate": len(ev) / K}
        for name, col in RULES:
            if col.startswith("p_"):
                rej = sum(1 for r in rows if r["evaluable"] == "1" and num(r[col]) <= 0.05) if name != "did" \
                    else sum(1 for r in rows if num(r[col]) <= 0.05)
            else:
                rej = sum(1 for r in rows if r[col] == "1")
            p = rej / K
            se = math.sqrt(p * (1 - p) / K)
            base["rej_" + name] = round(p, 4)
            base["mcse_" + name] = round(se, 4)
            base["verdict_" + name] = verdict(p, se)
            base["valid_" + name] = int(p + 1.96 * se <= 0.075)
            ne = len(ev) if name != "did" else K
            base["rej_cond_" + name] = round(rej / ne, 4) if ne else float("nan")
        for name in ("matched", "differenced", "early", "did"):
            err = [num(r["est_" + name]) - num(r["truth"]) for r in (ev if name != "did" else rows)
                   if math.isfinite(num(r["est_" + name]))]
            if err:
                base["bias_" + name] = round(statistics.fmean(err), 4)
                base["mcse_bias_" + name] = round(statistics.pstdev(err) / math.sqrt(len(err)), 4)
                base["rmse_" + name] = round(math.sqrt(statistics.fmean(e * e for e in err)), 4)
        for name, lo, hi in (("matched", "lo_matched", "hi_matched"), ("differenced", "lo_differenced", "hi_differenced"),
                             ("union", "lo_union", "hi_union"), ("early", "lo_early", "hi_early"),
                             ("union_early", "lo_union_early", "hi_union_early")):
            cov = [num(r[lo]) <= num(r["truth"]) <= num(r[hi]) for r in ev]
            wid = [num(r[hi]) - num(r[lo]) for r in ev if math.isfinite(num(r[hi]) - num(r[lo]))]
            if cov:
                c = sum(cov) / len(cov)
                base["cover_" + name] = round(c, 4)
                base["mcse_cover_" + name] = round(math.sqrt(c * (1 - c) / len(cov)), 4)
                base["width_" + name] = round(statistics.median(wid), 4) if wid else float("nan")
        chk = sum(1 for r in ev if num(r["check_matched"]) <= 0.05 and num(r["check_differenced"]) <= 0.05)
        base["check_fail_rate"] = round(chk / K, 4)
        chk = sum(1 for r in ev if num(r["check_matched"]) <= 0.05 and num(r["check_early"]) <= 0.05)
        base["check_fail_rate_early"] = round(chk / K, 4)
        base["mean_c_hat"] = round(statistics.fmean(num(r["c_hat"]) for r in ev), 4) if ev else float("nan")
        capped = sum(1 for r in ev if num(r["p_calibrated"]) <= 0.05 and num(r["m_obs"]) > 0.10)
        base["cap_stops"] = round(capped / K, 4)
        capped = sum(1 for r in ev if num(r["p_calibrated_early"]) <= 0.05 and num(r["m_obs_early"]) > 0.10)
        base["cap_stops_early"] = round(capped / K, 4)
        base["seconds_mean"] = round(statistics.fmean(num(r["seconds"]) for r in rows), 3)
        out.append(base)
    keys = sorted({k for r in out for k in r}, key=lambda k: (k not in ("cell", "K", "evaluable_rate"), k))
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(out)
    print("cells", len(out))


if __name__ == "__main__":
    main()
