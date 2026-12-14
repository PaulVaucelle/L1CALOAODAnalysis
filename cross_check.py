"""
cross_check.py

Compares the C++ replica (crosscheck_jfex) with the python replica
(jfex_pu_replica.py, itself checked against a literal transcription of the
original C++) on the same random events.

Usage (from a directory containing jfex_pu_replica.py and test_jfex_pu_replica.py):
  g++ -O2 -std=c++17 -ffp-contract=off crosscheck_jfex.cxx -o crosscheck_jfex
  python cross_check.py ./crosscheck_jfex
"""
import subprocess
import sys

import numpy as np

import jfex_pu_replica as rep
import test_jfex_pu_replica as tst


def main():
    exe = sys.argv[1] if len(sys.argv) > 1 else "./crosscheck_jfex"
    rng = np.random.default_rng(777)
    events, weights = tst.make_events(rng, n_events=20, n_towers=500)

    with open("cross_weights.txt", "w") as f:
        for (tid, src), w in weights.items():
            f.write("%d_%d %.9g\n" % (tid, src, w))
    with open("cross_events.txt", "w") as f:
        f.write("%d\n" % len(events))
        for towers in events:
            f.write("%d\n" % len(towers))
            for t in towers:
                f.write("%d %.9g %.9g %d %d\n" % (t["et"], t["eta"], t["phi"], t["src"], t["id"]))

    res = subprocess.run([exe, "cross_events.txt", "cross_weights.txt"], capture_output=True, text=True, check=True)
    cpp = np.array([[float(x) for x in line.split()] for line in res.stdout.strip().splitlines()])
    print("C++ stderr:", res.stderr.strip().replace("\n", " | "))

    # python side, with the same dedupe (first occurrence kept)
    ev, et, eta, phi, src, tid = [], [], [], [], [], []
    for i, towers in enumerate(events):
        for t in towers:
            ev.append(i)
            et.append(t["et"])
            eta.append(t["eta"])
            phi.append(t["phi"])
            src.append(t["src"])
            tid.append(t["id"])
    ev, et, src, tid = (np.array(a) for a in (ev, et, src, tid))
    eta = np.array(eta, dtype=np.float32)
    phi = np.array(phi, dtype=np.float32)
    keep = rep.dedupe(ev, tid, src)
    print("python duplicates removed:", len(ev) - len(keep))
    wkeys, wvals = rep.load_weights("cross_weights.txt")
    ts = rep.TowerSet(ev[keep], et[keep], eta[keep], phi[keep], src[keep], tid[keep], len(events), wkeys, wvals)

    psets = [
        rep.DEFAULT_PARAMS_MEV,
        rep.db_counts_to_mev(rep.DB_COUNTS),
        {"em": (50, 3000), "had_trex": (0, 2500), "had_lar": (50, 3000), "fcal": (50, 3000), "pu_nc": 200},
    ]
    cols = [ts.met_gev(None)]
    names = ["no correction"]
    for k, p in enumerate(psets):
        for mode in ("buggy", "fixed"):
            cols.append(ts.met_gev(p, mode))
            names.append("params %d, eta %s" % (k, mode))
    py = np.array(cols).T

    worst = 0.0
    for c, name in enumerate(names):
        d = np.max(np.abs(py[:, c] - cpp[:, c]))
        worst = max(worst, d)
        print("%-24s max|python - C++| = %.6f GeV   (MET ~ %.1f GeV)" % (name, d, cpp[:, c].mean()))
    assert worst < 0.05, "C++ and python replicas disagree"
    print("cross check passed")


if __name__ == "__main__":
    main()
