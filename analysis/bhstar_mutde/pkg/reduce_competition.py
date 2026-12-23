#!/usr/bin/env python3
# =============================================================================
#  reduce_competition.py  --  bundle  ->  competition_tables.csv
#  -----------------------------------------------------------------------------
#  Per-(M, a_bin, e_bin) tables of how often a hard binary that reaches the
#  muTDE region is destroyed first by another strong outcome. They set the
#  competition factor of the loss-cone rate in mutde_losscone.ipynb.
#
#  Sample: hard encounters (v_inf/v_orb <= 0.3), M >= 10^4.9 Msun, IONIZATION labels
#  with E0 < 0 removed (scales.impossible_ionization).
#  Per cell:
#     N, N_mu   all encounters, muTDEs (TDE:star2_by_bh1)
#     N_dA      destructive set A: EXCHANGE*, IONIZATION, PLUNGE*, COLLISION*, TDE:star2_by_SMBH
#               (flybys and bound triples change the orbit but keep the binary)
#     N_dB      set B = A + BOUND_TRIPLE
#     rdA, rdB  (N_mu + N_d + 0.5)/(N_mu + 0.5): ratio of the combined (muTDE + destructive) cross
#               section to the muTDE one. Full loss cone: the muTDE share is 1/rd.
#     gS{5,10,25}  empty loss cone: muTDE share among the (muTDE + destructive) events with beta in the
#               lowest 5/10/25% (the outer edge of the destruction region, which a binary diffusing
#               inward reaches first). Cells with < 20 such events use 1/rd. Main choice: gA10.
#
#  Usage:
#     python3 reduce_competition.py smbh_bhstar_bundle.h5 [--out competition_tables.csv] [--chunk 2000000]
# =============================================================================
import sys, os, argparse
import numpy as np, pandas as pd, h5py

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scales as sc

MU = "TDE:star2_by_bh1"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("bundle")
    ap.add_argument("--out", default="competition_tables.csv")
    ap.add_argument("--chunk", type=int, default=2_000_000)
    args = ap.parse_args()

    parts, ntot = [], {}
    with h5py.File(args.bundle, "r") as f:
        R = f["results"]; n = R["M_smbh"].shape[0]
        for s in range(0, n, args.chunk):
            t = min(s + args.chunk, n)
            M, a, e = R["M_smbh"][s:t], R["a_bin"][s:t], R["e_bin"][s:t]
            v, beta, oc = R["v_inf"][s:t], R["beta"][s:t], R["outcome"].asstr()[s:t]
            keep = ~sc.impossible_ionization(oc, M, a, v, R["m1"][s:t], R["m2"][s:t])
            keep &= (sc.frac_from_vinf(v, a) <= 0.31) & (M >= 10**4.9)
            d = pd.DataFrame({"lM": np.round(np.log10(M[keep]), 1), "a": a[keep], "e": e[keep],
                              "beta": beta[keep], "oc": oc[keep]})
            for k, c in d.groupby(["lM", "a", "e"]).size().items(): ntot[k] = ntot.get(k, 0) + c
            o = d.oc
            d["mu"] = o == MU
            d["dA"] = o.str.startswith(("EXCHANGE", "IONIZATION", "PLUNGE", "COLLISION")) | (o == "TDE:star2_by_SMBH")
            d["dB"] = d.dA | (o == "BOUND_TRIPLE")
            parts.append(d[d.mu | d.dB].drop(columns="oc"))
            print(f"  rows {s:,}..{t:,}", flush=True)
    p = pd.concat(parts, ignore_index=True)
    rows = []
    for (lm, a, e), N in sorted(ntot.items()):
        rows.append((lm, a, e, N))
    T = pd.DataFrame(rows, columns=["lM", "a", "e", "N"]).set_index(["lM", "a", "e"])
    G = p.groupby(["lM", "a", "e"])
    T["N_mu"] = G.mu.sum().reindex(T.index).fillna(0).astype(int)
    T["N_dA"] = G.dA.sum().reindex(T.index).fillna(0).astype(int)
    T["N_dB"] = G.dB.sum().reindex(T.index).fillna(0).astype(int)
    for S in ["A", "B"]:
        ev = p[p.mu | p[f"d{S}"]]
        for q in [5, 10, 25]:
            def share(h):
                if len(h) < 20: return np.nan
                return h.mu[h.beta <= np.quantile(h.beta, q/100)].mean()
            T[f"g{S}{q}"] = ev.groupby(["lM", "a", "e"])[["beta", "mu"]].apply(share).reindex(T.index)
    for S in ["A", "B"]:
        T[f"rd{S}"] = (T.N_mu + T[f"N_d{S}"] + 0.5)/(T.N_mu + 0.5)
        for q in [5, 10, 25]:
            T[f"g{S}{q}"] = T[f"g{S}{q}"].fillna(1/T[f"rd{S}"])
    T = T.reset_index()
    T.to_csv(args.out, index=False)
    print(f"wrote {args.out}: {len(T)} cells, {int(T.N.sum()):,} hard encounters, "
          f"{int(T.N_mu.sum()):,} muTDEs, {int(T.N_dA.sum()):,} destructive (set A)")


if __name__ == "__main__":
    main()
