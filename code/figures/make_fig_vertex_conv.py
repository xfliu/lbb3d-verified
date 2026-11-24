#!/usr/bin/env python3
"""Regenerate Figure 1 of the paper (fig_vertex_conv.pdf): convergence of the vertex multiplier bound U
towards the trial-side value L_* as the number n of fan sectors per edge grows.

Input : records/vertex/sdp/lbb3d_vertex_runs.csv   (floating-point SDP runs of code/vertex/lbb3d_vertex.py)
Output: vertex_U_vs_n.csv (figure data) and fig_vertex_conv.pdf / .png

The exactly verified values U_cert (Theorem 8.3) are read from records/vertex/exact/lbb3d_vertex_exact.json;
L_* = 0.767204562046 is Corollary 7.9 (records/ess/lbb3d_ess_results.json, field certified.L_star).

Usage (from the repository root):
    python code/figures/make_fig_vertex_conv.py --outdir code/figures/out
"""
import argparse
import json
import os
from fractions import Fraction

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))


def style():
    """Matplotlib settings used for the published figure."""
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
        "legend.fontsize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6, "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.spines.top": False,
        "axes.spines.right": False, "axes.grid": False, "legend.frameon": False, "figure.dpi": 200,
        "savefig.dpi": 300, "savefig.bbox": "tight", "axes.titlelocation": "left",
        "lines.linewidth": 1.2, "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", default=os.path.join(ROOT, "records/vertex/sdp/lbb3d_vertex_runs.csv"))
    ap.add_argument("--exact", default=os.path.join(ROOT, "records/vertex/exact/lbb3d_vertex_exact.json"))
    ap.add_argument("--ess", default=os.path.join(ROOT, "records/ess/lbb3d_ess_results.json"))
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    Lstar = float(json.load(open(a.ess))["certified"]["L_star"])          # 0.767204562046
    runs = json.load(open(a.exact))["runs"]
    cert = {int(k[1:]): float(Fraction(v["psd"]["U_cert_fraction"])) for k, v in runs.items()}

    df = pd.read_csv(a.runs)
    o = df[(df.kind == "mult") & (df.cone == "octant")]
    main_ = o[(o.rho0.round(6) == 0.003) & (o.gamma == 2)]
    mainf = main_.loc[main_.groupby("n").n_cones.idxmin()][["n", "n_cones", "U_post"]].copy()
    mainf["excess"] = mainf.U_post - Lstar
    mainf["U_cert"] = mainf.n.map(cert)
    mainf.to_csv(os.path.join(a.outdir, "vertex_U_vs_n.csv"), index=False)

    style()
    fig, ax = plt.subplots(figsize=(3.6, 2.8))
    v = mainf.dropna(subset=["U_cert"])
    ax.loglog(mainf.n, mainf.excess, "s", color="0.6", ms=4, label="floating point")
    ax.loglog(v.n, v.U_cert - Lstar, "o-", color="C3", label="exactly verified")
    ref = np.array([8, 400.0])
    ax.loglog(ref, (v.U_cert.iloc[-1] - Lstar) * (ref / 384.0) ** -2, ":", color="0.3", label="slope $-2$")
    ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.set_xticks([8, 16, 32, 64, 128, 384])
    ax.set_xticklabels(["8", "16", "32", "64", "128", "384"])
    ax.set_xlabel("fan sectors per edge $n$")
    ax.set_ylabel("$U-L_*$")
    ax.legend(frameon=False, loc="lower left")
    ax.margins(0.08)
    fig.tight_layout()
    fig.savefig(os.path.join(a.outdir, "fig_vertex_conv.pdf"), metadata={"CreationDate": None})
    fig.savefig(os.path.join(a.outdir, "fig_vertex_conv.png"), dpi=200)
    print(mainf.to_string(index=False))


if __name__ == "__main__":
    main()
