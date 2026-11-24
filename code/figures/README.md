# code/figures — `docs/vertex.md`

`make_fig_vertex_conv.py` (maintained, not frozen) regenerates `docs/vertex.md` (`fig_vertex_conv.pdf`: U - L_* against the
number n of fan sectors per edge) and its data file `vertex_U_vs_n.csv` from

* records/vertex/sdp/lbb3d_vertex_runs.csv (floating-point SDP runs, `docs/vertex.md`),
* records/vertex/exact/lbb3d_vertex_exact.json (U_cert of Theorem 8.3),
* records/ess/lbb3d_ess_results.json (L_* = 0.767204562046, Corollary 7.7).

    python code/figures/make_fig_vertex_conv.py --outdir out

Expected output: `out/vertex_U_vs_n.csv` byte-identical to the frozen `vertex_U_vs_n.csv` (sha256 501edca938abf2f1...;
checked in this release, 2.6 s); `fig_vertex_conv.pdf` is the published figure (frozen copy here; a regenerated PDF
differs in bytes only through font/version metadata). Requirements: numpy, pandas, matplotlib (tested with pandas 3.1.1,
matplotlib 3.11.2).
