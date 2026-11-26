"""Fast smoke tests of the upper-bound side (trial pairs, essential spectrum, vertex, figure, record hashes).

Run from the repository root:
    pytest -v tests/test_upper_smoke.py
Environment variable LBB3D_PROCS (default 8) sets the number of worker processes.
Requirements: numpy (trial, vertex), python-flint (ess), pandas + matplotlib (figure test).
Reference timings on 8 cores are in tests/README_upper.md.
"""
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
from fractions import Fraction

import pytest

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
PROCS = os.environ.get("LBB3D_PROCS", "8")


def p(*parts):
    return os.path.join(ROOT, *parts)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run(args, cwd):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    r = subprocess.run([sys.executable] + args, cwd=cwd, env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    return r.stdout


# 1. hashes printed in Table 14 of the paper (first 16 hex digits) and hashes recorded inside the records
TABLE14 = {
    "records/trial/polynomial_r2/lbb3d_trial_certificates.json": "8e453ab3e2c797c7",
    "records/trial/polynomial_r3/lbb3d_trial_r3_certificates.json": "629375fd9ee7de3c",
    "records/trial/vertex_singular/server_runs/final_enc_eps12.json": "c8b93f553773d4ca",
    "records/trial/vertex_singular/server_runs/final_enc_main.json": "e8a8b13fc7f1873f",
    "code/trial/lbb3d_vertex_enclosed.py": "2ea1f7e8192cd5c8",
    "records/ess/lbb3d_ess_results.json": "e84bcce447539a30",
    "code/ess/lbb3d_ess_enclosure.py": "82e2136a654e6cbe",
    "records/vertex/exact/lbb3d_vertex_exact.json": "0ec4937bd6ba0acd",
    "code/vertex/lbb3d_vertex_exact.py": "44eec18abda6b1a6",
}


@pytest.mark.parametrize("path,prefix", sorted(TABLE14.items()))
def test_table14_hash(path, prefix):
    assert sha256(p(path)).startswith(prefix)


def test_hashes_recorded_in_records():
    res = json.load(open(p("records/trial/polynomial_r2/lbb3d_trial_results.json")))
    assert sha256(p("code/trial/lbb3d_trial.py")) == res["meta"]["script_sha256"]
    r3 = json.load(open(p("records/trial/polynomial_r3/lbb3d_trial_r3.json")))["meta"]["scripts"]
    for f in ("lbb3d_trial.py", "lbb3d_lprism_sing.py", "check_quad.py", "box_edge_float.py"):
        assert sha256(p("code/trial", f)) == r3[f], f
    ess = json.load(open(p("records/ess/lbb3d_ess_results.json")))
    assert sha256(p("code/ess/lbb3d_ess_enclosure.py")) == ess["script_sha256"]
    vx = json.load(open(p("records/vertex/exact/lbb3d_vertex_exact.json")))
    assert sha256(p("code/vertex/lbb3d_vertex_exact.py")) == vx["script_sha256"]
    for n in ("64", "128"):
        assert sha256(p(f"records/vertex/exact/oct_main_n{n}.npz")) == vx["runs"]["n" + n]["sha256"]
    enc = json.load(open(p("records/trial/vertex_singular/lbb3d_vertex_enclosed_results.json")))
    for row in enc["rows"]:
        f = "final_enc_eps12.json" if row["sha256"].startswith("c8b93f55") else "final_enc_main.json"
        assert sha256(p("records/trial/vertex_singular/server_runs", f)) == row["sha256"]


# 2. cube, degree 8 (Proposition 5.4, Table 2: kappa >= 0.689070697130)
def _load_trial():
    spec = importlib.util.spec_from_file_location("lbb3d_trial", p("code/trial/lbb3d_trial.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_cube_d8_stored_pair_exact():
    """exact re-evaluation of the stored rational pair (record 8e453ab3)"""
    lt = _load_trial()
    certs = json.load(open(p("records/trial/polynomial_r2/lbb3d_trial_certificates.json")))
    c = [x for x in certs if x["domain"] == "cube" and x["d"] == 8][0]
    adm, q = lt.verify_certificate(c)
    assert adm is True
    assert Fraction(int(q * 10**12), 10**12) == Fraction("0.689070697130")
    assert c["kappa_lower_exact"] == "0.689070697130"


def test_cube_d8_from_scratch(tmp_path):
    """float Ritz -> rational rounding -> exact quotient, recomputed from nothing"""
    run([p("code/trial/lbb3d_trial.py"), "poly", "--domain", "cube", "--dlist", "8", "--exact", "8",
         "--out", "poly_cube_d8.json"], cwd=tmp_path)
    rows = json.load(open(tmp_path / "poly_cube_d8.json"))["rows"]
    ex = [r["exact"] for r in rows if r.get("exact")]
    assert any(e["admissible_exact"] and e["kappa_lower_exact"] == "0.689070697130" for e in ex)


# 3. essential spectrum, space V6 (= 'S6' in the script), reduced precision (Lemma 7.8, Table 6)
def test_ess_V6_reduced_precision(tmp_path):
    flint = pytest.importorskip("flint")
    run([p("code/ess/lbb3d_ess_enclosure.py"), "--spaces", "S6", "--N", "16", "--prec", "96", "--tol", "1e-14",
         "--procs", PROCS, "--out", "ess_S6.json"], cwd=tmp_path)
    row = [r for r in json.load(open(tmp_path / "ess_S6.json"))["rows"] if r["space"] == "S6"][0]
    ref = [r for r in json.load(open(p("records/ess/lbb3d_ess_results.json")))["rows"] if r["space"] == "S6"][0]
    flint.ctx.prec = 200
    a = flint.arb(row["limit_quotient_enclosure"])
    b = flint.arb(ref["limit_quotient_enclosure"])
    assert row["frames"] == ref["frames"]
    assert a.overlaps(b)
    assert a.rad() < 1e-15
    assert row["L_star_lower_ENCLOSED"] == ref["L_star_lower_ENCLOSED"] == "0.767204561906"


# 4. exact vertex verification, n = 64 (Theorem 8.3: U_cert = 0.767254086675)
def test_vertex_exact_n64(tmp_path):
    run([p("code/vertex/lbb3d_vertex_exact.py"), "verify", "--npz", p("records/vertex/exact/oct_main_n64.npz"),
         "--label", "n64", "--procs", PROCS, "--full", "--out", "vexact_n64.json"], cwd=tmp_path)
    new = json.load(open(tmp_path / "vexact_n64.json"))
    ref = json.load(open(p("records/vertex/exact/lbb3d_vertex_exact.json")))["runs"]["n64"]
    assert new["psd"]["U_cert"] == ref["psd"]["U_cert"] == "0.767254086675"
    assert new["psd"]["U_cert_fraction"] == ref["psd"]["U_cert_fraction"]
    for part in ("reduced", "full"):
        for k in ("n", "n_pd", "n_fail", "max_minor_bits", "exact_div"):
            if k in ref["psd"][part]:
                assert new["psd"][part][k] == ref["psd"][part][k], (part, k)
    assert new["psd"]["full"]["n_fail"] == 0 and new["psd"]["full"]["n_pd"] == 49344
    assert new["negative_control"]["rejected"] is True
    assert new["sha256"] == ref["sha256"]


# 5. Figure 1 data
def test_figure1_data(tmp_path):
    pytest.importorskip("pandas")
    pytest.importorskip("matplotlib")
    run([p("code/figures/make_fig_vertex_conv.py"), "--outdir", str(tmp_path)], cwd=tmp_path)
    assert sha256(tmp_path / "vertex_U_vs_n.csv") == sha256(p("code/figures/vertex_U_vs_n.csv"))
