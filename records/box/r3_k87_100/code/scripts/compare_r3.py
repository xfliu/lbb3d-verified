"""Float comparison (not part of the proof): independent-MC TRUE Gram matrices (indep_mc_G<cls>.npz) against the r3 certified matrices."""
import json, sys, numpy as np
res = json.load(open(sys.argv[1])); out = {}
for cl in ('000', '100', '010', '110', '011', '111'):
    z = np.load('mc/indep_mc_G%s.npz' % cl); sc = z['sc']; Gb = z['Gb']; S_ = lambda A: sc[:, None] * ((A + A.T) / 2) * sc[None]
    Gt = S_(Gb.sum(0)); zc = np.load('r3/cert_r3_B20_all_87_100_G%s.npz' % cl); t = res['classes'][cl]['t']
    k2 = np.rint(0.5 * np.log2(sc ** 2 * (1 + 1e-12))).astype(np.int64); rr = sc * 2.0 ** (-k2); Sc = lambda A: rr[:, None] * ((A + A.T) / 2) * rr[None]
    MR = Sc(zc['Gm'] + zc['Gr']); Bd = Sc(zc['Gm'] + (1 + t) * zc['Gr'] + (1 + 1 / t) * zc['Gd'])
    out[cl] = dict(lam_true_MC=float(np.linalg.eigvalsh(Gt)[-1]), lam_r3_main_plus_rim=float(np.linalg.eigvalsh(MR)[-1]), lam_r3_bound_matrix=float(np.linalg.eigvalsh(Bd)[-1]),
                   lam_min_r3bound_minus_true=float(np.linalg.eigvalsh(Bd - Gt)[0]), lam_min_r3MR_minus_true=float(np.linalg.eigvalsh(MR - Gt)[0]), lambda_up_r3=res['classes'][cl]['lambda_up'])
print(json.dumps(out, indent=1)); json.dump(out, open('compare_r3_mc.json', 'w'), indent=1)
