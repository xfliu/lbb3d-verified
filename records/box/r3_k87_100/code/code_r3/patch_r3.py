"""Revision r3 of the box-generalised certifier (audit finding F3, a soundness bug), applied on top of r2.
The degree bookkeeping of the Gram integrals assumed Taylor degree p = 3 (cube): dD = 2*MU + 3 for the representer psi^mu P_j, and
the exact rule s = 3 for the Young remainder v_c v_c^T (degree 2p).  The box design B20 has p = 4 for every ball, so the DD term has degree
2(2mu+p)+2 = 18 (with psi) / 16 (without) but was integrated with GM s = 8 / 7 (exact to 17 / 15), and v_c v_c^T has degree 8 but was
integrated with s = 3 (exact to 7): the quadrature error was not enclosed.  Fix: PDEG = max Taylor degree of the data (checked against every
functional of every class), dD = 2*MU + PDEG, remainder rule s = PDEG (exact to 2*PDEG + 1).  For p = 3 (cube data) nothing changes.
Every change is marked '[audit r3]'.  Usage: python patch_r3.py <dir with the r2 modules>"""
import sys, os
os.chdir(sys.argv[1])
def patch(fn, pairs):
    s = open(fn).read()
    for a, b in pairs:
        assert s.count(a) == 1, (fn, a[:80], s.count(a))
        s = s.replace(a, b)
    open(fn, 'w').write(s)
patch('lc_cert2.py', [
("PRM = dict(LR=2, LMAX=4, LMAXC=3, EPSB=1e9, EPSC=0.08, RHOLM=0.05, DIP=0.0, MU=1, RULES=(1, 2, 3, 4, 5, 6))",
 "PRM = dict(LR=2, LMAX=4, LMAXC=3, EPSB=1e9, EPSC=0.08, RHOLM=0.05, DIP=0.0, MU=1, RULES=(1, 2, 3, 4, 5, 6), PDEG=3, SDELTA=3)   # [audit r3] PDEG: max Taylor degree, SDELTA: rule of the Young remainder"),
("            lamT, x, w = pieces_points(RU, 3, P['lam'][ri], P['lev'][ri], volT, Xt); nq3 = RU.gm[3][2].shape[0]",
 "            lamT, x, w = pieces_points(RU, PRM['SDELTA'], P['lam'][ri], P['lev'][ri], volT, Xt); nq3 = RU.gm[PRM['SDELTA']][2].shape[0]   # [audit r3] v_c v_c^T has degree 2*PDEG"),
("        dD = 2 * PRM['MU'] + 3; sr = lambda deg: (deg) // 2            # smallest s with 2s+1 >= deg",
 "        dD = 2 * PRM['MU'] + PRM['PDEG']; sr = lambda deg: (deg) // 2            # smallest s with 2s+1 >= deg   [audit r3] degree of psi^mu P_j is 2 mu + PDEG"),
("    CD = ClassData(D, s); SP = SpaceP2(D, s); CD.k2 = np.rint(0.5 * np.log2(CD.s2_up)).astype(np.int64)",
 "    CD = ClassData(D, s); SP = SpaceP2(D, s); CD.k2 = np.rint(0.5 * np.log2(CD.s2_up)).astype(np.int64)\n"
 "    require(max(int(D.hdeg[j]) for _, j in CD.funcs) <= PRM['PDEG'] and 2 * PRM['SDELTA'] + 1 >= 2 * PRM['PDEG'] and PRM['SDELTA'] in PRM['RULES'], 'rules exact for the Taylor degree of every functional')   # [audit r3]"),
("    L1.PSI_MU[0] = a.mu; dD = 2 * a.mu + 3; PRM['RULES'] = tuple(sorted(set([1, 2, 3, (2 * dD + 2) // 2, (2 * dD) // 2, (dD + 3) // 2, (dD + 1) // 2])))\n    kappa0 = Fr(a.kappa0); D = Data(a.data)",
 "    L1.PSI_MU[0] = a.mu\n    kappa0 = Fr(a.kappa0); D = Data(a.data)\n"
 "    PRM['PDEG'] = max(min(b['p'], int(D.hdeg.max())) for b in D.balls); PRM['SDELTA'] = PRM['PDEG']; dD = 2 * a.mu + PRM['PDEG']   # [audit r3]\n"
 "    PRM['RULES'] = tuple(sorted(set([1, 2, 3, PRM['SDELTA'], (2 * dD + 2) // 2, (2 * dD) // 2, (dD + 3) // 2, (dD + 1) // 2])))   # [audit r3]"),
])
print('patched r3')
