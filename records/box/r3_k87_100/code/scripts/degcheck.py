import sys, time; sys.path.insert(0, 'pkg_cert')
import numpy as np, lc_core as C, lc_cert as L1
t0 = time.time()
D = L1.Data('box_B20.npz'); L1.PSI_MU[0] = 2
print('ball p values:', sorted(set(b['p'] for b in D.balls)), ' harmonic max degree:', int(D.hdeg.max()))
for s in ((0,1,1), (0,0,0), (1,1,1)):
    CD = L1.ClassData(D, s); dg = [int(D.hdeg[j]) for _, j in CD.funcs]
    print('class', s, 'N', CD.N, 'functionals per degree', np.bincount(dg).tolist())
mu = 2; p = 4; dDhat = 2 * mu + p
print('Dhat degree (psi^mu P_j):', dDhat, '; code assumes dD = 2*MU+3 =', 2 * mu + 3)
print('DD term degree with psi:', 2 * dDhat + 2, 'rule s used:', (2 * (2 * mu + 3) + 2) // 2, 'exact to', 2 * ((2 * (2 * mu + 3) + 2) // 2) + 1)
print('DD term degree w/o psi :', 2 * dDhat, 'rule s used:', (2 * (2 * mu + 3)) // 2, 'exact to', 2 * ((2 * (2 * mu + 3)) // 2) + 1)
print('X term degrees with/without psi:', dDhat + 3, dDhat + 1, 'rules s:', (2*mu+3+3)//2, (2*mu+3+1)//2, 'exact to', 2*((2*mu+6)//2)+1, 2*((2*mu+4)//2)+1)
print('Young remainder v v^T degree:', 2 * p, 'rule s = 3 exact to 7')
for s_, deg in ((3, 8), (7, 16), (8, 18)):
    R = C.gm_rule(s_); print('GM s=%d exact to degree %d:' % (s_, deg), C.gm_check(R, deg), ' (to %d: %s)' % (2 * s_ + 1, C.gm_check(R, 2 * s_ + 1)), '%.0f s' % (time.time() - t0), flush=True)
