"""Revision r2 of the box-generalised certifier (audit findings F1, F2).  Two added checks, no change of any computation:
 F1: refusal threshold of the box = the rigorous lower bound 0.856921056806 of the manuscript (Table tab:poly, degree 64)
     instead of the older 0.856899468588;
 F2: the data file's octant corner must be the one of the named domain (box (0,2)x(0,1)^2 -> octant (1, 1/2, 1/2)); in particular
     hi_2 = hi_3, which the six-class list of the box (y <-> z reduction) presupposes.
Every change is marked '[audit r2]'.  Usage: python patch_r2.py <dir with copies of lc_cert.py lc_cert2.py lc_geom.py lc_core.py>"""
import sys, os
os.chdir(sys.argv[1])
def patch(fn, pairs):
    s = open(fn).read()
    for a, b in pairs:
        assert s.count(a) == 1, (fn, a[:70], s.count(a))
        s = s.replace(a, b)
    open(fn, 'w').write(s)
patch('lc_cert.py', [
("KAPPA_LOWER_BY_DOMAIN = {'cube': Fr(767204561906, 10 ** 12), 'box': Fr(856899468588, 10 ** 12)}",
 "KAPPA_LOWER_BY_DOMAIN = {'cube': Fr(767204561906, 10 ** 12), 'box': Fr(856921056806, 10 ** 12)}   # [audit r2] box: rigorous lower bound 0.856921056806 (manuscript, Table tab:poly)\n"
 "DOMAIN_OCTANT = {'cube': (Fr(1), Fr(1), Fr(1)), 'box': (Fr(1), Fr(1, 2), Fr(1, 2))}   # [audit r2] octant corner of the named domain (box (0,2)x(0,1)^2 centred at 0)"),
("        require(self.domain in KAPPA_LOWER_BY_DOMAIN, 'known domain'); require(self.domain != 'cube' or self.hi == (1, 1, 1), 'cube octant')",
 "        require(self.domain in KAPPA_LOWER_BY_DOMAIN, 'known domain'); require(self.domain != 'cube' or self.hi == (1, 1, 1), 'cube octant')\n"
 "        require(self.hi == DOMAIN_OCTANT[self.domain], 'octant corner of the named domain %s' % self.domain)   # [audit r2] (implies hi_2 = hi_3 for the y<->z class reduction)"),
])
print('patched r2')
