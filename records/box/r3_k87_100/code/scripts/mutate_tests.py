"""Mutation tests of the box-generalised exact data checks (local, < 1 min). Each mutated data file must FAIL the named check."""
import sys, time, json, numpy as np
sys.path.insert(0, 'pkg_cert')
import lc_cert as L1, lc_geom as G, lc_cert2 as B
from fractions import Fraction as Fr
t0 = time.time(); src = dict(np.load('box_B20.npz', allow_pickle=True))
def mk(name, **mods):
    d = dict(src); d.update(mods); np.savez('mut_%s.npz' % name, **d); return 'mut_%s.npz' % name
def checks(fn):
    try: D = L1.Data(fn)
    except L1.Fail as e: return dict(load=str(e))
    mc, _ = G.mesh_checks(D.Xi, D.tets, D.QV, D.hi_int); mu = G.multiplier_checks(D.Xi, D.mi, D.QV, D.tets, D.hi_int); bc = B.ball_checks2(D)
    return dict(tiling=mc['tiling'], vol=mc['volume_sum_equals_1'], bnd=mc['boundary_faces_on_octant_boundary'], inoct=mc['vertices_in_closed_octant'],
                m_outer=mu['m_zero_on_faces_x=1'], m_sym=mu['m_normal_component_zero_on_symmetry_planes'], m_perm=mu['m_permutation_equivariant (informational)'], balls=bc['all'], hi=[str(h) for h in D.hi])
out = {}
out['original'] = checks('box_B20.npz')
out['hi=(1,1,1)'] = checks(mk('hi111', octant_hi_num=np.array([4096, 4096, 4096])))
out['hi=(1,1/2,1)'] = checks(mk('hi1h1', octant_hi_num=np.array([4096, 2048, 4096])))
out['hi=(1,1/2,1/4)'] = checks(mk('hi1hq', octant_hi_num=np.array([4096, 2048, 1024])))
out['domain=cube (keys kept)'] = checks(mk('dcube', domain=np.array('cube')))
R = src['ball_R_num'].copy(); R[5] += 1; out['ball5 R+1/4096'] = checks(mk('R5', ball_R_num=R))
cn = src['ball_centre_num'].copy(); cn[0, 1] = -1; out['ball0 centre y<0'] = checks(mk('c0', ball_centre_num=cn))
X = src['vert_int']; Hh = 1 << 22
# m != 0 at one vertex on the outer face y = 1/2 that is on no other special plane (cube logic x_i == 1 would miss it)
cand = np.where((X[:, 1] == Hh) & (X[:, 0] > 0) & (X[:, 0] < 1 << 23) & (X[:, 2] > 0) & (X[:, 2] < Hh))[0]; m = src['m_int'].copy(); m[cand[0], 0] = 1
out['m_x != 0 at a vertex on y=1/2'] = checks(mk('my', m_int=m))
cand = np.where((X[:, 2] == Hh) & (X[:, 0] > 0) & (X[:, 0] < 1 << 23) & (X[:, 1] > 0) & (X[:, 1] < Hh))[0]; m = src['m_int'].copy(); m[cand[0], 2] = -1
out['m_z != 0 at a vertex on z=1/2'] = checks(mk('mz', m_int=m))
cand = np.where((X[:, 0] == 1 << 23) & (X[:, 1] > 0) & (X[:, 1] < Hh) & (X[:, 2] > 0) & (X[:, 2] < Hh))[0]; m = src['m_int'].copy(); m[cand[0], 1] = 1
out['m_y != 0 at a vertex on x=1'] = checks(mk('mx', m_int=m))
cand = np.where((X[:, 1] == 0) & (X[:, 0] > 0) & (X[:, 2] > 0))[0]; m = src['m_int'].copy(); m[cand[0], 1] = 1
out['m_y != 0 at a vertex on y=0'] = checks(mk('my0', m_int=m))
out['one tet removed'] = checks(mk('drop', tets=src['tets'][1:]))
# P2 fixed dofs on the outer faces (box logic vs cube logic)
D = L1.Data('box_B20.npz'); res_sp = {}
for s in ((0, 0, 0), (0, 1, 1), (1, 1, 1)):
    SP = B.SpaceP2(D, s); ea = np.array([e[0] for e in SP.edges]); eb = np.array([e[1] for e in SP.edges])
    Xn = np.concatenate([2 * D.Xi, D.Xi[ea] + D.Xi[eb]])          # node coordinates x 2 (edge midpoints exact)
    fx = SP.fixed[:-1].reshape(-1, 4); H2 = 2 * np.array(D.hi_int)
    on_outer = (Xn == H2[None]).any(1); outside = (Xn > H2[None]).any(1) | (Xn < 0).any(1)
    on_cube1 = (Xn == 2 * (1 << 23)).any(1)
    # parity on the symmetry planes, re-derived: phi_j = 0 on x_i = 0 iff s_i + delta_ij even; q = 0 on x_i = 0 iff s_i = 1
    ok_par = True
    for i in range(3):
        on0 = Xn[:, i] == 0
        for j in range(3):
            need = (s[i] + (i == j)) % 2 == 0
            if need and not fx[on0, j].all(): ok_par = False
        if s[i] == 1 and not fx[on0, 3].all(): ok_par = False
    # nothing else is fixed: a fixed node must lie on an outer face or on a symmetry plane
    on_any0 = (Xn == 0).any(1); extra = fx.any(1) & ~on_outer & ~on_any0
    res_sp[''.join(map(str, s))] = dict(nodes=int(len(Xn)), nodes_on_outer_faces=int(on_outer.sum()), all_fixed_on_outer=bool(fx[on_outer].all()),
        outer_nodes_cube_logic_would_leave_free=int((on_outer & ~on_cube1).sum()), nodes_outside_octant=int(outside.sum()), parity_fixing_ok=ok_par,
        fixed_nodes_off_special_planes=int(extra.sum()), gamma_free=bool(not SP.fixed[-1]), free=int(len(SP.free)), ndof=int(SP.ndof))
out['P2_fixed'] = res_sp
out['time_s'] = time.time() - t0
print(json.dumps(out, indent=1)); json.dump(out, open('mutate_tests.json', 'w'), indent=1)
