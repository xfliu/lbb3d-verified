#!/usr/bin/env python3
"""lbb3d_vertex.py -- vertex-cone study for the 3D multiplier method (inf-sup constant of the divergence).

EVERYTHING HERE IS FLOATING POINT (double precision); nothing is certified.

Sides:
  (U) multiplier side: conical piecewise linear multipliers m (homogeneous of degree 1, m = 0 on the faces of K),
      U(mesh) = min_m max_T lambda_max(W_T)  (semidefinite program, one 4x4 LMI per cone), W as in spec section 1.
  (L) trial side: angular quotient of admissible pairs homogeneous of degree -3/2 + i tau, computed
      (L-fe)  by a finite-element discretisation of the Mellin symbol of the Cosserat (Schur complement) operator,
      (L-tr)  by a Trefftz basis of exactly admissible pairs (functions adapted from lbb3d_trial.py, complex degree added).
Cones are unions of coordinate octants; the section of the cone is its intersection with the surface of the
cube [-1,1]^3, i.e. a union of unit squares on the planes x_i = +-1.

Subcommands: see main().
"""
import sys, os, json, time, math, argparse, itertools, csv
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# =====================================================================================================
# 0. cones, sections, symmetry groups
# =====================================================================================================
ALLOCT = [(a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)]
CONES = {
    'octant':  [(1, 1, 1)],
    'half':    [(a, b, 1) for a in (1, -1) for b in (1, -1)],                 # x3 > 0
    'quarter': [(1, 1, 1), (1, 1, -1)],                                       # x1 > 0, x2 > 0 (edge pi/2, no vertex)
    'lcone':   [(-1, 1, 1), (-1, -1, 1), (1, -1, 1)],                         # (sector 3pi/2 in x1,x2) x (x3 > 0)
    'fichera': [o for o in ALLOCT if o != (1, 1, 1)],                         # complement of the closed octant
}

def _perm(p):
    Q = np.zeros((3, 3)); 
    for i, j in enumerate(p): Q[i, j] = 1.0
    return Q

def group_of(cone):
    S3 = [_perm(p) for p in itertools.permutations(range(3))]
    sw = _perm((1, 0, 2)); I = np.eye(3); f3 = np.diag([1.0, 1.0, -1.0])
    if cone in ('octant', 'fichera'): return S3
    if cone == 'lcone': return [I, sw]
    if cone == 'quarter': return [I, sw, f3, sw @ f3]
    if cone == 'half':
        G = []
        for P in (I, sw):
            for a in (1, -1):
                for b in (1, -1):
                    G.append(np.diag([a, b, 1.0]) @ P)
        return G
    return [I]

def interior_mask(pts, octs, eps=1e-12):
    """pts (n,3): True where the point lies in the open cone = interior of the union of the closed octants."""
    octs = set(octs); bad = np.zeros(len(pts), bool)
    for o in ALLOCT:
        if o in octs: continue
        comp = np.ones(len(pts), bool)
        for c in range(3):
            comp &= (np.abs(pts[:, c]) < eps) | (np.sign(pts[:, c]) == o[c])
        bad |= comp
    return ~bad
interior_mask_fast = interior_mask

# =====================================================================================================
# 1. conical meshes: template on the unit square [0,1]^2 (axis corner at the origin), assembled on the section
# =====================================================================================================
def polar_radii(n, rho0, gamma, nrad=None):
    """radii a_0 = rho0 < ... < a_nrad = 1 (geometric); nrad is a multiple of 16 (so that 8 coarse ring bins nest and contain an even number of rings)."""
    if nrad is None:
        nrad = int(round(math.log(1 / rho0) / math.log(1 + gamma * math.pi / (2 * n))))
        nrad = max(16, 16 * int(math.ceil(nrad / 16)))
    a = rho0 ** (1 - np.arange(nrad + 1) / nrad); a[-1] = 1.0
    return a

def template_polar(n, rho0=0.02, gamma=1.0, diag='alt', nrad=None):
    """Triangulation of [0,1]^2, symmetric under a<->b. n = number of fan sectors of the full quadrant (even).
       Lower half {b<=a}: rays at angles k*pi/(2n), k=0..n/2, cut by the vertical lines a = a_j,
       a_1 = rho0 < ... < a_J = 1 geometric with ratio about 1+gamma*pi/(2n) (isotropic cells for gamma=1);
       first column = fan triangles with apex at the origin; other cells = trapezoids split by a diagonal
       ('alt': alternating, 'A'/'B': fixed, 'cross': 4 triangles with the cell centre)."""
    assert n % 2 == 0
    nh = n // 2; dphi = math.pi / (2 * n)
    t = np.tan(np.arange(nh + 1) * dphi); t[-1] = 1.0
    a = polar_radii(n, rho0, gamma, nrad); nrad = len(a) - 1
    J = nrad + 1
    pts = [(0.0, 0.0)]; idx = {}
    for j in range(J):
        for k in range(nh + 1):
            idx[(j, k)] = len(pts); pts.append((a[j], a[j] * t[k]))
    tris = []
    for k in range(nh):
        tris.append((0, idx[(0, k)], idx[(0, k + 1)]))
    for j in range(J - 1):
        for k in range(nh):
            p00, p10, p11, p01 = idx[(j, k)], idx[(j + 1, k)], idx[(j + 1, k + 1)], idx[(j, k + 1)]
            if diag == 'cross':
                c = len(pts); pts.append(tuple(0.25 * (np.array(pts[p00]) + pts[p10] + pts[p11] + pts[p01])))
                tris += [(p00, p10, c), (p10, p11, c), (p11, p01, c), (p01, p00, c)]
            else:
                dA = (diag == 'A') or (diag == 'alt' and (j + k) % 2 == 0)
                if dA: tris += [(p00, p10, p11), (p00, p11, p01)]
                else:  tris += [(p00, p10, p01), (p10, p11, p01)]
    pts = np.array(pts); tris = np.array(tris)
    # mirror to the upper half
    pm = pts[:, ::-1]
    allp = np.vstack([pts, pm]); allt = np.vstack([tris, tris[:, [0, 2, 1]] + len(pts)])
    return merge_nodes(allp, allt)

def merge_nodes(P, T, dec=11):
    key = np.round(P, dec) + 0.0
    u, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    first = np.zeros(len(u), int); first[inv[::-1]] = np.arange(len(P))[::-1]
    T2 = inv[T]
    T2 = T2[(T2[:, 0] != T2[:, 1]) & (T2[:, 1] != T2[:, 2]) & (T2[:, 0] != T2[:, 2])]
    return P[first], T2

def section_mesh(cone, tpl):
    """copy the template (pts2 (n,2), tris) to every unit square of the section of the cone. Returns rays (N,3), tris (M,3)."""
    p2, t2 = tpl
    P = []; T = []; off = 0
    for o in CONES[cone]:
        for i in range(3):
            j, k = [c for c in range(3) if c != i]
            Y = np.zeros((len(p2), 3)); Y[:, i] = o[i]; Y[:, j] = o[j] * p2[:, 0]; Y[:, k] = o[k] * p2[:, 1]
            P.append(Y); T.append(t2 + off); off += len(p2)
    P, T = merge_nodes(np.vstack(P), np.vstack(T))
    # orient: det[d1 d2 d3] > 0
    D = P[T]; s = np.linalg.det(D)
    T[s < 0] = T[s < 0][:, [0, 2, 1]]
    return P, T

def symmetry_reduce(P, T, G, dec=9):
    """orbits of nodes and triangles under the orthogonal matrices G (the mesh must be invariant).
       Returns rep (N,) node -> representative node, gidx (N,) with P[i] = G[gidx[i]] P[rep[i]],
       trep: indices of representative triangles, tmult: orbit sizes."""
    key = {tuple(k): i for i, k in enumerate(np.round(P, dec) + 0.0)}
    N = len(P); img = np.zeros((len(G), N), int)
    for g, Q in enumerate(G):
        PQ = np.round(P @ Q.T, dec) + 0.0
        img[g] = [key[tuple(k)] for k in PQ]
    rep = img.min(axis=0)
    gidx = np.zeros(N, int)
    for g in range(len(G)):
        # G[g] maps rep r to img[g][r]; want P[i] = G[g] P[rep[i]]
        ok = img[g][rep] == np.arange(N)
        gidx[ok & (gidx == 0)] = g
    assert np.allclose(np.einsum('nij,nj->ni', np.array(G)[gidx], P[rep]), P, atol=1e-8)
    tk = {}
    Ts = np.sort(T, axis=1)
    tkey = {tuple(k): i for i, k in enumerate(Ts)}
    trep = np.arange(len(T))
    for g in range(len(G)):
        im = np.sort(img[g][T], axis=1)
        trep = np.minimum(trep, [tkey[tuple(k)] for k in im])
    ur, cnt = np.unique(trep, return_counts=True)
    return rep, gidx, img, ur, cnt

# =====================================================================================================
# 2. multiplier SDP
# =====================================================================================================
W0 = np.diag([1.0, -1.0, -1.0, -1.0])
_TRI = [(i, j) for j in range(4) for i in range(j + 1)]          # upper triangle, column-wise (Clarabel order)

def svec(Wm):
    return np.array([Wm[..., i, j] * (1.0 if i == j else math.sqrt(2.0)) for (i, j) in _TRI]).T

def smat(v):
    v = np.asarray(v); Wm = np.zeros(v.shape[:-1] + (4, 4))
    for q, (i, j) in enumerate(_TRI):
        s = 1.0 if i == j else 1 / math.sqrt(2.0)
        Wm[..., i, j] = v[..., q] * s; Wm[..., j, i] = v[..., q] * s
    return Wm

def W_of_A(A):
    """W (..,4,4) from Dm = A (..,3,3), (Dm)_ij = d_j m_i; spec section 1."""
    A = np.asarray(A); sh = A.shape[:-2]
    W = np.zeros(sh + (4, 4))
    div = np.trace(A, axis1=-2, axis2=-1)
    curl = np.stack([A[..., 2, 1] - A[..., 1, 2], A[..., 0, 2] - A[..., 2, 0], A[..., 1, 0] - A[..., 0, 1]], axis=-1)
    W[..., 0, 0] = 1 - div / 2
    W[..., 0, 1:] = -curl / 2; W[..., 1:, 0] = -curl / 2
    W[..., 1:, 1:] = (-1 + div / 2)[..., None, None] * np.eye(3) - (A + np.swapaxes(A, -1, -2)) / 2
    return W

def _Lten():
    L = np.zeros((10, 3, 3))
    for k in range(3):
        for j in range(3):
            E = np.zeros((3, 3)); E[k, j] = 1.0
            L[:, k, j] = svec(W_of_A(E) - W0)
    return L
LTEN = _Lten()

class ConeProblem:
    """mesh + boundary + symmetry data of the multiplier problem on a cone."""
    def __init__(self, cone, P, T, use_sym=True):
        self.cone = cone; self.P = P; self.T = T
        G = group_of(cone) if use_sym else [np.eye(3)]
        self.G = np.array(G)
        self.rep, self.gidx, self.img, self.trep, self.tmult = symmetry_reduce(P, T, G)
        self.inter = interior_mask(P, CONES[cone])
        # allowed subspace at representative nodes: fixed space of the stabiliser, zero on the boundary
        self.reps = np.unique(self.rep)
        self.basis = {}; self.off = {}; nv = 0
        for r in self.reps:
            if not self.inter[r]: continue
            st = [g for g in range(len(G)) if self.img[g][r] == r]
            Pm = np.mean(self.G[st], axis=0)
            u, s, vt = np.linalg.svd(Pm)
            B = u[:, s > 0.5]
            if B.shape[1] == 0: continue
            self.basis[r] = B; self.off[r] = nv; nv += B.shape[1]
        self.nvar = nv
        self.Dinv = np.linalg.inv(np.swapaxes(P[T], 1, 2))      # D = [d1 d2 d3] columns; Dinv rows v
        self.build()

    def build(self):
        """sparse matrix C (10*nt, nvar) with svec(W_T - W0) = C y for the representative cones."""
        rows = []; cols = []; vals = []
        for q, ti in enumerate(self.trep):
            for v in range(3):
                i = self.T[ti, v]; r = self.rep[i]
                if r not in self.basis: continue
                QB = self.G[self.gidx[i]] @ self.basis[r]             # (3, k): M_i = QB y_r
                co = np.einsum('qkj,kc,j->qc', LTEN, QB, self.Dinv[ti, v])   # (10, k)
                k = QB.shape[1]
                rr = np.repeat(10 * q + np.arange(10), k); cc = np.tile(self.off[r] + np.arange(k), 10)
                rows.append(rr); cols.append(cc); vals.append(co.ravel())
        nt = len(self.trep)
        if rows:
            self.C = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(10 * nt, self.nvar))
        else:
            self.C = sp.csc_matrix((10 * nt, self.nvar))

    def nodal(self, y):
        """nodal values M (N,3) of the multiplier on all rays from the reduced vector y."""
        Mr = np.zeros((len(self.P), 3))
        for r, B in self.basis.items():
            Mr[r] = B @ y[self.off[r]:self.off[r] + B.shape[1]]
        return np.einsum('nij,nj->ni', self.G[self.gidx], Mr[self.rep])

    def posteriori(self, M):
        """independent recomputation: Dm on every cone of the full mesh from nodal values, lambda_max(W_T)."""
        D = np.swapaxes(self.P[self.T], 1, 2); Mm = np.swapaxes(M[self.T], 1, 2)
        A = np.linalg.solve(np.swapaxes(D, 1, 2), np.swapaxes(Mm, 1, 2)); A = np.swapaxes(A, 1, 2)   # A D = Mm
        lam = np.linalg.eigvalsh(W_of_A(A))
        bmax = float(np.abs(M[~self.inter]).max()) if (~self.inter).any() else 0.0
        return lam[:, -1], lam[:, 0], A, bmax

    def solve(self, solver='clarabel', verbose=False, tol=1e-9, max_iter=300):
        nt = len(self.trep); nvar = self.nvar + 1
        Ivec = svec(np.eye(4)); 
        # s = t I - W0 - C y  in PSD   <=>   [C, -Ivec] x + s = -svec(W0)
        tcol = sp.csc_matrix((np.tile(-Ivec, nt), (np.arange(10 * nt), np.zeros(10 * nt, int))), shape=(10 * nt, 1))
        A = sp.hstack([self.C, tcol], format='csc'); b = np.tile(-svec(W0), nt)
        q = np.zeros(nvar); q[-1] = 1.0
        t0 = time.time()
        if solver == 'clarabel':
            import clarabel
            st = clarabel.DefaultSettings(); st.verbose = verbose; st.max_iter = max_iter
            st.tol_gap_abs = tol; st.tol_gap_rel = tol; st.tol_feas = tol
            sol = clarabel.DefaultSolver(sp.csc_matrix((nvar, nvar)), q, A, b, [clarabel.PSDTriangleConeT(4)] * nt, st).solve()
            x = np.array(sol.x); z = np.array(sol.z)
            info = dict(solver='clarabel', status=str(sol.status), iterations=int(sol.iterations), obj_primal=float(sol.obj_val),
                        obj_dual=float(sol.obj_val_dual), r_prim=float(sol.r_prim), r_dual=float(sol.r_dual), solve_time=float(sol.solve_time))
        elif solver == 'scs':
            import scs
            # SCS uses lower-triangle column-wise ordering; for 4x4 reorder rows
            lo = [(i, j) for j in range(4) for i in range(j, 4)]
            perm = np.array([_TRI.index((min(i, j), max(i, j))) for (i, j) in lo])
            rowp = (10 * np.arange(nt)[:, None] + perm[None, :]).ravel()
            data = dict(P=sp.csc_matrix((nvar, nvar)), A=A[rowp].tocsc(), b=b[rowp], c=q)
            s = scs.SCS(data, dict(s=[4] * nt), verbose=verbose, eps_abs=tol, eps_rel=tol, max_iters=200000)
            sol = s.solve(); x = np.array(sol['x']); z = np.zeros(10 * nt); z[rowp] = sol['y']
            info = dict(solver='scs', status=str(sol['info']['status']), iterations=int(sol['info']['iter']), obj_primal=float(sol['info']['pobj']),
                        obj_dual=float(sol['info']['dobj']), r_prim=float(sol['info']['res_pri']), r_dual=float(sol['info']['res_dual']),
                        solve_time=float(sol['info']['solve_time']) / 1e3)
        else:
            raise ValueError(solver)
        info['wall'] = time.time() - t0
        y = x[:-1]; t = float(x[-1])
        Z = smat(z.reshape(nt, 10))                      # dual PSD matrices of the representative cones (sum of traces = 1)
        M = self.nodal(y)
        lmax, lmin, Aall, bmax = self.posteriori(M)
        info.update(t=t, U_post=float(lmax.max()), min_lambda_min=float(lmin.min()), boundary_max=bmax,
                    n_cones=int(len(self.T)), n_cones_reduced=int(nt), n_rays=int(len(self.P)), n_var=int(self.nvar),
                    binding_frac=float(np.mean(lmax > lmax.max() - 1e-6)), group_order=int(len(self.G)))
        # dual checks: trace normalisation, PSD, stationarity C^T z = 0, dual objective
        zz = z.reshape(nt, 10)
        ez = np.linalg.eigvalsh(Z)
        info.update(dual_trace=float(np.trace(Z, axis1=1, axis2=2).sum()), dual_min_eig=float(ez.min()),
                    dual_stat=float(np.abs(self.C.T @ z).max()) if self.nvar else 0.0,
                    dual_obj_recomputed=float(np.einsum('nij,ij->', Z, W0)))
        return dict(info=info, y=y, M=M, Z=Z, lmax=lmax, lmin=lmin)

def fan_value(omega, n):
    return abs(math.sin(omega)) / (n * math.sin(omega / n))

# =====================================================================================================
# 3. trial side, discretisation (L-fe): finite elements for the Mellin symbol of the Cosserat operator
#
#   Homogeneous extension from the section Sigma (cube surface part): f(x) = rho(x)^nu ft(x/rho(x)), rho = max_i |x_i|.
#   velocity v = rho^nu Vt, nu = -1/2 + i tau, Vt in H^1_0(Sigma)^3 (continuous Q_p, GLL nodes, zero on the faces of K);
#   pressure q = rho^(nu-1) Qt, Qt in L^2(Sigma) (discontinuous: tensor Legendre Q_pq in the reference square of each element).
#   On the face x_i = o_i (unit normal n = o_i e_i, in-face coordinates (x_j, x_k)):
#       grad f = e_j d_j ft + e_k d_k ft + n (nu ft - x_j d_j ft - x_k d_k ft),
#   and for G homogeneous of degree -3:  int_{K cap S^2} G dS = int_Sigma G dA   (since y.n = 1 on every face).
#   a(V,W) = int_Sigma grad v : conj(grad w),  b(V,Q) = int_Sigma div v conj(Q),  m(Q,Q) = int_Sigma |Qt|^2.
#   beta_h(tau)^2 = smallest eigenvalue of S = B A^-1 B^H Mq^-1;  kappa_h(tau) = 1 - 2 beta_h^2.
#   Extremal pair (degree -3/2 + i tau): h = Q - div v, g = -curl v.
#   Mesh of each unit square (axis corner at the origin): conforming geometric mesh, layers [0,s^k]^2 minus [0,s^(k+1)]^2
#   cut along the diagonal into two trapezoids (bilinear elements), k = 0..nlay-1, plus the corner square; s = 1/2.
# =====================================================================================================
def gll_nodes(p):
    c = np.zeros(p + 1); c[p] = 1.0
    r = np.polynomial.legendre.legroots(np.polynomial.legendre.legder(c))
    return 0.5 * (np.concatenate([[-1.0], np.sort(r), [1.0]]) + 1.0)

def lagrange_tab(nodes, x):
    """values and derivatives at x in [0,1] of the Lagrange basis on the given nodes"""
    p = len(nodes) - 1
    V = np.polynomial.legendre.legvander(2 * nodes - 1, p); Vi = np.linalg.inv(V)
    Vx = np.polynomial.legendre.legvander(2 * x - 1, p)
    D = np.zeros((p + 1, p + 1))
    for k in range(p + 1):
        c = np.zeros(p + 1); c[k] = 1.0
        dc = np.polynomial.legendre.legder(c)
        D[:len(dc), k] = dc
    return Vx @ Vi, 2 * Vx @ D @ Vi

def legendre_on_tab(pq, x):
    return np.polynomial.legendre.legvander(2 * x - 1, pq) * np.sqrt(2 * np.arange(pq + 1) + 1)

def fe_template(nlay, sub=1, s=0.5):
    """conforming geometric quadrilateral mesh of [0,1]^2 towards the origin. Returns (ne, 4, 2): corners c00, c10, c11, c01."""
    el = []
    for k in range(nlay):
        ro, ri = s ** k, s ** (k + 1)
        el.append([(ri, 0.0), (ro, 0.0), (ro, ro), (ri, ri)])
        el.append([(0.0, ri), (ri, ri), (ro, ro), (0.0, ro)])
    r = s ** nlay
    el.append([(0.0, 0.0), (r, 0.0), (r, r), (0.0, r)])
    out = []
    for c in el:
        c = np.array(c)
        def X(xi, et): return (1 - xi) * (1 - et) * c[0] + xi * (1 - et) * c[1] + xi * et * c[2] + (1 - xi) * et * c[3]
        for i in range(sub):
            for j in range(sub):
                out.append([X(i / sub, j / sub), X((i + 1) / sub, j / sub), X((i + 1) / sub, (j + 1) / sub), X(i / sub, (j + 1) / sub)])
    return np.array(out)

def bilin(c, xi, et):
    """bilinear map and its Jacobian: returns a, b, J (n,2,2) with J[:, r, s] = d(a,b)_r / d(xi,eta)_s, det"""
    x = ((1 - xi) * (1 - et))[:, None] * c[0] + (xi * (1 - et))[:, None] * c[1] + (xi * et)[:, None] * c[2] + ((1 - xi) * et)[:, None] * c[3]
    dxi = (1 - et)[:, None] * (c[1] - c[0]) + et[:, None] * (c[2] - c[3])
    det_ = (1 - xi)[:, None] * (c[3] - c[0]) + xi[:, None] * (c[2] - c[1])
    J = np.stack([dxi, det_], axis=2)
    return x[:, 0], x[:, 1], J, J[:, 0, 0] * J[:, 1, 1] - J[:, 0, 1] * J[:, 1, 0]

class CosseratFE:
    def __init__(self, cone, p, pq, nlay, sub=1, tau=0.0, nq=None):
        self.cone = cone; self.p = p; self.pq = pq; self.tau = tau
        cplx = (tau != 0.0); self.dtype = complex if cplx else float
        nu = (-0.5 + 1j * tau) if cplx else -0.5
        tpl = fe_template(nlay, sub)
        nq = nq or (p + 3)
        xg, wg = np.polynomial.legendre.leggauss(nq); xg = 0.5 * (xg + 1); wg = 0.5 * wg
        nodes = gll_nodes(p)
        Lv, Ld = lagrange_tab(nodes, xg)                 # (nq, p+1)
        Pl = legendre_on_tab(pq, xg)                     # (nq, pq+1)
        nb = (p + 1) ** 2; npq = (pq + 1) ** 2
        V2 = np.einsum('qa,rb->qrab', Lv, Lv).reshape(nq * nq, nb)
        Dx0 = np.einsum('qa,rb->qrab', Ld, Lv).reshape(nq * nq, nb)
        De0 = np.einsum('qa,rb->qrab', Lv, Ld).reshape(nq * nq, nb)
        Psi0 = np.einsum('qa,rb->qrab', Pl, Pl).reshape(nq * nq, npq)
        XI = np.repeat(xg, nq); ETA = np.tile(xg, nq); W2 = np.outer(wg, wg).ravel()
        NX = np.repeat(nodes, p + 1); NE = np.tile(nodes, p + 1)
        els = []            # (octant, i, j, k, corners)
        for o in CONES[cone]:
            for i in range(3):
                j, k = [c for c in range(3) if c != i]
                for c in tpl:
                    els.append((o, i, j, k, c))
        ne = len(els); self.els = els; self.ne = ne
        X = np.zeros((ne, nb, 3))
        for e, (o, i, j, k, c) in enumerate(els):
            a, b, _, _ = bilin(c, NX, NE)
            X[e, :, i] = o[i]; X[e, :, j] = o[j] * a; X[e, :, k] = o[k] * b
        key = np.round(X.reshape(-1, 3), 10) + 0.0
        u, inv = np.unique(key, axis=0, return_inverse=True); inv = inv.ravel()
        inter = interior_mask_fast(u, CONES[cone])
        free = -np.ones(len(u), int); free[inter] = np.arange(inter.sum())
        self.gdof = free[inv].reshape(ne, nb); self.N = int(inter.sum()); self.Nq = ne * npq
        rA = []; cA = []; vA = []; rB = [[], [], []]; cB = [[], [], []]; vB = [[], [], []]
        mq = np.zeros((ne, npq, npq))
        self.quadY = np.zeros((ne, nq * nq, 3)); self.quadW = np.zeros((ne, nq * nq))
        for e, (o, i, j, k, c) in enumerate(els):
            a, b, J, dJ = bilin(c, XI, ETA)
            # d/da, d/db = J^-T (d/dxi, d/deta)
            Da = (J[:, 1, 1, None] * Dx0 - J[:, 1, 0, None] * De0) / dJ[:, None]
            Db = (-J[:, 0, 1, None] * Dx0 + J[:, 0, 0, None] * De0) / dJ[:, None]
            G = [None] * 3
            G[j] = o[j] * Da; G[k] = o[k] * Db
            G[i] = o[i] * (nu * V2 - a[:, None] * Da - b[:, None] * Db)
            w = W2 * np.abs(dJ)
            self.quadW[e] = w; self.quadY[e, :, i] = o[i]; self.quadY[e, :, j] = o[j] * a; self.quadY[e, :, k] = o[k] * b
            Ae = sum((Gc.conj().T * w) @ Gc for Gc in G)
            gd = self.gdof[e]; m = gd >= 0; nm = int(m.sum())
            rA.append(np.repeat(gd[m], nm)); cA.append(np.tile(gd[m], nm)); vA.append(Ae[np.ix_(m, m)].ravel())
            mq[e] = (Psi0.T * w) @ Psi0
            for cc in range(3):
                Be = (Psi0.T * w) @ G[cc][:, m]
                rB[cc].append(np.repeat(e * npq + np.arange(npq), nm)); cB[cc].append(np.tile(gd[m], npq)); vB[cc].append(Be.ravel())
        self.A = sp.csc_matrix((np.concatenate(vA), (np.concatenate(rA), np.concatenate(cA))), shape=(self.N, self.N), dtype=self.dtype)
        # orthonormalise the pressure basis elementwise: Psi_on = Psi0 R^-T with mq = R^T R (Cholesky)
        self.Rinv = np.linalg.inv(np.linalg.cholesky(mq))          # (ne, npq, npq): L^-1, new basis coefficients c_on = L^T c
        blocks = sp.block_diag([self.Rinv[e] for e in range(ne)], format='csr')
        self.B = [blocks @ sp.csr_matrix((np.concatenate(vB[c]), (np.concatenate(rB[c]), np.concatenate(cB[c]))), shape=(self.Nq, self.N), dtype=self.dtype) for c in range(3)]
        self.tab = dict(nu=nu, nodes=nodes, nq=nq, V2=V2, Dx0=Dx0, De0=De0, Psi0=Psi0)
        self.lu = spla.splu(self.A)

    def Sop(self, q):
        out = np.zeros(self.Nq, dtype=self.dtype)
        for c in range(3):
            out += self.B[c] @ self.lu.solve(self.B[c].conj().T @ q)
        return out

    def solve(self, k=3, tol=1e-12, dense_below=3000):
        if self.Nq <= dense_below:
            S = np.zeros((self.Nq, self.Nq), dtype=self.dtype)
            for c in range(3):
                Bc = self.B[c].toarray()
                S += Bc @ self.lu.solve(np.ascontiguousarray(Bc.conj().T))
            S = 0.5 * (S + S.conj().T)
            ev, EV = np.linalg.eigh(S); ev = ev[:k]; EV = EV[:, :k]; nmv = 0
        else:
            cnt = [0]
            def mv(q):
                cnt[0] += 1; return self.Sop(q.astype(self.dtype))
            op = spla.LinearOperator((self.Nq, self.Nq), matvec=mv, dtype=self.dtype)
            ev, EV = spla.eigsh(op, k=k, which='SA', tol=tol, ncv=max(60, 6 * k), maxiter=50000)
            o = np.argsort(ev); ev = ev[o]; EV = EV[:, o]; nmv = cnt[0]
        self.ev = ev; self.EV = EV
        return dict(cone=self.cone, tau=self.tau, p=self.p, pq=self.pq, n_el=self.ne, n_vel_scalar=self.N, n_pres=self.Nq,
                    beta2=[float(v) for v in ev], kappa=[float(1 - 2 * v) for v in ev], matvecs=nmv)

    def pair_at_quad(self, idx=0):
        """extremal pair F = (h, g) = (Q - div v, -curl v) at the element quadrature points: (ne, nq2, 4), with points and weights.
           Also returns the quotient of this (not exactly admissible) pair."""
        q = self.EV[:, idx].astype(self.dtype)
        V = [self.lu.solve(self.B[c].conj().T @ q) for c in range(3)]
        t = self.tab; nb = (self.p + 1) ** 2; npq = (self.pq + 1) ** 2; nu = t['nu']
        XI = None
        nq = t['nq']; xg, wg = np.polynomial.legendre.leggauss(nq); xg = 0.5 * (xg + 1)
        XI = np.repeat(xg, nq); ETA = np.tile(xg, nq)
        F = np.zeros((self.ne, nq * nq, 4), dtype=self.dtype); Vq = np.zeros((self.ne, nq * nq, 3), dtype=self.dtype)
        for e, (o, i, j, k, c) in enumerate(self.els):
            a, b, J, dJ = bilin(c, XI, ETA)
            Da = (J[:, 1, 1, None] * t['Dx0'] - J[:, 1, 0, None] * t['De0']) / dJ[:, None]
            Db = (-J[:, 0, 1, None] * t['Dx0'] + J[:, 0, 0, None] * t['De0']) / dJ[:, None]
            G = [None] * 3
            G[j] = o[j] * Da; G[k] = o[k] * Db; G[i] = o[i] * (nu * t['V2'] - a[:, None] * Da - b[:, None] * Db)
            gd = self.gdof[e]; m = gd >= 0
            Vl = np.zeros((3, nb), dtype=self.dtype)
            for cc in range(3): Vl[cc, m] = V[cc][gd[m]]
            gr = [[G[d] @ Vl[cc] for d in range(3)] for cc in range(3)]            # gr[c][d] = d_d v_c
            div = gr[0][0] + gr[1][1] + gr[2][2]
            Q = t['Psi0'] @ (self.Rinv[e].T @ q[e * npq:(e + 1) * npq])
            F[e, :, 0] = Q - div
            for cc in range(3): Vq[e, :, cc] = t['V2'] @ Vl[cc]
            F[e, :, 1] = -(gr[2][1] - gr[1][2]); F[e, :, 2] = -(gr[0][2] - gr[2][0]); F[e, :, 3] = -(gr[1][0] - gr[0][1])
        w = self.quadW
        hh = float(np.sum(w * np.abs(F[:, :, 0]) ** 2)); gg = float(np.sum(w[:, :, None] * np.abs(F[:, :, 1:]) ** 2))
        # helicity density v . curl v of the Cosserat velocity (real case): g = -curl v
        hel = -np.real(np.sum(Vq * np.conj(F[:, :, 1:]), axis=2))
        nv = float(np.sum(w[:, :, None] * np.abs(Vq) ** 2))
        Yq = self.quadY
        sgn = np.sign((Yq[:, :, 0] - Yq[:, :, 1]) * (Yq[:, :, 1] - Yq[:, :, 2]) * (Yq[:, :, 2] - Yq[:, :, 0]))
        self.helicity = dict(helicity_abs_rel=float(np.sum(w * np.abs(hel)) / math.sqrt(nv * gg)),
                             helicity_signed_rel=float(np.sum(w * hel) / math.sqrt(nv * gg)),
                             helicity_oddsign_rel=float(np.sum(w * sgn * hel) / math.sqrt(nv * gg)),
                             # first-order gain of the relaxed (rank-one, div T = 0) problem in the direction alpha = eps * s(x)/rho,
                             # s = sign((x1-x2)(x2-x3)(x3-x1)):  d kappa / d eps = 4 (1 - beta^2) int s v.curl v / ||F||^2
                             kappa_prime_oddsign=float(4 * (1 - self.ev[idx]) * np.sum(w * sgn * hel) / (hh + gg)),
                             kappa_prime_abs=float(4 * (1 - self.ev[idx]) * np.sum(w * np.abs(hel)) / (hh + gg)))
        return F, self.quadY, w, (hh - gg) / (hh + gg)

# =====================================================================================================
# 4. trial side, discretisation (L-tr): Trefftz basis of exactly admissible homogeneous pairs (octant only)
#    (functions adapted from lbb3d_trial.py of the trial track; complex degree and both azimuthal signs added)
#    potentials u = r^mu P_mu^{-alpha}(cos theta) e^{+-i alpha phi}, mu = -1/2 + i tau, harmonic;
#    pairs P_0(u) = (0, grad u), P_j(u) = (d_j u, grad u x e_j), homogeneous of degree -3/2 + i tau;
#    'regular': axis = diagonal (1,1,1)/sqrt 3, alpha = 0..M;  'edge-singular': axis = e_c (each edge), alpha non-integer > 0.
#    Complex linear span; Hermitian forms int_S (|h|^2 -+ |g|^2) dS by graded quadrature on the spherical triangle.
# =====================================================================================================
def graded_rule(Lg, sigma, K, p):
    xg, wg = np.polynomial.legendre.leggauss(p)
    br = [Lg * sigma ** k for k in range(K + 1)] + [0.0]
    S = []; W = []
    for k in range(K + 1):
        hi, lo = br[k], br[k + 1]
        S.append(0.5 * (hi - lo) * xg + 0.5 * (hi + lo)); W.append(0.5 * (hi - lo) * wg)
    return np.concatenate(S), np.concatenate(W)

def octant_quadrature(sigma, K, p):
    """quadrature on {x in S^2, x_i > 0}, geometrically graded towards the three corners; weights sum to pi/2."""
    s, w = graded_rule(1.0, sigma, K, p)
    S, T = np.meshgrid(s, s, indexing='ij'); WW = (w[:, None] * w[None, :]).ravel()
    S = S.ravel(); T = T.ravel()
    E = np.eye(3); C = np.ones(3) / 3
    pts = []; wts = []
    for i in range(3):
        V = E[i]; M1 = 0.5 * (E[i] + E[(i + 1) % 3]); M2 = 0.5 * (E[i] + E[(i + 2) % 3])
        X = ((1 - S) * (1 - T))[:, None] * V + (S * (1 - T))[:, None] * M1 + ((1 - S) * T)[:, None] * M2 + (S * T)[:, None] * C
        Xs = (1 - T)[:, None] * (M1 - V) + T[:, None] * (C - M2)
        Xt = (1 - S)[:, None] * (M2 - V) + S[:, None] * (C - M1)
        det = np.abs(np.einsum('ni,ni->n', X, np.cross(Xs, Xt)))
        nrm = np.linalg.norm(X, axis=1)
        pts.append(X / nrm[:, None]); wts.append(WW * det / nrm ** 3)
    return np.vstack(pts), np.concatenate(wts)

def hyp_series(mu, alpha, t, nterms=90):
    c = 1.0
    F = np.ones_like(t, dtype=complex); dF = np.zeros_like(t, dtype=complex); tk = np.ones_like(t)
    for k in range(nterms):
        c = c * (k - mu) * (k + mu + 1) / ((k + 1 + alpha) * (k + 1))
        dF = dF + (k + 1) * c * tk
        tk = tk * t
        F = F + c * tk
    return F, dF

def cone_potential(frame, alpha, sgn, x, mu):
    """grad u at unit points x for u = r^mu P_mu^{-alpha}(cos theta) e^{i sgn alpha phi} about the axis frame[2]."""
    ex, ey, ez = frame
    ct = x @ ez; sx = x @ ex; sy = x @ ey
    st = np.sqrt(sx * sx + sy * sy)
    phi = np.arctan2(sy, sx)
    Tn = st / (1 + ct); t = st * st / (2 * (1 + ct))
    F, dF = hyp_series(mu, alpha, t)
    eia = np.exp(1j * sgn * alpha * phi)
    if alpha == 0:
        Ta = np.ones_like(Tn); Tam1 = np.zeros_like(Tn)
    else:
        Ta = Tn ** alpha; Tam1 = alpha * Tn ** (alpha - 1)
    u = Ta * F * eia
    dth = (Tam1 * F / (1 + ct) + Ta * dF * st / 2) * eia
    dph = 1j * sgn * Tam1 * F * eia / (1 + ct)
    stc = np.where(st > 0, st, 1.0)
    cph = sx / stc; sph = sy / stc
    eth = (ct * cph)[:, None] * ex + (ct * sph)[:, None] * ey - st[:, None] * ez
    eph = (-sph)[:, None] * ex + cph[:, None] * ey
    return mu * u[:, None] * x + dth[:, None] * eth + dph[:, None] * eph

def pairs_from_grad(G):
    z = np.zeros(G.shape[0], dtype=complex)
    return [np.stack([z, G[:, 0], G[:, 1], G[:, 2]], axis=1), np.stack([G[:, 0], z, G[:, 2], -G[:, 1]], axis=1),
            np.stack([G[:, 1], -G[:, 2], z, G[:, 0]], axis=1), np.stack([G[:, 2], G[:, 1], -G[:, 0], z], axis=1)]

def octant_frames():
    E = np.eye(3); n = np.ones(3) / math.sqrt(3)
    a = np.cross(n, [0.3, -0.5, 0.8]); a /= np.linalg.norm(a)
    return (a, np.cross(n, a), n), [(E[(c + 1) % 3], E[(c + 2) % 3], E[c]) for c in range(3)]

def trefftz_basis(M, alphas, x, tau=0.0):
    """complex pair functions at unit points x: (n, 4, nf)"""
    mu = -0.5 + 1j * tau
    reg, sing = octant_frames(); cols = []
    def add(frame, alpha):
        for sgn in ((1,) if alpha == 0 else (1, -1)):
            for Pp in pairs_from_grad(cone_potential(frame, alpha, sgn, x, mu)):
                cols.append(Pp)
    for m in range(M + 1): add(reg, float(m))
    for fr in sing:
        for al in alphas: add(fr, al)
    return np.stack(cols, axis=2)

class TrefftzOctant:
    def __init__(self, M, alphas, tau=0.0, quad=(0.15, 40, 20), rtol=1e-10):
        self.M = M; self.alphas = list(alphas); self.tau = tau
        x, w = octant_quadrature(*quad)
        B = trefftz_basis(M, alphas, x, tau); n, _, nf = B.shape
        A = (B * np.sqrt(w)[:, None, None]).transpose(1, 0, 2).reshape(4 * n, nf); del B
        self.cn = np.linalg.norm(A, axis=0); A = A / self.cn
        Q, R = np.linalg.qr(A); del A
        U, sv, Vh = np.linalg.svd(R)
        keep = sv > rtol * sv[0]
        Bh = Q[:n] @ U[:, keep]
        Nm = 2 * Bh.conj().T @ Bh - np.eye(int(keep.sum()))
        ev, EV = np.linalg.eigh(0.5 * (Nm + Nm.conj().T))
        self.ev = ev[::-1]; self.nf = nf; self.kept = int(keep.sum()); self.nq = n
        # coefficients of the top eigenfunction in the (unnormalised) basis: A_raw c = Q U_keep e  =>  c = R^-1 U_keep e / cn
        e = EV[:, -1]
        self.coef = (Vh.conj().T[:, keep] @ (e / sv[keep])) / self.cn

    def result(self):
        return dict(tau=self.tau, M=self.M, n_alpha=len(self.alphas), nf=self.nf, kept=self.kept, nq=self.nq,
                    kappa=[float(v) for v in self.ev[:3]])

    def eval_pair(self, Y):
        """top eigen-pair at arbitrary points Y (n,3) of the open octant (homogeneous of degree -3/2 + i tau), normalised to
           int_S |F|^2 dS = 1.  Returns (n,4) complex."""
        r = np.linalg.norm(Y, axis=1)
        B = trefftz_basis(self.M, self.alphas, Y / r[:, None], self.tau)
        return (B @ self.coef) * (r ** (-1.5 + 1j * self.tau))[:, None]

def trefftz_cached(M, alphas, quad, fn=None):
    """top eigen-pair of the octant at tau = 0, coefficients cached on disk (so that parallel jobs do not rebuild it)."""
    fn = fn or 'trefftz_coef_M%d_a%d.npz' % (M, len(alphas))
    obj = TrefftzOctant.__new__(TrefftzOctant); obj.M = M; obj.alphas = list(alphas); obj.tau = 0.0
    if os.path.exists(fn):
        d = np.load(fn); obj.coef = d['coef']; obj.ev = d['ev']
    else:
        full = TrefftzOctant(M, alphas, 0.0, quad=tuple(quad)); obj.coef = full.coef; obj.ev = full.ev
        np.savez(fn + '.tmp.npz', coef=obj.coef, ev=obj.ev, quad=np.array(quad)); os.replace(fn + '.tmp.npz', fn)
    return obj

ALPHA6 = [0.25, 0.5, 0.75, 1.25, 1.5, 1.75]
ALPHA12 = [k / 4 for k in range(1, 17) if k % 4]

# =====================================================================================================
# 5. duality: dual matrices of the SDP versus the moment matrices int_T F F^T of an angular pair
#
#   Primal:  min t  s.t.  t I - W_0 - sum_j y_j W'_{T,j} >= 0 for every cone T   (W_T = W_0 + sum_j y_j W'_{T,j}).
#   Dual:    max sum_T <Z_T, W_0>  s.t.  Z_T >= 0 (4x4),  sum_T tr Z_T = 1,  sum_T <Z_T, W'_{T,j}> = 0 for every nodal dof j.
#   With Z = [[a, b^T],[b, C]] and the stress tensor  T(Z) = C + (a - tr C)/2 I - [b]_x  (linear in Z, T(F F^T) = T_ij of spec 1)
#   the last condition reads  sum_T T(Z_T) : D(phi_j)|_T = 0,  i.e. the piecewise constant stress field is discretely
#   divergence free against the conical hat functions phi_j vanishing on the faces of K.  Z_T = int_T F F^T / int_S |F|^2
#   is dual feasible for every admissible F homogeneous of degree -3/2 (exactly; then the dual objective is the angular quotient).
# =====================================================================================================
def triangle_quadrature(Y3, apex_axis, ng=6, K=12, sigma=0.2):
    """quadrature points/weights on flat triangles Y3 (nt,3,3) (vertices). apex_axis (nt,) bool: vertex 0 is a singular
       axis point -> geometrically graded radial rule from vertex 0; else plain Duffy-Gauss. Returns pts (nt,nq,3), w (nt,nq)."""
    xg, wg = np.polynomial.legendre.leggauss(ng); xg = 0.5 * (xg + 1); wg = 0.5 * wg
    out_p = [None] * len(Y3); out_w = [None] * len(Y3)
    def rule(rs, rw):
        R = np.repeat(rs, ng); RW = np.repeat(rw, ng); S = np.tile(xg, len(rs)); SW = np.tile(wg, len(rs))
        return R, S, RW * SW * R
    r1, w1 = xg, wg
    r2, w2 = graded_rule(1.0, sigma, K, ng)
    res = {}
    for flag, (rs, rw) in ((False, (r1, w1)), (True, (r2, w2))):
        idx = np.where(apex_axis == flag)[0]
        if len(idx) == 0: continue
        R, S, Wt = rule(rs, rw)
        v0 = Y3[idx, 0]; e1 = Y3[idx, 1] - v0; e2 = Y3[idx, 2] - v0
        pts = v0[:, None, :] + R[None, :, None] * ((1 - S)[None, :, None] * e1[:, None, :] + S[None, :, None] * e2[:, None, :])
        area2 = np.linalg.norm(np.cross(e1, e2), axis=1)
        res[flag] = (idx, pts, area2[:, None] * Wt[None, :])
    return res

def moment_matrices(pr, pair_fn, chunk=60000):
    """Z^F_T = orbit size * int_T Re(F F^H) dA for the representative cones of the ConeProblem pr (normalised so that the
       traces sum to 1), for the pair F given by pair_fn(points (n,3)) -> (n,4)."""
    T = pr.T[pr.trep]; Y3 = pr.P[T].copy()
    isax = (np.abs(pr.P) > 1e-12).sum(axis=1) == 1                # axis points (one nonzero coordinate)
    ax = isax[T]
    for q in range(len(T)):                                       # rotate the axis vertex to position 0
        if ax[q].any():
            k = int(np.argmax(ax[q])); Y3[q] = np.roll(Y3[q], -k, axis=0)
    apex = ax.any(axis=1)
    ZF = np.zeros((len(T), 4, 4))
    for flag, (idx, pts, w) in triangle_quadrature(Y3, apex).items():
        nq = pts.shape[1]
        for s in range(0, len(idx), max(1, chunk // nq)):
            sl = slice(s, s + max(1, chunk // nq))
            F = pair_fn(pts[sl].reshape(-1, 3)).reshape(-1, nq, 4)
            ZF[idx[sl]] = np.einsum('tq,tqi,tqj->tij', w[sl], F, F.conj()).real
    ZF *= pr.tmult[:, None, None]
    return ZF / np.trace(ZF, axis1=1, axis2=2).sum()

def cell_labels(pr, n, radii):
    """labels of the representative cones: fine = polar cell (trapezoid or fan sector) containing the cone,
       block2 = 2 x 2 blocks of polar cells (fan: pairs of sectors),
       macro = (ring bin of 8 in log-radius, sector bin of width pi/16) or (fan, sector bin)."""
    Y = pr.P[pr.T[pr.trep]].mean(axis=1)
    face = np.argmax(np.abs(Y), axis=1)
    oth = np.array([[c for c in range(3) if c != f] for f in face])
    ab = np.abs(np.take_along_axis(Y, oth, axis=1))
    A = ab.max(axis=1); Bm = ab.min(axis=1); half = (ab[:, 0] >= ab[:, 1]).astype(int)
    ring = np.searchsorted(radii, A, side='right') - 1               # -1: fan
    nh = n // 2
    sec = np.clip(np.floor(np.arctan2(Bm, A) / (math.pi / (2 * n))).astype(int), 0, nh - 1)
    sq = face * 8 + (Y[:, 0] > 0) * 4 + (Y[:, 1] > 0) * 2 + (Y[:, 2] > 0) * 1
    nrad = len(radii) - 1
    fine = ((sq * 2 + half) * (nrad + 1) + (ring + 1)) * nh + sec
    mring = np.where(ring < 0, -1, ring * 8 // nrad); msec = sec * 4 // nh if nh >= 4 else sec
    macro = ((sq * 2 + half) * 9 + (mring + 1)) * 4 + msec
    block2 = ((sq * 2 + half) * (nrad + 1) + (np.where(ring < 0, -1, ring // 2) + 1)) * nh + sec // 2
    return fine, block2, macro

def _agg(X, lab):
    u, inv = np.unique(lab, return_inverse=True)
    out = np.zeros((len(u), 4, 4)); np.add.at(out, inv.ravel(), X)
    return out

def compare_duals(pr, Z, ZF, labels=None):
    """statistics of the SDP dual Z (representative cones, sum of traces 1) against ZF."""
    Z = Z / np.trace(Z, axis1=1, axis2=2).sum()
    out = {}
    for name, X in (('Z', Z), ('ZF', ZF)):
        ev = np.linalg.eigvalsh(X); tr = ev.sum(axis=1)
        out[name + '_rank1_defect'] = float((tr - ev[:, -1]).sum())                 # mass outside the top eigenvector
        out[name + '_second_over_first_massweighted'] = float(np.sum(tr * ev[:, -2] / np.maximum(ev[:, -1], 1e-300)))
        out[name + '_obj'] = float(np.einsum('nij,ij->', X, W0))
        out[name + '_stationarity'] = float(np.abs(pr.C.T @ svec(X).reshape(-1)).max()) if pr.nvar else 0.0
    trZ = np.trace(Z, axis1=1, axis2=2); trF = np.trace(ZF, axis1=1, axis2=2)
    out['L1_trace_diff'] = float(np.abs(trZ - trF).sum())
    out['frob_diff_sum'] = float(np.linalg.norm(Z - ZF, axis=(1, 2)).sum())
    cosT = np.einsum('nij,nij->n', Z, ZF) / np.maximum(np.linalg.norm(Z, axis=(1, 2)) * np.linalg.norm(ZF, axis=(1, 2)), 1e-300)
    out['cos_massweighted'] = float(np.sum(trF * cosT)); out['cos_min'] = float(cosT.min())
    out['cos_q01'] = float(np.quantile(cosT, 0.01))
    # split by region: fan cones (touching an axis point) and the rest
    isax = ((np.abs(pr.P) > 1e-12).sum(axis=1) == 1)[pr.T[pr.trep]].any(axis=1)
    out['mass_fan_Z'] = float(trZ[isax].sum()); out['mass_fan_ZF'] = float(trF[isax].sum())
    out['frob_diff_fan'] = float(np.linalg.norm(Z - ZF, axis=(1, 2))[isax].sum())
    if labels is not None:
        for name, lab in (('cell', labels[0]), ('block2', labels[1]), ('macro', labels[2])):
            a = _agg(Z, lab); b = _agg(ZF, lab)
            out[name + '_n'] = int(len(a))
            out[name + '_frob_diff_sum'] = float(np.linalg.norm(a - b, axis=(1, 2)).sum())
            out[name + '_L1_trace_diff'] = float(np.abs(np.trace(a - b, axis1=1, axis2=2)).sum())
            out[name + '_max_rel_diff'] = float((np.linalg.norm(a - b, axis=(1, 2)) / np.linalg.norm(b, axis=(1, 2))).max())
    return out, cosT

# =====================================================================================================
# 7. report (all numbers are read from the CSV; analytic reference values are computed here)
# =====================================================================================================
def make_report(csvfile, out, links=None, where=''):
    import pandas as pd
    df = pd.read_csv(csvfile)
    df = df[df['error'].isna() | (df['error'] == '')]
    links = links or {}
    def lk(name): return '[%s](%s)' % (name, links[name]) if name in links else name
    two_pi = 2 / math.pi; fich = 2 / (3 * math.pi)
    m = df[df.kind == 'mult']; fe = df[df.kind == 'fe']; tf = df[df.kind == 'trefftz']
    def f(v, d=7): return ('%.' + str(d) + 'f') % v
    def e(v): return '%.1e' % v
    L = []
    A = L.append
    A('# Vertex cones: multiplier bound U against the angular trial value L\n')
    A('**Everything in this report is floating point (double precision); nothing is certified.** Numbers are read from %s by the `report` subcommand of %s.\n' % (lk('lbb3d_vertex_runs.csv'), lk('lbb3d_vertex.py')))
    A('**Where it ran.** ' + where + '\n')
    fo = fe[(fe.cone == 'octant') & (fe.tau == 0)]
    best_fe = fo.sort_values(['p', 'pq', 'nlay']).iloc[-1]; Lfe = best_fe.kappa1
    om = m[(m.cone == 'octant') & (m.tag == 'oct_main')].sort_values('n')
    A('## 0. Answer\n')
    def extrap(fam, col='U_post', nmin=32):
        ns = list(fam.n); U = dict(zip(fam.n, fam[col]))
        rich = [(n, (4 * U[2 * n] - U[n]) / 3) for n in ns if 2 * n in U]
        ait = []
        for n in ns:
            if 2 * n in U and 4 * n in U:
                d1 = U[n] - U[2 * n]; d2 = U[2 * n] - U[4 * n]
                ait.append((n, math.log(d1 / d2, 2), U[4 * n] - d2 * d2 / (d1 - d2)))
        sel = fam[fam.n >= nmin]
        X = np.stack([np.ones(len(sel)), 1.0 / sel.n.values ** 2], axis=1)
        cf, *_ = np.linalg.lstsq(X, sel[col].values, rcond=None)
        return rich, ait, cf, float(np.abs(X @ cf - sel[col].values).max())
    rich, ait, cf, resid = extrap(om)
    om2 = m[(m.cone == 'octant') & (m.tag == 'oct_main_rho3e-4')].sort_values('n')
    hel = fe[(fe.cone == 'octant') & (fe.tau == 0) & fe.get('helicity_abs_rel', pd.Series(np.nan, index=fe.index)).notna()].sort_values(['pq', 'p', 'nlay'])
    dc = df[df.kind == 'dualconv']
    omc = m[(m.cone == 'octant') & (m.tag == 'oct_clean')].sort_values('n')
    fams = [(nm, fam) for nm, fam in (('main', om), ('clean', omc), ('rho3e-4', om2)) if len(fam) >= 3]
    offs = []
    for nm, fam in fams:
        for nmin in (64, 96):
            if (fam.n >= nmin).sum() >= 3:
                for col in ('U_post', 'dual_obj_normalised'):
                    offs.append(extrap(fam, col, nmin)[2][0] - Lfe)
        for col in ('U_post', 'dual_obj_normalised'):
            rr = extrap(fam, col)[0]
            if rr: offs.append(rr[-1][1] - Lfe)
    allfin = m[(m.cone == 'octant') & m.tag.isin(['oct_main', 'oct_clean', 'oct_main_rho3e-4'])]
    bestU = allfin.sort_values('U_post').iloc[0]
    A('For the octant (tangent cone of a cube vertex):\n')
    A('- trial side: L = %s (FE discretisation of the angular Cosserat symbol, tau = 0; Trefftz value %s; trial-track value 0.7672046). The maximum over the complex degrees -3/2 + i tau is at tau = 0 (section 2).' % (f(Lfe, 10), f(tf[(tf.tau == 0) & (tf.nalpha > 0)].kappa1.median(), 10)))
    A('- multiplier side: best value U = %s (n = %d fan sectors per edge, %d cones; a posteriori value), U - L = %s. On meshes with alternating diagonals U - L decreases like 0.2/n^2 (the earlier values 0.7741 ... came from a less favourable mesh; with parallel diagonals the convergence is only first order).' % (f(bestU.U_post, 8), bestU.n, bestU.n_cones, e(bestU.U_post - Lfe)))
    A('- extrapolation n -> infinity (section 1): U_inf - L between %s and %s over %d estimates (three mesh families, least squares in 1/n^2 and Richardson, applied to both ends of the solver bracket). The solver brackets are up to %s.' % (e(min(offs)), e(max(offs)), len(offs), e(allfin.bracket_width.max())))
    A('- duals (section 3): the dual matrices are rank one in every cone and aligned with F F^T of the extremal angular pair, but the dual measure converges (after local averaging) to a limit that differs from F F^T / int|F|^2 by about 8e-4, stably under refinement.')
    if len(hel):
        h_ = hel.iloc[-1]
        A('- mechanism (section 3, formal first-order argument, not a proof): the dual problem is a relaxation whose rank-one feasible fields satisfy grad h - curl g = alpha g, div g = -alpha h with a FREE scalar field alpha; alpha = 0 are the admissible pairs. The extremal pair is not a critical point of the relaxed problem: the first-order gain is 4(1-beta^2) int alpha v.curl v / ||F||^2, where v is the velocity of the Cosserat eigenfunction, and its helicity density v.curl v is not zero, only small: int |v.curl v| / (||v|| ||curl v||) = %s, gain rate %s for |alpha| = 1/rho.\n' % (e(h_.helicity_abs_rel), e(h_.kappa_prime_abs)))
    A('**Answer to the question.** Numerically U and L meet to within about 1e-6 (U_inf - L = %s ... %s, against 7e-3 for the earlier meshes), so for any certification purpose the conical multiplier bound at the cube vertex is as good as sharp: kappa_vertex = %s. But the evidence (extrapolated offsets all positive, stable difference of the duals, nonzero helicity density) indicates that the two do NOT meet exactly: unlike at a 2D corner (where the dual has no free field alpha, and where extruded fields have v.curl v = 0), the bound at the vertex appears to have a small relaxation gap, of the order 1e-7 to 1e-6. This last statement is floating-point evidence plus a formal argument, not a proof.\n' % (e(min(offs)), e(max(offs)), f(Lfe, 7)))
    A('## 1. Octant, multiplier side\n')
    A('Problem solved: rays = points of the section Sigma = K cap (surface of the cube [-1,1]^3) (three unit squares for the octant); conical mesh = cones over a triangulation of Sigma; m continuous, linear on each cone (homogeneous of degree 1), m = 0 at all rays on the faces of K; unknowns = nodal vectors m(d). U(mesh) = min max_T lambda_max(W_T), W_T from spec section 1 with Dm = A_T, A_T [d1 d2 d3] = [m1 m2 m3]. The S_3 symmetry m(Qx) = Q m(x) is imposed (unknowns only at orbit representatives, in the fixed space of the stabiliser; one LMI per orbit of cones); two runs without symmetry reduction are included as a check.\n')
    A('Mesh family (`template_polar`): on each unit square with the edge direction at the corner (0,0): rays through (a, a tan(k pi/(2n))), k = 0..n/2, in the half b <= a (mirrored to the other half), n = number of equal fan sectors of the full edge opening; cut by the lines a = a_j, a_0 = rho0 < ... < 1 geometric with ratio about 1 + gamma pi/(2n); the first column consists of the n fan cones containing the edge ray (there m is an extruded 2D fan function); the other cells are trapezoids split by a diagonal. `diag = alt`: alternating diagonals; `cross`: four triangles per cell; `A`: all diagonals parallel.\n')
    A('Solver: Clarabel (interior point, PSD cones of order 4), tolerances 1e-9. `U_post` = max over ALL cones of lambda_max(W_T) recomputed from the returned nodal values (independent of the solver; this is the value of the bound). `dual` = objective of the returned dual point after normalising its trace to 1 (the dual point is PSD and satisfies the stationarity equations to the residual shown, so it is a lower bound for U(mesh)); bracket = U_post - dual. Clarabel reports `AlmostSolved` when it stalls short of the requested 1e-9; the bracket column shows what was actually reached.\n')
    def mult_table(sub, extra=()):
        A('| n | rho0 | gamma | diag | cones (all) | cones (SDP) | unknowns | status | iter | U_post | dual | bracket | r_prim | r_dual | stat. res. | binding | U_post - L |')
        A('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
        for _, r in sub.iterrows():
            A('| %d | %g | %g | %s | %d | %d | %d | %s | %d | %s | %s | %s | %s | %s | %s | %.2f | %s |' % (
                r.n, r.rho0, r.gamma, r.diag, r.n_cones, r.n_cones_reduced, r.n_var, r.status, r.iterations, f(r.U_post, 8), f(r.dual_obj_normalised, 8),
                e(r.bracket_width), e(r.r_prim), e(r.r_dual), e(r.dual_stat), r.binding_frac, e(r.U_post - Lfe)))
        A('')
    A('**Main family** (diag = alt, gamma = 2, rho0 = %g):\n' % om.rho0.iloc[0]); mult_table(om)
    def extrap_table(fam, title):
        A('%s (L = %s):\n' % (title, f(Lfe, 10)))
        A('| quantity | levels | observed order q = log2[(U(n)-U(2n))/(U(2n)-U(4n))] | Aitken limit - L | Richardson (4U(2n)-U(n))/3 - L |')
        A('|---|---|---|---|---|')
        for col, nm in (('U_post', 'U_post (upper end of the bracket)'), ('dual_obj_normalised', 'dual value (lower end)')):
            rich, ait, cf, resid = extrap(fam, col)
            for n, r in rich:
                a_ = [x for x in ait if x[0] * 2 == n]
                A('| %s | %d, %d%s | %s | %s | %s |' % (nm, n, 2 * n, (' (with %d)' % (n // 2)) if a_ else '', ('%.3f' % a_[0][1]) if a_ else '-', e(a_[0][2] - Lfe) if a_ else '-', e(r - Lfe)))
        A('')
        for nmin in (32, 64, 96):
            if (fam.n >= nmin).sum() >= 3:
                for col, nm in (('U_post', 'U_post'), ('dual_obj_normalised', 'dual value')):
                    rich, ait, cf, resid = extrap(fam, col, nmin)
                    A('- least squares %s = U_inf + c/n^2 over n >= %d: U_inf = %s, c = %.4f, U_inf - L = %s, largest residual %s' % (nm, nmin, f(cf[0], 8), cf[1], e(cf[0] - Lfe), e(resid)))
        A('')
    extrap_table(om, 'Extrapolation of the main family')
    if len(omc) >= 3:
        A('**Clean family** (as the main family but with exactly nrad = 2n rings, so that the ring ratio scales exactly with n):\n'); mult_table(omc)
        extrap_table(omc, 'Extrapolation of the clean family')
    if len(om2) >= 3:
        A('**Third family** (as the main family, but fan radius rho0 = %g):\n' % om2.rho0.iloc[0]); mult_table(om2)
        extrap_table(om2, 'Extrapolation of the third family')
    fr_ = m[(m.cone == 'octant') & (m.tag == 'oct_rho0_fixedratio')].sort_values(['n', 'rho0'], ascending=[True, False])
    if len(fr_):
        A('**Fan radius with everything else fixed** (same n and identical ring ratio; only the number of rings, i.e. rho0, changes):\n')
        A('| n | rho0 | rings | cones (SDP) | status | U_post - L | dual - L | bracket |')
        A('|---|---|---|---|---|---|---|---|')
        for _, r in fr_.iterrows():
            A('| %d | %.3g | %d | %d | %s | %s | %s | %s |' % (r.n, r.rho0, r.nrad, r.n_cones_reduced, r.status, '%.3e' % (r.U_post - Lfe), '%.3e' % (r.dual_obj_normalised - Lfe), e(r.bracket_width)))
        A('')
    for tag, title in (('oct_gamma1', 'Variant gamma = 1 (twice as many rings)'), ('oct_cross', 'Variant diag = cross'), ('oct_diagA', 'Variant diag = A (parallel diagonals): only first order'),
                       ('oct_rho0', 'Fan radius rho0 at n = 64 (ring ratio not exactly the same between rows)'), ('oct_nosym', 'Without symmetry reduction (rho0 = 0.01)'), ('oct_scs', 'Cross-check with a second solver (SCS, first order, tolerance 1e-7; n = 16, rho0 = 0.01)')):
        sub = m[(m.cone == 'octant') & (m.tag == tag)].sort_values(['n', 'rho0'], ascending=[True, False])
        if len(sub): A('**%s:**\n' % title); mult_table(sub)
    A('Mesh adaptivity guided by the dual variables was not used: the uniform polar family already converges at second order, the dual mass is spread over the whole section (binding fraction 0.6-0.9) and no localised refinement target appeared.\n')

    A('## 2. Octant, trial side\n')
    A('**Angular problem.** For tau real let nu = -1/2 + i tau. Velocities v = rho^nu V, pressures q = rho^(nu-1) Q, rho(x) = max_i |x_i| (any homogeneous gauge gives the same spaces), V in H^1_0(S)^3 (zero on the three sides of the spherical triangle S = K cap S^2; complex valued), Q in L^2(S). a_tau(V,W) = int_S grad v : conj(grad w) dS (= int_S grad_S V : conj(grad_S W) + (1/4 + tau^2) V . conj(W)), b_tau(V,Q) = int_S div v conj(q) dS. The Mellin symbol of the Schur complement div Delta^-1 grad on the cone is S(tau) Q = div v(Q), a_tau(v(Q), W) = conj(b_tau(W,Q)); beta(tau)^2 = min spec S(tau) = min_Q max_V |b_tau(V,Q)|^2 / (a_tau(V,V) ||Q||^2). By the argument of the THEOREM of the specification applied to the symbol (a_tau(V,V) = ||div v||^2 + ||curl v||^2 on H^1_0(S)^3 on the line Re nu = -1/2),\n\n    sup { int_S (|h|^2 - |g|^2) / int_S (|h|^2 + |g|^2) : (h,g) admissible, homogeneous of degree -3/2 + i tau, in L^2(S) } = 1 - 2 beta(tau)^2 =: kappa(tau),\n\nwith extremal pair h = Q - div v, g = -curl v. No boundary condition is imposed on the pairs; the constraint is the first-order system grad h = curl g, div g = 0 in K.\n')
    A('**Discretisation L-fe (independent of the trial track).** Functions on S are represented on the flat section Sigma (unit squares on the planes x_i = 1), f(x) = rho^nu ft(x/rho); then int_S G dS = int_Sigma G dA exactly for G of degree -3. V: continuous tensor-product elements Q_p (Gauss-Lobatto nodes) on a conforming geometric mesh of each unit square towards the edge direction (corner (0,0)): `nlay` layers [0,2^-k]^2 minus [0,2^-(k+1)]^2, each cut along the diagonal into two trapezoids, plus the corner square. Q: discontinuous Q_pq on the same elements. Edge singularities of the spherical triangle (cube edges) are thus represented only by the geometric grading (smallest element 2^-nlay) and the polynomial degree; no singular functions are used. beta_h^2 = smallest eigenvalue of B A^-1 B^H Mq^-1. With p > pq the inner maximum is well resolved, so kappa_h approaches kappa from below as pq grows (not a guaranteed bound). `pair quotient` = quotient of the reconstructed pair (h,g) = (Q - div v, -curl v) (consistency check).\n')
    A('| p | pq | nlay | sub | elements | velocity dofs (scalar) | pressure dofs | kappa_h(0) | second | third | pair quotient |')
    A('|---|---|---|---|---|---|---|---|---|---|---|')
    for _, r in fo.sort_values(['p', 'pq', 'nlay', 'sub']).drop_duplicates(['p', 'pq', 'nlay', 'sub']).iterrows():
        A('| %d | %d | %d | %d | %d | %d | %d | %s | %s | %s | %s |' % (r.p, r.pq, r.nlay, r['sub'], r.n_el, r.n_vel_scalar, r.n_pres, f(r.kappa1, 10), f(r.kappa2, 6), f(r.kappa3, 6), f(r.pair_quotient, 10)))
    A('')
    A('The top eigenvalue is simple and isolated; the next ones are the (double) top of the edge continuum, creeping towards 2/pi = %s.\n' % f(two_pi, 6))
    A('**Discretisation L-tr (Trefftz, as in the trial track but in the complex span and with my own exponent sets and quadrature).** Exactly admissible pairs P_0(u) = (0, grad u), P_j(u) = (d_j u, grad u x e_j) from harmonic u = r^(nu) P_nu^(-alpha)(cos theta) e^(+-i alpha phi): regular family about the diagonal (alpha = 0..M), edge family about each edge e_c with alpha in {1/4, 1/2, 3/4, 5/4, 3/2, 7/4} (6) or {k/4, k <= 15, k not divisible by 4} (12); graded Gauss quadrature on S (ratio, layers, points) = `quad`; span truncated at relative singular value `rtol`.\n')
    A('| M | edge exponents | quad | functions | kept | kappa(0) | second | third |')
    A('|---|---|---|---|---|---|---|---|')
    for _, r in tf[tf.tau == 0].sort_values(['nalpha', 'M']).iterrows():
        A('| %d | %d | %s | %d | %d | %s | %s | %s |' % (r.M, r.nalpha, r.quad, r.nf, r.kept, f(r.kappa1, 10), f(r.kappa2, 6), f(r.kappa3, 6)))
    A('')
    A('**Scan over complex degrees -3/2 + i tau** (FE: p, pq, nlay = %d, %d, %d; Trefftz: M = 12, 6 edge exponents):\n' % tuple(fe[fe.tag == 'oct_tau'][['p', 'pq', 'nlay']].iloc[0]))
    A('| tau | kappa_h(tau) FE | second (FE) | kappa(tau) Trefftz | second (Trefftz) | FE - Trefftz |')
    A('|---|---|---|---|---|---|')
    ft = pd.concat([fo[(fo.p == fe[fe.tag == 'oct_tau'].p.iloc[0]) & (fo.pq == fe[fe.tag == 'oct_tau'].pq.iloc[0])].head(1), fe[fe.tag == 'oct_tau']]).sort_values('tau')
    tt = pd.concat([tf[(tf.tau == 0) & (tf.nalpha == 6)].sort_values('M').tail(1), tf[tf.tag == 'oct_tau']]).sort_values('tau')
    for _, r in ft.iterrows():
        t = tt[np.isclose(tt.tau, r.tau)]
        A('| %g | %s | %s | %s | %s | %s |' % (r.tau, f(r.kappa1, 9), f(r.kappa2, 6), f(t.kappa1.iloc[0], 9) if len(t) else '-', f(t.kappa2.iloc[0], 6) if len(t) else '-', e(r.kappa1 - t.kappa1.iloc[0]) if len(t) else '-'))
    A('')
    A('kappa(tau) decreases monotonically from its maximum at tau = 0 and falls below the top 2/pi = %s of the edge continuum between tau = 1.5 and 1.75, i.e. the isolated eigenvalue merges into the continuum there; for larger tau the values listed are discretisations of the continuum top (which both methods underestimate). The FE values of the continuum top are below 2/pi (not converged, as expected for a non-attained supremum); the Trefftz values there depend on the edge exponents.\n' % f(two_pi, 6))

    A('## 3. Duality\n')
    A('**Closed form.** With W_T = W_0 + sum_j y_j W\'_{T,j} (W_0 = diag(1,-1,-1,-1)) the SDP min t, t I - W_T >= 0, has the dual\n\n    max sum_T <Z_T, W_0>   s.t.   Z_T >= 0 (4x4),   sum_T tr Z_T = 1,   sum_T <Z_T, W\'_{T,j}> = 0 for every unknown j.\n\nWrite Z = [[a, b^T],[b, C]] and T(Z) := C + (a - tr C)/2 I - [b]_x ([b]_x w = b x w). T is linear in Z, T(F F^T) is the tensor T_ij of spec section 1, and <Z, W(m) - W_0> = -T(Z) : Dm. Hence the last condition says: the piecewise constant stress field T(Z_T) (as a density on the section, homogeneous of degree -3 on K) satisfies sum_T T(Z_T) : D(phi)|_T = 0 for all conical hat functions phi vanishing on the faces of K, i.e. it is discretely divergence free; no boundary condition. The kernel of T is spanned by the identity, so Z is determined by T(Z) up to a multiple of I, and <I, W_0> = -2 < 0 forces lambda_min(Z) = 0 at the optimum. In the limit of all Lipschitz conical m: maximise int <Z, W_0> over PSD-matrix valued measures Z on S with int tr Z = 1 and div T(Z) = 0 in K. Every admissible pair F of degree -3/2 (+ i tau) gives the feasible point Z = Re(F F^*)/int|F|^2 (rank one for real F, rank <= 2 for complex degree) with objective equal to its angular quotient; the multiplier bound is the relaxation that forgets the rank condition and keeps only the conservation law div T = 0 of the quadratic stress tensor.\n')
    d = m[(m.cone == 'octant') & m.dual_Z_rank1_defect.notna()].sort_values(['tag', 'n'])
    A('**Evidence** (Z_T: dual returned by the solver for the representative cones, trace normalised to 1; ZF_T := |orbit| int_T F F^T dA / int_S |F|^2 for the Trefftz extremal pair F at tau = 0, M = 8, 6 edge exponents; integrals by Duffy-Gauss rules, graded in the fan cones):\n')
    A('| family | n | rank-one defect of Z: sum_T (tr Z_T - lambda_1(Z_T)) | same for ZF (mesh effect) | mass-weighted cos(Z_T, ZF_T) | min cos | L1 mass diff per cone | per 2x2 cell block | per macro cell (36) | Frobenius diff per macro cell | objective of ZF | stationarity residual of ZF |')
    A('|---|---|---|---|---|---|---|---|---|---|---|---|')
    for _, r in d.iterrows():
        A('| %s | %d | %s | %s | %s | %s | %.3f | %.4f | %.5f | %.5f | %s | %s |' % (r.tag, r.n, e(r.dual_Z_rank1_defect), e(r.dual_ZF_rank1_defect), f(r.dual_cos_massweighted, 6), f(r.dual_cos_min, 6),
            r.dual_L1_trace_diff, r.dual_block2_L1_trace_diff, r.dual_macro_L1_trace_diff, r.dual_macro_frob_diff_sum, f(r.dual_ZF_obj, 8), e(r.dual_ZF_stationarity)))
    A('')
    if len(dc):
        A('Is the remaining macro-cell difference Z - ZF (about 8e-4) a mesh effect? Comparison of the 36 macro-cell aggregates between pairs of runs:\n')
        A('| run a | run b | sum_cells ||Z - ZF|| (a) | (b) | correlation of the two difference fields | sum ||Z_a - Z_b|| | sum ||ZF_a - ZF_b|| | <Z_b - ZF_b, W_0> |')
        A('|---|---|---|---|---|---|---|---|')
        for _, r in dc.sort_values(['file_a', 'n_b']).iterrows():
            A('| %s | %s | %s | %s | %.4f | %s | %s | %s |' % (r.file_a, r.file_b, e(r.macro_frob_Z_minus_ZF_a), e(r.macro_frob_Z_minus_ZF_b), r.corr_of_differences, e(r.macro_frob_Z_a_minus_Z_b), e(r.macro_frob_ZF_a_minus_ZF_b), e(r.obj_of_difference_b)))
        A('')
        A('The difference field is the same on different meshes (correlation close to 1) and Z itself changes much less between meshes than it differs from ZF, while the ZF aggregates agree between meshes to rounding. So the solver duals converge, in the macro-cell sense, to a limit that differs from F F^T / int|F|^2 by about 8e-4 (sum of Frobenius norms, total mass 1). ZF is accurate to far better than that (its objective reproduces L; the eigenvalue is isolated). This is what a small relaxation gap produces (next paragraph); the alternative reading, a non-unique optimal dual with the solver returning a central point, is not excluded by these numbers alone.\n')
    A('**Why a gap is expected (formal).** For a rank-one field Z = f f^T, f = (h, g), one computes div T(f) = (div g) g + h E + g x E with E := grad h - curl g, and this vanishes iff E = alpha g and div g = -alpha h for some scalar function alpha(x) (homogeneous of degree -1 here). So the rank-one dual feasible fields are the solutions of this alpha-system with arbitrary alpha; in 2D the corresponding system has no such freedom. Let F = (h, g) = (Q - div v, -curl v) be the extremal pair (Q the Cosserat eigenfunction, v its velocity, div v = beta^2 Q). Then (W_0 - kappa) F = 2 (1 - beta^2) (div v, curl v), and for a first-order perturbation f = F + eps f_1 with grad h_1 - curl g_1 = a g, div g_1 = -a h, integration by parts (v = 0 on the faces, cap terms cancel by homogeneity) gives\n\n    d(quotient)/d(eps) = 2 <(W_0 - kappa) F, f_1> / ||F||^2 = 4 (1 - beta^2) int_S a v.curl v dS / ||F||^2.\n\nSince every such field is dual feasible on every mesh, U(mesh) >= its quotient, and the gain is positive for a = sign(v.curl v) unless v.curl v vanishes identically. Not proved here: existence of the corrector f_1 in L^2(S) and control of the higher-order terms. Measured helicity density of the FE Cosserat velocity (it is odd under the reflections x_i <-> x_j, with the sign of (x1-x2)(x2-x3)(x3-x1)):\n')
    A('| cone | p | pq | nlay | kappa_h | int |v.curl v| / (||v|| ||curl v||) | int s v.curl v / (||v|| ||curl v||), s = sign((x1-x2)(x2-x3)(x3-x1)) | int v.curl v (same scale) | gain rate for a = s/rho | gain rate for a = sign(v.curl v)/rho |')
    A('|---|---|---|---|---|---|---|---|---|---|')
    hh = fe[(fe.tau == 0) & fe.tag.isin(['oct_helicity', 'helicity_other'])].sort_values(['cone', 'pq', 'p', 'nlay'])
    for _, r in hh.iterrows():
        A('| %s | %d | %d | %d | %s | %s | %s | %s | %s | %s |' % (r.cone, r.p, r.pq, r.nlay, f(r.kappa1, 8), e(r.helicity_abs_rel), e(r.helicity_oddsign_rel), e(r.helicity_signed_rel), e(r.kappa_prime_oddsign), e(r.kappa_prime_abs)))
    A('')
    A('For the octant the helicity density is small (relative size 1e-3) but clearly nonzero and converged; a gain rate kappa\' of 1.6e-4 with an O(0.01-1) second-order penalty K gives a gap kappa\'^2/(2K) of the order 1e-8 to 1e-6 and a displacement of the optimal dual of order kappa\'/K, in line with the observed offsets (section 1) and the observed 8e-4 (table above). For the other cones the rows refer to the top DISCRETE mode of the edge continuum (not an eigenfunction of the continuous problem) and are listed only for comparison.\n')
    A('Reading: (i) every Z_T is rank one to solver accuracy; (ii) its range is the direction of F F^T integrated over the cone (cosine -> 1); (iii) ZF itself is dual feasible on every mesh (stationarity residual at quadrature level) with objective L, which re-proves L <= U(mesh) by weak duality; (iv) the traces tr Z_T do NOT converge cone by cone to those of ZF: for the alternating-diagonal meshes the optimal dual mass sits on a checkerboard of cells (per-cone L1 difference of order 0.5-0.7 at all n), but the difference decreases after averaging over 2x2 blocks of cells and over fixed macro cells. So: rank one, yes; proportional to int_T F F^T cone by cone, only up to a factor that oscillates on the mesh scale; and after averaging the limit is close to F F^T (1e-3) but not equal to it.\n')

    A('## 4. Other cones\n')
    A('Multiplier side: same mesh template on every unit square of the section (fans at all coordinate axes on the boundary), symmetry group of the cone imposed. Trial side: FE discretisation of section 2 on the same sections (no Trefftz basis: the potentials used for the octant are singular on the closure of non-convex cones).\n')
    A('| cone | mesh | n | rho0 | cones (all) | status | U_post | dual | bracket | reference | U_post - reference |')
    A('|---|---|---|---|---|---|---|---|---|---|---|')
    refs = {'half': ('0', 0.0), 'quarter': ('fan value 1/(n sin(pi/2n))', None), 'lcone': ('fan value of the pi/2 edges, 1/(n sin(pi/2n))', None), 'fichera': ('fan value of the 3pi/2 edges, 1/(3n sin(pi/2n))', None)}
    for cone in ('half', 'quarter', 'lcone', 'fichera'):
        for _, r in m[m.cone == cone].sort_values(['mesh', 'n']).iterrows():
            ref = 0.0 if cone == 'half' else (fan_value(3 * math.pi / 2, 3 * r.n) if cone == 'fichera' else fan_value(math.pi / 2, r.n))
            A('| %s | %s | %d | %s | %d | %s | %s | %s | %s | %s = %s | %s |' % (cone, r.mesh, r.n, ('%g' % r.rho0) if r.rho0 == r.rho0 else '-', r.n_cones, r.status, f(r.U_post, 8), f(r.dual_obj_normalised, 8), e(r.bracket_width), refs[cone][0], f(ref, 8), e(r.U_post - ref)))
    A('')
    A('Limits of the fan values: pi/2 edges 2/pi = %s; 3pi/2 edges 2/(3 pi) = %s.\n' % (f(two_pi, 7), f(fich, 7)))
    A('Trial side (FE). Only discretisations with p >= 2 pq are listed: with pq close to p the discrete Schur complement has weakly spurious low modes (the known p-dependence of the stability of Q_p / Q_(p-2)); they sit at kappa_h of about 0.05-0.3 on the half-space and are harmless for the octant (isolated top eigenvalue 0.767, identical for all (p, pq) of section 2) but they would mask cones whose top is small. Half-space, where the exact value is 0:\n')
    A('| p | pq | nlay | kappa_h (half-space) | pair quotient |')
    A('|---|---|---|---|---|')
    for _, r in fe[(fe.cone == 'half') & (fe.tau == 0)].sort_values(['pq', 'p']).iterrows():
        A('| %d | %d | %d | %s | %s |' % (r.p, r.pq, r.nlay, e(r.kappa1), e(r.pair_quotient)))
    A('')
    A('| cone | tau | p | pq | nlay | kappa_h | second | third | pair quotient |')
    A('|---|---|---|---|---|---|---|---|---|')
    rel = fe[(fe.p >= 2 * fe.pq)]
    for cone in ('quarter', 'lcone', 'fichera'):
        for _, r in rel[rel.cone == cone].sort_values(['tau', 'p', 'pq']).iterrows():
            A('| %s | %g | %d | %d | %d | %s | %s | %s | %s |' % (cone, r.tau, r.p, r.pq, r.nlay, f(r.kappa1, 7), f(r.kappa2, 7), f(r.kappa3, 7), f(r.pair_quotient, 7)))
    A('')
    A('In none of these cones is there an eigenvalue separated from the rest: the top values are multiple or closely spaced and increase slowly with the resolution towards the edge value (2/pi for the quarter-space and the L-cone, 2/(3 pi) for the Fichera cone), for all tau. They are discretisations of the top of the edge continuum, which is not attained.\n')
    ff = m[(m.cone == 'fichera') & (m.n >= 64) & (m.rho0 <= 0.03)]
    def edge_exponent(kap, omega):
        # smallest positive root s of |sin(s omega)| = s |sin omega| / kap (Dirichlet corner of the Lame-type system, 3 - 4 nu = kappa)
        from scipy.optimize import brentq
        g = lambda s: math.sin(s * omega) - s * abs(math.sin(omega)) / kap if omega <= math.pi else -math.sin(s * omega) * (1 if math.sin(omega) < 0 else -1) - s * abs(math.sin(omega)) / kap
        return brentq(lambda s: abs(math.sin(s * omega)) - s * abs(math.sin(omega)) / kap, 1e-6, 0.5 * math.pi / omega)
    md = m[(m.cone == 'fichera') & (m.tag == 'massdiag')].sort_values(['n', 'rho0']).iloc[-1] if len(m[(m.cone == 'fichera') & (m.tag == 'massdiag')]) else None
    A('**Fichera cone, multiplier side in more detail.** U_n does not tend to the edge value 2/(3 pi) = %s: for n >= 64 and fan radius rho0 <= 0.03 all runs (different fan radii, ring ratios and diagonal patterns) lie between %s and %s, i.e. %s to %s above the edge value, without a clear trend in n at the 1e-5 level.' % (
        f(fich, 7), f(ff.U_post.min(), 7), f(ff.U_post.max(), 7), e(ff.U_post.min() - fich), e(ff.U_post.max() - fich)))
    if md is not None:
        sl = math.log(md['Z_mass_bdry_axis_a<0.1'] / md['Z_mass_bdry_axis_a<0.01']) / math.log(10.0)
        s_lo = edge_exponent(ff.U_post.min(), 1.5 * math.pi); s_hi = edge_exponent(ff.U_post.max(), 1.5 * math.pi)
        A('The dual is rank one and %.0f%% of its mass lies within in-face distance 0.01 of the three edge rays; between distance 0.01 and 0.1 the mass grows like (distance)^%.4f (run n = %d, rho0 = %g). An eigenfunction of the angular symbol with eigenvalue kappa slightly above the edge value behaves like rho^(s-1) at a 3pi/2 edge with |sin(3 pi s/2)| = s/kappa (corner exponent of the Dirichlet Lame-type system with 3 - 4 nu = kappa), so its mass grows like rho^(2s); for kappa in the range above, 2s = %.4f ... %.4f. The agreement suggests (it does not prove) that the Fichera vertex carries an eigenvalue about 1.5e-4 above the edge continuum, weakly bound along the edges, and that U_n converges to it. The FE trial computation cannot resolve such a state: the mass beyond the smallest element (2^-16 ... 2^-20) is still a large fraction, and the discrete continuum top is far below (table above).\n' % (
            100 * md['Z_mass_bdry_axis_a<0.01'], sl, md.n, md.rho0, 2 * s_lo, 2 * s_hi))
    A('')
    A('| n | rho0 | gamma | diag | U_post | U_post - 2/(3 pi) | dual mass in cones within in-face distance 0.01 / 0.1 / 0.3 of an edge ray | rank-one defect of Z |')
    A('|---|---|---|---|---|---|---|---|')
    for _, r in m[m.cone == 'fichera'].sort_values(['n', 'rho0', 'gamma', 'diag', 'tag'], ascending=[True, True, True, True, False]).drop_duplicates(['n', 'rho0', 'gamma', 'diag']).iterrows():
        ms = ('%.3f / %.3f / %.3f' % (r['Z_mass_bdry_axis_a<0.01'], r['Z_mass_bdry_axis_a<0.1'], r['Z_mass_bdry_axis_a<0.3'])) if ('Z_mass_bdry_axis_a<0.01' in r and r['Z_mass_bdry_axis_a<0.01'] == r['Z_mass_bdry_axis_a<0.01']) else '-'
        A('| %d | %g | %g | %s | %s | %s | %s | %s |' % (r.n, r.rho0, r.gamma, r.diag, f(r.U_post, 8), e(r.U_post - fich), ms, e(r.Z_rank1_defect)))
    A('')
    A('For comparison, the same mass diagnostic for the other cones (tag massdiag):\n')
    A('| cone | n | rho0 | U_post | dual mass within 0.01 / 0.1 / 0.3 of an edge or boundary-axis ray | dual mass on binding cones |')
    A('|---|---|---|---|---|---|')
    for _, r in m[(m.tag == 'massdiag') & (m.cone != 'fichera')].iterrows():
        A('| %s | %d | %g | %s | %.4f / %.4f / %.4f | %.4f |' % (r.cone, r.n, r.rho0, f(r.U_post, 8), r['Z_mass_bdry_axis_a<0.01'], r['Z_mass_bdry_axis_a<0.1'], r['Z_mass_bdry_axis_a<0.3'], r.Z_mass_binding))
    A('')
    A('## 5. Summary\n')
    A('| cone | best U (computed) | U extrapolated / limit | best L (computed) | L (limit / analytic) | gap of the limits | what limits U | what limits L |')
    A('|---|---|---|---|---|---|---|---|')
    A('| octant (cube vertex) | %s (n = %d) | L + (%s ... %s) | %s (FE), %s (Trefftz) | isolated eigenvalue of the angular symbol at tau = 0 | %s ... %s; formally > 0 | mesh: second order in 1/n; solver bracket up to %s | discretisation error about 1e-10 (FE variants and Trefftz agree to 5e-11 or better) |' % (
        f(bestU.U_post, 8), bestU.n, e(min(offs)), e(max(offs)), f(Lfe, 10), f(tf[(tf.tau == 0) & (tf.nalpha > 0)].kappa1.median(), 10), e(min(offs)), e(max(offs)), e(allfin.bracket_width.max())))
    def bestrow(cone, mesh=None):
        s = m[m.cone == cone]
        if mesh: s = s[s.mesh == mesh]
        return s.sort_values('n').iloc[-1]
    def bestfe(cone):
        return fe[(fe.cone == cone) & (fe.tau == 0) & (fe.p >= 2 * fe.pq)].sort_values(['pq', 'p']).iloc[-1]
    r = bestrow('half'); q = bestfe('half')
    A('| half-space (control) | %s (n = %d) | 0 (exact: m = 2 x3 e3) | %s (FE) | 0 | 0 | solver accuracy | FE error (all eigenvalues of the symbol equal 1/2) |' % (e(r.U_post), r.n, e(q.kappa1)))
    r = bestrow('quarter', 'wedge'); r2 = bestrow('quarter', 'polar'); q = bestfe('quarter')
    A('| quarter-space (control) | %s (extruded fan, n = %d); %s (polar template, n = %d) | 2/pi = %s (fan formula reproduced to %s) | %s (FE, creeping) | 2/pi, not attained (2D corner Weyl sequences) | 0 | number of sectors: U_n - 2/pi ~ pi/(12 n^2) | supremum not attained: algebraically slow |' % (
        f(r.U_post, 8), r.n, f(r2.U_post, 8), r2.n, f(two_pi, 7), e(abs(m[(m.cone == 'quarter')].apply(lambda x: x.U_post - fan_value(math.pi / 2, x.n), axis=1)).max()), f(q.kappa1, 6)))
    r = bestrow('lcone'); q = bestfe('lcone')
    A('| L-prism end point: (3pi/2 sector) x half-line | %s (n = %d) | 2/pi = %s: U_n equals the pi/2 fan value to %s | %s (FE, creeping) | 2/pi, not attained (the two pi/2 edges in the base plane) | 0 | number of sectors (as for one pi/2 edge) | no eigenvalue above the edge continuum was found (tau in [0,5]); supremum not attained |' % (
        f(r.U_post, 8), r.n, f(two_pi, 7), e(abs(m[(m.cone == 'lcone')].apply(lambda x: x.U_post - fan_value(math.pi / 2, x.n), axis=1)).max()), f(q.kappa1, 6)))
    q = bestfe('fichera')
    A('| Fichera cone | %s ... %s (n >= 64, rho0 <= 0.03, all variants) | about %s; edge value 2/(3 pi) = %s | %s (FE, creeping) | >= 2/(3 pi) (3pi/2 edges, not attained); an eigenvalue about 1.5e-4 above it is suggested by the dual but not resolved | %s ... %s between U and the edge value: NOT closed | scatter 1e-5 between mesh variants; solver bracket up to %s | resolution of the edge continuum; a state bound by 1.5e-4 has edge exponent about 0.014 and is out of reach of the FE meshes used |' % (
        f(ff.U_post.min(), 7), f(ff.U_post.max(), 7), f(ff.U_post.median(), 5), f(fich, 7), f(q.kappa1, 6), e(ff.U_post.min() - fich), e(ff.U_post.max() - fich), e(ff.bracket_width.max())))
    A('')
    A('## 6. Not done, limitations\n')
    A('- Circular cone: not done (a conical simplicial mesh cannot represent it exactly).')
    A('- Mesh adaptivity guided by the dual variables: not used (see section 1).')
    A('- Other cones: coarse study only (multiplier side n <= 64, Fichera 128; trial side by FE only, which approaches a non-attained continuum top slowly). The Fichera gap is not closed.')
    A('- The strict positivity of U_inf - L for the octant rests on a formal first-order argument and on floating-point evidence; the size of the gap is known only to within the range given.')
    A('- Solver: Clarabel stalls at relative accuracy 1e-7 ... 1e-6 on these problems (status AlmostSolved); both ends of the bracket are reported. A second solver (SCS) was used on one small problem only.')
    A('- FE rows of the CSV with pq > p/2 for cones other than the octant (tags *_conv, *_tau without the suffix 2) are superseded by the rows with p >= 2 pq and are not used in the tables; three half-space FE runs with p >= 2 pq (all eigenvalues equal, Lanczos does not converge) were stopped and are absent.')
    A('- The runs were made with successive versions of the script; later versions only added options and diagnostics (report, cache of the Trefftz coefficients, dual-mass diagnostics, explicit ring count, helicity, dual comparison between meshes). The mesh, SDP, FE and Trefftz code paths were not changed after the first production run.')
    A('- The objective of ZF exceeds L by 1.6e-9 on every mesh (it should not exceed it). ZF is integrated over the fundamental domain of S_3 and multiplied by the orbit size, so a slight asymmetry of the computed Trefftz eigenfunction would produce exactly such a mesh-independent offset; this cause is likely but was not verified.\n')
    A('## 7. Files\n')
    A('- %s - the script (meshes, SDP, FE symbol, Trefftz basis, dual analysis, runners, this report)' % lk('lbb3d_vertex.py'))
    A('- %s - all runs (kinds: mult, fe, trefftz, dualconv; the column tag identifies the series)' % lk('lbb3d_vertex_runs.csv'))
    A('- %s - nodal values and mesh of the best octant multiplier (fundamental domain; array descriptions in the README entry)' % lk('lbb3d_vertex_best_octant_multiplier.npz'))
    key = dict(Lfe=float(Lfe), U_best=float(bestU.U_post), n_best=int(bestU.n), n_cones_best=int(bestU.n_cones), bracket_best=float(bestU.bracket_width))
    key.update(offset_min=float(min(offs)), offset_max=float(max(offs)), n_offset_estimates=len(offs), best_tag=str(bestU.tag))
    if len(hel): key.update(helicity_abs_rel=float(hel.iloc[-1].helicity_abs_rel), kappa_prime_abs=float(hel.iloc[-1].kappa_prime_abs), kappa_prime_oddsign=float(hel.iloc[-1].kappa_prime_oddsign))
    if len(dc): key.update(macro_frob_Z_minus_ZF=float(dc.sort_values('n_b').iloc[-1].macro_frob_Z_minus_ZF_b), corr_of_differences=float(dc.sort_values('n_b').iloc[-1].corr_of_differences))
    for nm, fam in fams:
        if len(fam) >= 3:
            for nmin in (32, 64):
                for col in ('U_post', 'dual_obj_normalised'):
                    key['Uinf_minus_L_%s_%s_nmin%d' % (nm, col, nmin)] = float(extrap(fam, col, nmin)[2][0] - Lfe)
            key['richardson_minus_L_%s' % nm] = [(int(n), float(v - Lfe)) for n, v in extrap(fam)[0]]
            key['aitken_%s' % nm] = [(int(n), float(q), float(v - Lfe)) for n, q, v in extrap(fam)[1]]
    return '\n'.join(L), key

# =====================================================================================================
# 6. runners
# =====================================================================================================
def run_mult(job):
    """job: dict(cone, n, rho0, gamma, diag, [save], [solver], [dual]) -> row dict"""
    t0 = time.time()
    cone = job['cone']; n = job['n']
    if job.get('mesh') == 'wedge':                    # quarter-space: exact extruded fan, 2n cones
        P, T = wedge_fan_mesh(n)
    else:
        P, T = section_mesh(cone, template_polar(n, rho0=job['rho0'], gamma=job['gamma'], diag=job['diag'], nrad=job.get('nrad')))
    pr = ConeProblem(cone, P, T, use_sym=job.get('sym', True))
    r = pr.solve(solver=job.get('solver', 'clarabel'), tol=job.get('tol', 1e-9))
    i = r['info']
    row = dict(kind='mult', cone=cone, mesh=job.get('mesh', 'polar'), n=n, rho0=job.get('rho0'), gamma=job.get('gamma'), diag=job.get('diag'))
    if job.get('mesh') != 'wedge': row['nrad'] = len(polar_radii(n, job['rho0'], job['gamma'], job.get('nrad'))) - 1
    row.update(i)
    row['dual_obj_normalised'] = i['dual_obj_recomputed'] / i['dual_trace']
    row['bracket_width'] = i['U_post'] - row['dual_obj_normalised']
    Z = r['Z'] / i['dual_trace']; ev = np.linalg.eigvalsh(Z); tr = ev.sum(axis=1)
    row['Z_rank1_defect'] = float((tr - ev[:, -1]).sum())
    # where the dual mass sits: in-face distance A of the cone centroid to the axis point of its unit square,
    # counted only for squares whose axis ray lies on the boundary of K (an edge or a face point of K)
    Yc = pr.P[pr.T[pr.trep]].mean(axis=1); face = np.argmax(np.abs(Yc), axis=1)
    axp = np.zeros_like(Yc); axp[np.arange(len(Yc)), face] = np.sign(Yc[np.arange(len(Yc)), face])
    onb = ~interior_mask(axp, CONES[cone])
    Aax = np.sort(np.abs(Yc), axis=1)[:, 1]
    for nm, thr in (('Z_mass_bdry_axis_a<0.01', 0.01), ('Z_mass_bdry_axis_a<0.1', 0.1), ('Z_mass_bdry_axis_a<0.3', 0.3)):
        row[nm] = float(tr[onb & (Aax < thr)].sum())
    row['Z_mass_binding'] = float(tr[r['lmax'][pr.trep] > i['U_post'] - 1e-6].sum())
    if job.get('dual') and cone == 'octant':
        tr_ = trefftz_cached(job.get('M', 8), ALPHA6, job.get('quad', (0.15, 24, 12)))
        ZF = moment_matrices(pr, tr_.eval_pair)
        cmp_, cosT = compare_duals(pr, r['Z'], ZF, cell_labels(pr, n, polar_radii(n, job['rho0'], job['gamma'], job.get('nrad'))))
        row.update({'dual_' + k: v for k, v in cmp_.items()}); row['trefftz_kappa'] = float(tr_.ev[0])
        r['ZF'] = ZF
    if job.get('save'):
        np.savez_compressed(job['save'], rays=pr.P, cones=pr.T, m_nodal=r['M'], lambda_max=r['lmax'], rep_cones=pr.trep,
                            orbit_size=pr.tmult, Z_dual=r['Z'], ZF=r.get('ZF', np.zeros(0)), y_reduced=r['y'], U_post=i['U_post'],
                            params=json.dumps(dict(cone=cone, n=n, rho0=job.get('rho0'), gamma=job.get('gamma'), diag=job.get('diag'), nrad=job.get('nrad'))),
                            README=("FLOATING POINT, NOT CERTIFIED. Conical multiplier for the cone '%s' (apex at the origin). "
                                    "rays (N,3): direction vectors d of the mesh rays (points on the surface of the cube [-1,1]^3); "
                                    "cones (M,3): indices of the three rays spanning each simplicial cone (det[d1 d2 d3] > 0); "
                                    "m_nodal (N,3): values m(d) of the multiplier at the ray points; m is linear on each cone, "
                                    "m(x) = A_T x with A_T [d1 d2 d3] = [m1 m2 m3], homogeneous of degree 1, zero on the faces of K; "
                                    "lambda_max (M,): largest eigenvalue of W_T (spec section 1) recomputed from m_nodal; U_post = max of it; "
                                    "rep_cones: indices of the symmetry-representative cones used in the SDP; orbit_size: their orbit sizes; "
                                    "Z_dual (len(rep_cones),4,4): dual PSD matrices returned by the solver (ordering h,g1,g2,g3; sum of traces ~ 1); "
                                    "ZF: orbit_size * int_T F F^T of the Trefftz extremal pair, normalised to total trace 1 (if computed); "
                                    "y_reduced: SDP variables; params: mesh parameters (template_polar)." % cone))
    row['seconds'] = time.time() - t0
    return row

def run_dualconv(job):
    """compare the macro-cell aggregates (36 fixed cells) of the SDP dual Z and of ZF between two saved octant runs a, b:
       is Z - ZF a mesh effect (decreasing, uncorrelated) or systematic (stable, correlated)?"""
    res = {}
    for key in ('a', 'b'):
        d = np.load(job[key]); par = json.loads(str(d['params']))
        pr = ConeProblem.__new__(ConeProblem); pr.P = d['rays']; pr.T = d['cones']; pr.trep = d['rep_cones']
        fine, b2, macro = cell_labels(pr, par['n'], polar_radii(par['n'], par['rho0'], par['gamma'], par.get('nrad')))
        Z = d['Z_dual']; Z = Z / np.trace(Z, axis1=1, axis2=2).sum()
        res[key] = (np.unique(macro), _agg(Z, macro), _agg(d['ZF'], macro), par)
    (ua, Za, Fa, pa), (ub, Zb, Fb, pb) = res['a'], res['b']
    assert len(ua) == len(ub) and (ua == ub).all()
    Da = Za - Fa; Db = Zb - Fb
    nrm = lambda X: float(np.linalg.norm(X, axis=(1, 2)).sum())
    return dict(kind='dualconv', cone='octant', file_a=job['a'], file_b=job['b'], n_a=pa['n'], n_b=pb['n'], n_macro=int(len(ua)),
                macro_frob_Z_minus_ZF_a=nrm(Da), macro_frob_Z_minus_ZF_b=nrm(Db), corr_of_differences=float((Da * Db).sum() / math.sqrt((Da * Da).sum() * (Db * Db).sum())),
                macro_frob_ZF_a_minus_ZF_b=nrm(Fa - Fb), macro_frob_Z_a_minus_Z_b=nrm(Za - Zb),
                obj_of_difference_b=float(np.einsum('nij,ij->', Db, W0)))

def wedge_fan_mesh(n):
    """quarter space x1>0, x2>0: n equal sectors about the x3-axis, each cut into the cones over (+e3) and (-e3)."""
    ph = np.arange(n + 1) * math.pi / (2 * n)
    P = [(0, 0, 1.0), (0, 0, -1.0)] + [(math.cos(a), math.sin(a), 0.0) for a in ph]
    T = []
    for k in range(n):
        T += [(2 + k, 3 + k, 0), (3 + k, 2 + k, 1)]
    return np.array(P), np.array(T)

def run_fe(job):
    t0 = time.time()
    fe = CosseratFE(job['cone'], job['p'], job['pq'], job['nlay'], sub=job.get('sub', 1), tau=job.get('tau', 0.0))
    r = fe.solve(k=job.get('k', 3))
    F, Y, w, quo = fe.pair_at_quad(0)
    row = dict(kind='fe', cone=job['cone'], p=job['p'], pq=job['pq'], nlay=job['nlay'], sub=job.get('sub', 1), tau=job.get('tau', 0.0),
               n_el=r['n_el'], n_vel_scalar=r['n_vel_scalar'], n_pres=r['n_pres'], kappa1=r['kappa'][0], kappa2=r['kappa'][1],
               kappa3=r['kappa'][2] if len(r['kappa']) > 2 else None, pair_quotient=quo, matvecs=r['matvecs'], seconds=time.time() - t0)
    if job.get('tau', 0.0) == 0.0: row.update(fe.helicity)
    return row

def run_trefftz(job):
    t0 = time.time()
    al = {0: [], 6: ALPHA6, 12: ALPHA12}[job.get('nalpha', 6)]
    tr = TrefftzOctant(job['M'], al, job.get('tau', 0.0), quad=tuple(job.get('quad', (0.15, 24, 12))), rtol=job.get('rtol', 1e-10))
    r = tr.result()
    return dict(kind='trefftz', cone='octant', M=job['M'], nalpha=len(al), tau=job.get('tau', 0.0), quad=str(job.get('quad', (0.15, 24, 12))),
                rtol=job.get('rtol', 1e-10), nf=r['nf'], kept=r['kept'], nq=r['nq'], kappa1=r['kappa'][0], kappa2=r['kappa'][1], kappa3=r['kappa'][2],
                seconds=time.time() - t0)

def compact_npz(fin, fout, zdtype='float64'):
    """keep only the symmetry-representative cones of an octant multiplier file (the full mesh is recovered by the
       6 coordinate permutations) and verify the reconstruction."""
    d = np.load(fin)
    P = d['rays']; T = d['cones']; M = d['m_nodal']; rep = d['rep_cones']
    Tr = T[rep]; used = np.unique(Tr); new = -np.ones(len(P), int); new[used] = np.arange(len(used))
    rays = P[used]; cones = new[Tr]; m = M[used]
    G = np.array([np.eye(3)[list(p)] for p in itertools.permutations(range(3))])
    # verification 1: lambda_max on the representative cones from the compact data
    def lam(rays, cones, m):
        D = np.swapaxes(rays[cones], 1, 2); Mm = np.swapaxes(m[cones], 1, 2)
        A = np.swapaxes(np.linalg.solve(np.swapaxes(D, 1, 2), np.swapaxes(Mm, 1, 2)), 1, 2)
        return np.linalg.eigvalsh(W_of_A(A))[:, -1]
    l_rep = lam(rays, cones, m)
    # verification 2: rebuild the full mesh from the 6 images and compare with the stored full data
    l_full = np.concatenate([lam(rays @ Q.T, cones, m @ Q.T) for Q in G])
    key = lambda X: {tuple(k) for k in np.round(X, 9) + 0.0}
    allr = np.vstack([np.hstack([rays @ Q.T, m @ Q.T]) for Q in G])
    same = key(np.hstack([P, M])) == key(allr)
    bd = float(np.abs(m[(np.abs(rays) < 1e-12).any(axis=1)]).max())
    info = dict(U_post_stored=float(d['U_post']), U_post_from_compact_rep=float(l_rep.max()), U_post_from_6_images=float(l_full.max()),
                n_cones_full=int(len(T)), n_cones_images=int(6 * len(cones)), full_rays_and_values_reproduced=bool(same),
                max_abs_m_on_faces=bd, n_rays=int(len(rays)), n_cones=int(len(cones)))
    print(json.dumps(info))
    np.savez_compressed(fout, rays=rays, cones=cones, m_nodal=m, lambda_max=l_rep, orbit_size=d['orbit_size'], Z_dual=d['Z_dual'].astype(zdtype),
                        ZF=d['ZF'].astype(zdtype), group=G, U_post=float(l_full.max()), params=d['params'], verification=json.dumps(info),
                        README=("FLOATING POINT, NOT CERTIFIED. Best conical multiplier found for the octant K = {x_i > 0} (tangent cone of a cube vertex, apex at the origin), "
                                "stored on the fundamental domain of the S_3 symmetry (cones with x3 >= x1 >= x2 up to the mesh). "
                                "rays (N,3): ray points d on the cube surface max_i x_i = 1; cones (M,3): indices of the three rays spanning each simplicial cone; "
                                "m_nodal (N,3): multiplier values m(d); m is linear on each cone: m(x) = A_T x with A_T [d1 d2 d3] = [m1 m2 m3] (homogeneous of degree 1), m = 0 on the faces x_i = 0. "
                                "FULL MESH: for each of the 6 permutation matrices Q in group (6,3,3): rays -> rays @ Q.T, m_nodal -> m_nodal @ Q.T, same cones array "
                                "(i.e. m(Qx) = Q m(x)); rays on the symmetry planes coincide between images. "
                                "lambda_max (M,): largest eigenvalue of W_T (spec section 1, ordering h,g1,g2,g3) recomputed from m_nodal; U_post = max over the full mesh. "
                                "orbit_size (M,): number of images of each cone (6 here: no cone is cut by a symmetry plane); "
                                "Z_dual (M,4,4): dual PSD matrices returned by the SDP solver for these cones (sum of traces ~ 1); "
                                "ZF (M,4,4): orbit_size * int_T F F^T dA of the Trefftz extremal angular pair, total trace 1; "
                                "params: mesh parameters of template_polar in lbb3d_vertex.py; verification: reconstruction checks done by the compact subcommand."))

    return info

def _run(job):
    try:
        os.environ.setdefault('OMP_NUM_THREADS', '1')
        row = {'mult': run_mult, 'fe': run_fe, 'trefftz': run_trefftz, 'dualconv': run_dualconv}[job['kind']](job)
        row['tag'] = job.get('tag', ''); row['error'] = ''
    except Exception as e:
        import traceback; traceback.print_exc()
        row = dict(kind=job['kind'], cone=job.get('cone', ''), tag=job.get('tag', ''), error=repr(e))
    return row

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['jobs', 'collect', 'cache', 'compact', 'report'])
    ap.add_argument('--npz', nargs=2); ap.add_argument('--zdtype', default='float64'); ap.add_argument('--md', default='lbb3d_vertex_report.md')
    ap.add_argument('--links'); ap.add_argument('--where', default='')
    ap.add_argument('--jobs', help='json file with a list of job dicts')
    ap.add_argument('--out', default='rows.jsonl')
    ap.add_argument('--procs', type=int, default=4)
    ap.add_argument('--csv', default='lbb3d_vertex_runs.csv')
    ap.add_argument('--inputs', nargs='*')
    a = ap.parse_args()
    if a.cmd == 'compact':
        compact_npz(a.npz[0], a.npz[1], a.zdtype); return
    if a.cmd == 'report':
        txt, key = make_report(a.csv, a.md, json.load(open(a.links)) if a.links else None, a.where)
        open(a.md, 'w').write(txt); json.dump(key, open(a.md + '.key.json', 'w'), indent=1); print('wrote', a.md); return
    if a.cmd == 'cache':
        t = trefftz_cached(8, ALPHA6, (0.15, 24, 12)); print('trefftz cache: kappa', t.ev[:3]); return
    if a.cmd == 'jobs':
        jobs = json.load(open(a.jobs))
        import multiprocessing as mp
        with mp.Pool(a.procs, maxtasksperchild=1) as pool, open(a.out, 'a') as f:
            for row in pool.imap_unordered(_run, jobs, chunksize=1):
                f.write(json.dumps(row) + '\n'); f.flush()
                print(time.strftime('%H:%M:%S'), {k: row.get(k) for k in ('kind', 'cone', 'tag', 'n', 'tau', 'U_post', 'kappa1', 'status', 'seconds', 'error')}, flush=True)
        print('ALL_DONE', flush=True)
    else:
        rows = []
        for fn in a.inputs:
            rows += [json.loads(l) for l in open(fn) if l.strip()]
        keys = []
        for r in rows:
            for k in r:
                if k not in keys: keys.append(k)
        with open(a.csv, 'w', newline='') as f:
            wr = csv.DictWriter(f, fieldnames=keys); wr.writeheader()
            for r in rows: wr.writerow(r)
        print('wrote', a.csv, len(rows), 'rows')

if __name__ == '__main__':
    main()
