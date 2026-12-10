# Copyright (C) 2026 Federico Battista, Fabrizio Rossi, Stefano Smriglio
# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent ("by hand") check of the bounds the code computes: the
lifting operator (N(K), M(K,K) and their '+' versions) and theta / theta+.

Each model built by the code is compared with a reference written directly
from the definitions, sharing no code with SDPLifting.  The references work
on the full symmetric matrix Y of size (n+1) x (n+1), indexed by
(1, x_1, ..., x_n), with Y_00 = 1 and Y_0i = Y_ii:

    lifting   <sym(g h^T), Y> >= 0 for every pair (g, h) of homogenized forms
              g.(1, x) >= 0 of K — its LP rows b - a.x and the bounds x_i,
              1 - x_i:
                N(K) = M(K, Q)  g in rows(K), h in bounds  <->  lift_mode='ls'
                M(K, K)         g, h in rows(K), squares   <->  lift_mode='kk'
              '+' adds Y PSD
    theta     Y PSD, Y_ij = 0 on edges                     <->  Theta_SDP
    theta+    theta plus Y_ij >= 0 on non-edges            <->  Theta_plus_SDP

theta(G, w) is also checked against Lovasz's own definition on an n x n
matrix (a different variable space): max <sqrt(w) sqrt(w)^T, X>, tr X = 1,
X_ij = 0 on edges, X PSD.  LPs are solved with Gurobi, SDPs with MOSEK
(references via Fusion, code via SDPModel.to_lp / to_mosek).

Two feasible sets are compared through their support functions: both are
maximized along the same random directions and the optimal values must
agree.  Directions are weighted stable set objectives on x (the projection,
i.e. the bound the paper reports; some mixed-sign) and random weights on all
entries of Y (the whole lifted set).  Every value is also sandwiched by the
inclusions that must hold:

    integer optimum <= M(K,K) <= N(K) <= base LP
    integer optimum <= M+(K,K) <= N+(K) <= theta+(G) <= theta(G)

(N+(K) <= theta+ holds because every formulation here forces Y_ij = 0 on
edges once lifted.)  Values derived on paper anchor the references
themselves: N(FRAC) on the triangle and wheel_5, theta of C5 and wheel_5.

Instances: the three hand-typed LPs in tests/fixtures/*.lp, and the five
pipeline formulations (edge, cov, nod_gamma, nod_theta, nod_alpha) of the
graphs in tests/fixtures/graphs — frozen copies (Dec 2026) of
data/StableSets/testGraphs with their theta caches — plus C5 for theta.
data/ is never read, so graphs added to testGraphs do not change this test.
"""

import itertools
import json
import math
import os
import zlib

import networkx as nx
import numpy as np
import pytest
from scipy import sparse

gp = pytest.importorskip('gurobipy')

from pyModules.Graphs import (greedy_clique_cover_letchford_et_al,
                              read_graph_from_dimacs)
from pyModules.LinearFormulations import FRAC, NOD, QSTABC
from pyModules.SDPLifting import (Theta_plus_SDP, Theta_SDP,
                                  _compute_m_plus_model)

FIXTURES = os.path.join(os.path.dirname(__file__), 'fixtures')
GRAPH_DIR = os.path.join(FIXTURES, 'graphs')

# The LPs of tests/fixtures/*.lp typed by hand: (n, [({var: a_var}, b)])
# for rows a.x <= b over 1-based variables.
HAND_LPS = {
    'triangle': (3, [({1: 1., 2: 1.}, 1.), ({1: 1., 3: 1.}, 1.),
                     ({2: 1., 3: 1.}, 1.)]),
    'nod':      (3, [({1: 2., 2: 1., 3: 1.}, 2.), ({2: 1., 3: 1.}, 1.)]),
    'clique':   (4, [({1: 1., 2: 1., 3: 1.}, 1.), ({3: 1., 4: 1.}, 1.)]),
}
GRAPHS = ('G_hat', 'antiweb_8_3', 'antiweb_10_3', 'wheel_5')
FORMULATIONS = ('edge', 'cov', 'nod_gamma', 'nod_theta', 'nod_alpha')
CASES = list(HAND_LPS) + ['%s-%s' % (g, f) for g in GRAPHS for f in FORMULATIONS]
THETA_GRAPHS = GRAPHS + ('C5',)

LP_TOL = 1e-6
SDP_TOL = 1e-5


@pytest.fixture(scope='module')
def env():
    e = gp.Env(empty=True)
    e.setParam('OutputFlag', 0)
    e.start()
    yield e
    e.dispose()


# ---------------------------------------------------------------------------
# Instances: base rows typed/derived independently, LP file from the builders
# ---------------------------------------------------------------------------

def _graph(name):
    if name == 'C5':
        return nx.cycle_graph(5)
    return read_graph_from_dimacs(os.path.join(GRAPH_DIR, name + '.stb'))


def _edge_rows(G):
    """Edge rows x_u + x_v <= 1: their 0/1 points are the stable sets."""
    return [({u + 1: 1., v + 1: 1.}, 1.) for u, v in G.edges()]


def _neighborhood_alpha(G, v):
    """alpha(G[N(v)]) by enumeration (neighborhoods here have <= 5 nodes)."""
    H = G.subgraph(G[v])
    for r in range(len(H), 0, -1):
        for S in itertools.combinations(H, r):
            if not any(H.has_edge(a, b) for a, b in itertools.combinations(S, 2)):
                return float(r)
    return 0.


def _theta_cache(graph):
    """Frozen theta coefficients {0-based node: value} of a fixture graph."""
    with open(os.path.join(GRAPH_DIR, graph + '_theta.json')) as f:
        return {int(v): c[0] for v, c in json.load(f).items()}


def _instance(case, tmp_path):
    """(n, base rows, path of the LP file the lifting reads, graph or None)."""
    if case in HAND_LPS:
        n, rows = HAND_LPS[case]
        return n, rows, os.path.join(FIXTURES, case + '.lp'), None

    graph, relax = case.split('-')
    G = _graph(graph)
    name, out = case.replace('-', '_'), str(tmp_path)
    if relax == 'edge':
        rows = _edge_rows(G)
        FRAC(G, name, dir_path=out)
    elif relax == 'cov':
        rows = [({k + 1: 1. for k in K}, 1.)
                for K in greedy_clique_cover_letchford_et_al(G) if len(K) > 1]
        QSTABC(G, name, dir_path=out)
    else:
        r = {'nod_gamma': lambda: {v: float(d) for v, d in G.degree()},
             'nod_alpha': lambda: {v: _neighborhood_alpha(G, v) for v in G},
             'nod_theta': lambda: _theta_cache(graph),
             }[relax]()
        rows = []
        for v in G:
            a = {u + 1: 1. for u in G[v]}
            a[v + 1] = r[v]
            rows.append((a, r[v]))
        NOD(G, name, r, out)
    return G.number_of_nodes(), rows, os.path.join(out, name + '.lp'), G


def _directions(case, n, n_x, n_y):
    """[(label, {(i, j): c})], i >= j: maximize sum c_ij Y_ij.

    'ones' is the paper's objective; x* are weighted stable set objectives
    (the last two mixed-sign); Y* weight every entry of Y but Y_00.
    """
    rng = np.random.default_rng(zlib.crc32(case.encode()))
    dirs = [('ones', {(i, i): 1. for i in range(1, n + 1)})]
    for k in range(n_x):
        w = rng.integers(-4, 10, n) if k >= n_x - 2 else rng.integers(1, 10, n)
        dirs.append(('x%d' % k, {(i + 1, i + 1): float(w[i]) for i in range(n)}))
    for k in range(n_y):
        dirs.append(('Y%d' % k, {(i, j): float(rng.normal())
                                 for i in range(n + 1) for j in range(i + 1)
                                 if i > 0}))
    return dirs


# ---------------------------------------------------------------------------
# References: full Y, rows written from the definitions
# ---------------------------------------------------------------------------

def _sym(dim, i, j):
    """vec of the symmetric unit matrix: <_sym(i, j), Y> = Y_ij."""
    Z = np.zeros((dim, dim))
    Z[i, j] += .5
    Z[j, i] += .5
    return Z.ravel()


def _homogenization(dim):
    """(E, e): Y_00 = 1 and Y_0i = Y_ii."""
    E = [_sym(dim, 0, 0)] + [_sym(dim, i, 0) - _sym(dim, i, i)
                             for i in range(1, dim)]
    return np.array(E), np.concatenate(([1.], np.zeros(dim - 1)))


def _lifting_system(n, rows, operator):
    """(G, E, e) over vec(Y): G vec(Y) >= 0 (products), E vec(Y) = e."""
    dim = n + 1
    I = np.eye(dim)
    lp_forms = []
    for a, b in rows:
        g = b * I[0]
        for v, c in a.items():
            g = g - c * I[v]
        lp_forms.append(g)
    bounds = [I[i] for i in range(1, dim)] + [I[0] - I[i] for i in range(1, dim)]
    forms = lp_forms + bounds
    if operator == 'N':
        pairs = itertools.product(forms, bounds)
    else:
        pairs = itertools.combinations_with_replacement(forms, 2)
    G = np.array([(np.outer(g, h) + np.outer(h, g)).ravel() / 2
                  for g, h in pairs])
    E, e = _homogenization(dim)
    return G, E, e


def _theta_system(graph, plus):
    """(G, E, e) over vec(Y) for theta (plus=False) or theta+ (plus=True)."""
    dim = graph.number_of_nodes() + 1
    E, e = _homogenization(dim)
    zeros = [_sym(dim, u + 1, v + 1) for u, v in graph.edges()]
    E, e = np.vstack([E] + zeros), np.concatenate([e, np.zeros(len(zeros))])
    G = [_sym(dim, u + 1, v + 1) for u, v in itertools.combinations(graph, 2)
         if plus and not graph.has_edge(u, v)]
    return np.array(G).reshape(-1, dim * dim), E, e


def _full_objective(c, dim):
    obj = np.zeros(dim * dim)
    for (i, j), v in c.items():
        obj[i * dim + j] = v
    return obj


def _reference_lp_values(env, n, rows, operator, dirs):
    dim = n + 1
    G, E, e = _lifting_system(n, rows, operator)
    sym = [_full_objective({(i, j): 1., (j, i): -1.}, dim)   # Y_ij = Y_ji
           for i, j in itertools.combinations(range(dim), 2)]
    A = np.vstack([G, E, np.array(sym)])
    senses = np.array(['>'] * len(G) + ['='] * (len(E) + len(sym)))
    rhs = np.concatenate([np.zeros(len(G)), e, np.zeros(len(sym))])
    return _lp_max(env, A, senses, rhs, -np.inf, np.inf,
                   [_full_objective(c, dim) for _, c in dirs])


def _fusion_max(dim, G, E, e, dirs):
    """max <c, Y> over {Y PSD, G vec(Y) >= 0, E vec(Y) = e} per direction."""
    mf = pytest.importorskip('mosek.fusion')

    def matrix(D):
        S = sparse.coo_matrix(D)
        return mf.Matrix.sparse(S.shape[0], S.shape[1], S.row.tolist(),
                                S.col.tolist(), S.data.tolist())

    values = []
    with mf.Model() as M:
        Y = M.variable(mf.Domain.inPSDCone(dim))
        y = Y.reshape(dim * dim)
        if len(G):
            M.constraint(mf.Expr.mul(matrix(G), y), mf.Domain.greaterThan(0.))
        M.constraint(mf.Expr.mul(matrix(E), y), mf.Domain.equalsTo(e.tolist()))
        for _, c in dirs:
            M.objective(mf.ObjectiveSense.Maximize,
                        mf.Expr.dot(_full_objective(c, dim).tolist(), y))
            M.solve()
            assert M.getPrimalSolutionStatus() == mf.SolutionStatus.Optimal
            values.append(M.primalObjValue())
    return values


def _reference_sdp_values(n, rows, operator, dirs):
    return _fusion_max(n + 1, *_lifting_system(n, rows, operator), dirs)


def _reference_theta_values(graph, plus, dirs):
    return _fusion_max(graph.number_of_nodes() + 1,
                       *_theta_system(graph, plus), dirs)


def _lovasz_theta(graph, w):
    """theta(G, w) = max <sqrt(w) sqrt(w)^T, X>: tr X = 1, X_uv = 0 on edges."""
    mf = pytest.importorskip('mosek.fusion')
    n = graph.number_of_nodes()
    s = np.sqrt(np.asarray(w, dtype=float))
    with mf.Model() as M:
        X = M.variable(mf.Domain.inPSDCone(n))
        M.constraint(mf.Expr.sum(X.diag()), mf.Domain.equalsTo(1.))
        for u, v in graph.edges():
            M.constraint(X.index(u, v), mf.Domain.equalsTo(0.))
        M.objective(mf.ObjectiveSense.Maximize,
                    mf.Expr.dot(mf.Matrix.dense(np.outer(s, s).tolist()), X))
        M.solve()
        assert M.getPrimalSolutionStatus() == mf.SolutionStatus.Optimal
        return M.primalObjValue()


# ---------------------------------------------------------------------------
# Code under test: packed SDPModel, through its LP and MOSEK exports
# ---------------------------------------------------------------------------

def _code_lp_values(env, model, dirs):
    d = model.to_lp()
    objs = []
    for _, c in dirs:
        obj = np.zeros(d['num_cols'])
        for (i, j), v in c.items():
            obj[i * (i + 1) // 2 + j] = v                   # packed (i, j), i >= j
        objs.append(obj)
    return _lp_max(env, d['A'], d['senses'], d['rhs'], d['lb'], d['ub'], objs)


def _code_sdp_values(model, dirs):
    mosek = pytest.importorskip('mosek')
    d = model.to_mosek()
    values = []
    with mosek.Task() as task:
        task.appendcons(d['num_rows'])
        task.appendbarvars([d['dim']])
        task.putbarablocktriplet(d['A_cons'].tolist(), [0] * len(d['A_val']),
                                 d['A_rows'].tolist(), d['A_cols'].tolist(),
                                 d['A_val'].tolist())
        bk = [mosek.boundkey.fx if s == '=' else
              mosek.boundkey.lo if s == '>' else
              mosek.boundkey.up for s in d['row_senses']]
        task.putconboundlist(list(range(d['num_rows'])), bk,
                             d['blc'].tolist(), d['buc'].tolist())
        task.putobjsense(mosek.objsense.maximize)
        for _, c in dirs:
            # MOSEK's lower-triangle convention counts off-diagonals twice
            trip = [(i, j, v if i == j else v / 2) for (i, j), v in c.items() if v]
            ri, ci, vi = (list(t) for t in zip(*trip))
            task.putbarcj(0, [task.appendsparsesymmat(d['dim'], ri, ci, vi)], [1.])
            task.optimize()
            assert task.getsolsta(mosek.soltype.itr) == mosek.solsta.optimal
            values.append(task.getprimalobj(mosek.soltype.itr))
    return values


# ---------------------------------------------------------------------------
# Shared helpers: LP solve, integer optimum, base LP, comparisons
# ---------------------------------------------------------------------------

def _lp_max(env, A, senses, rhs, lb, ub, objs):
    m = gp.Model(env=env)
    y = m.addMVar(A.shape[1], lb=lb, ub=ub)
    for s in '<>=':
        mask = senses == s
        if mask.any():
            m.addMConstr(A[mask], y, s, rhs[mask])
    values = []
    for obj in objs:
        m.setObjective(obj @ y, gp.GRB.MAXIMIZE)
        m.optimize()
        assert m.Status == gp.GRB.OPTIMAL
        values.append(m.ObjVal)
    m.dispose()
    return values


def _integer_values(n, rows, dirs):
    """max over feasible 0/1 points y = (1, x) of sum c_ij y_i y_j."""
    X = np.array(list(itertools.product((0., 1.), repeat=n)))
    for a, b in rows:
        X = X[sum(c * X[:, v - 1] for v, c in a.items()) <= b + 1e-9]
    Y = np.hstack([np.ones((len(X), 1)), X])
    return [max(sum(v * Y[:, i] * Y[:, j] for (i, j), v in c.items()))
            for _, c in dirs]


def _base_lp_values(env, n, rows, dirs):
    """max w.x over the base LP for x-directions; None for Y-directions."""
    A = np.zeros((len(rows), n))
    for k, (a, _) in enumerate(rows):
        for v, c in a.items():
            A[k, v - 1] = c
    b = np.array([b for _, b in rows])
    x_dirs = [k for k, (_, c) in enumerate(dirs) if all(i == j for i, j in c)]
    objs = [np.array([dirs[k][1].get((i, i), 0.) for i in range(1, n + 1)])
            for k in x_dirs]
    vals = _lp_max(env, A, np.array(['<'] * len(rows)), b, 0., 1., objs)
    out = [None] * len(dirs)
    for k, v in zip(x_dirs, vals):
        out[k] = v
    return out


def _close(a, b, tol):
    return abs(a - b) <= tol * max(1., abs(a))


def _compare(dirs, ref, code, tol):
    return ['%s %s: reference %.8f, code %.8f' % (op, label, ref[op][k], code[op][k])
            for op in ref for k, (label, _) in enumerate(dirs)
            if not _close(ref[op][k], code[op][k], tol)]


def _check_chain(dirs, chain, tol):
    """Each list in chain must be nondecreasing (entries None are skipped)."""
    problems = []
    for k, (label, _) in enumerate(dirs):
        vals = [(name, v[k]) for name, v in chain if v[k] is not None]
        for (n1, v1), (n2, v2) in zip(vals, vals[1:]):
            if v1 > v2 + tol * max(1., abs(v2)):
                problems.append('%s: %s %.8f > %s %.8f' % (label, n1, v1, n2, v2))
    return problems


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

class TestLiftingAgainstReference:
    """N(K) <-> lift_mode='ls', M(K,K) <-> lift_mode='kk'; see module docstring."""

    @pytest.mark.parametrize('case', CASES)
    def test_lp_matches_reference(self, case, env, tmp_path):
        n, rows, lp_path, _ = _instance(case, tmp_path)
        dirs = _directions(case, n, n_x=6, n_y=4)
        ref = {'N(K)': _reference_lp_values(env, n, rows, 'N', dirs),
               'M(K,K)': _reference_lp_values(env, n, rows, 'M', dirs)}
        code = {'N(K)': _code_lp_values(
                    env, _compute_m_plus_model(lp_path, lift_mode='ls'), dirs),
                'M(K,K)': _code_lp_values(
                    env, _compute_m_plus_model(lp_path, lift_mode='kk',
                                               include_squares=True), dirs)}
        problems = _compare(dirs, ref, code, LP_TOL)
        problems += _check_chain(dirs, [('integer', _integer_values(n, rows, dirs)),
                                        ('M(K,K)', ref['M(K,K)']),
                                        ('N(K)', ref['N(K)']),
                                        ('base LP', _base_lp_values(env, n, rows, dirs))],
                                 LP_TOL)
        assert not problems, '\n'.join(problems)

    @pytest.mark.parametrize('case', CASES)
    def test_sdp_matches_reference(self, case, tmp_path):
        pytest.importorskip('mosek')
        n, rows, lp_path, graph = _instance(case, tmp_path)
        dirs = _directions(case, n, n_x=3, n_y=2)
        ref = {'N+(K)': _reference_sdp_values(n, rows, 'N', dirs),
               'M+(K,K)': _reference_sdp_values(n, rows, 'M', dirs)}
        # kk without squares, as the pipeline writes it: squares are implied by PSD
        code = {'N+(K)': _code_sdp_values(
                    _compute_m_plus_model(lp_path, lift_mode='ls'), dirs),
                'M+(K,K)': _code_sdp_values(
                    _compute_m_plus_model(lp_path, lift_mode='kk'), dirs)}
        problems = _compare(dirs, ref, code, SDP_TOL)
        chain = [('integer', _integer_values(n, rows, dirs)),
                 ('M+(K,K)', ref['M+(K,K)']), ('N+(K)', ref['N+(K)'])]
        if graph is not None:
            chain += [('theta+', _code_sdp_values(Theta_plus_SDP(graph), dirs)),
                      ('theta', _code_sdp_values(Theta_SDP(graph), dirs))]
        problems += _check_chain(dirs, chain, SDP_TOL)
        assert not problems, '\n'.join(problems)

    @pytest.mark.parametrize('case,base,lifted', [
        # N(FRAC) satisfies every odd cycle inequality (Lovasz-Schrijver 1991).
        # triangle: x1 + x2 + x3 <= 1, against 3/2 for FRAC.
        ('triangle', 1.5, 1.0),
        # wheel_5 (hub h + rim C5): rim sum <= 2 and hub triangles
        # x_h + x_i + x_i+1 <= 1; 1/5 of the triangles plus 3/5 of the rim
        # give x_h + rim <= 2.2, attained by rim 0.4, hub 0.2. FRAC: all 1/2.
        ('wheel_5-edge', 3.0, 2.2),
    ])
    def test_hand_computed_values(self, case, base, lifted, env, tmp_path):
        """The reference itself reproduces values derived on paper."""
        n, rows, lp_path, _ = _instance(case, tmp_path)
        dirs = _directions(case, n, n_x=0, n_y=0)            # 'ones' only
        assert _close(_base_lp_values(env, n, rows, dirs)[0], base, LP_TOL)
        assert _close(_reference_lp_values(env, n, rows, 'N', dirs)[0], lifted, LP_TOL)
        model = _compute_m_plus_model(lp_path, lift_mode='ls')
        assert _close(_code_lp_values(env, model, dirs)[0], lifted, LP_TOL)


class TestThetaAgainstReference:
    """theta <-> Theta_SDP, theta+ <-> Theta_plus_SDP; see module docstring."""

    @pytest.mark.parametrize('graph', THETA_GRAPHS)
    def test_theta_matches_reference(self, graph):
        pytest.importorskip('mosek')
        G = _graph(graph)
        n = G.number_of_nodes()
        dirs = _directions('theta-' + graph, n, n_x=4, n_y=3)
        ref = {'theta': _reference_theta_values(G, False, dirs),
               'theta+': _reference_theta_values(G, True, dirs)}
        code = {'theta': _code_sdp_values(Theta_SDP(G), dirs),
                'theta+': _code_sdp_values(Theta_plus_SDP(G), dirs)}
        problems = _compare(dirs, ref, code, SDP_TOL)
        problems += _check_chain(dirs, [('integer', _integer_values(n, _edge_rows(G), dirs)),
                                        ('theta+', ref['theta+']),
                                        ('theta', ref['theta'])], SDP_TOL)
        assert not problems, '\n'.join(problems)

    @pytest.mark.parametrize('graph', THETA_GRAPHS)
    def test_theta_matches_lovasz_definition(self, graph):
        """Theta_SDP along w >= 0 equals Lovasz's theta(G, w) on n x n X."""
        pytest.importorskip('mosek')
        G = _graph(graph)
        n = G.number_of_nodes()
        # 'ones' and x0..x3: the positive weights (x4, x5 are mixed-sign)
        dirs = _directions('lovasz-' + graph, n, n_x=6, n_y=0)[:5]
        code = _code_sdp_values(Theta_SDP(G), dirs)
        problems = []
        for (label, c), value in zip(dirs, code):
            expected = _lovasz_theta(G, [c[(i, i)] for i in range(1, n + 1)])
            if not _close(expected, value, SDP_TOL):
                problems.append('%s: Lovasz %.8f, code %.8f' % (label, expected, value))
        assert not problems, '\n'.join(problems)

    @pytest.mark.parametrize('graph,theta,theta_plus', [
        # theta(C5) = sqrt(5) (Lovasz 1979); its optimal matrix is a
        # nonnegative circulant, so theta+ = theta.
        ('C5', math.sqrt(5), math.sqrt(5)),
        # wheel_5 is K1 joined to C5, and theta of a join is the max of the
        # two thetas: max(1, sqrt(5)).  The C5 solution stays optimal.
        ('wheel_5', math.sqrt(5), math.sqrt(5)),
    ])
    def test_hand_computed_theta(self, graph, theta, theta_plus):
        pytest.importorskip('mosek')
        G = _graph(graph)
        dirs = _directions(graph, G.number_of_nodes(), n_x=0, n_y=0)
        for name, value, plus in (('theta', theta, False),
                                  ('theta+', theta_plus, True)):
            assert _close(_reference_theta_values(G, plus, dirs)[0], value, SDP_TOL), name
            model = Theta_plus_SDP(G) if plus else Theta_SDP(G)
            assert _close(_code_sdp_values(model, dirs)[0], value, SDP_TOL), name
