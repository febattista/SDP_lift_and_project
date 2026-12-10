# Copyright (C) 2024 Federico Battista, Fabrizio Rossi, Stefano Smriglio
# SPDX-License-Identifier: GPL-3.0-or-later
# Experiment script: solves the M(K,K) LP relaxation of the LP formulations
# (nod_gamma, nod_theta, nod_alpha, edge, cov) of the instances listed below
# with Gurobi barrier, and appends one row per run to
# results/m_kk_test/results_m_kk.csv.
#
# Coefficients and LP files must already exist (run model_building.py first):
# a run whose graph or LP file is missing is skipped with a warning. A run
# with a complete row in the results csv is skipped too, so the script can be
# stopped and restarted at any time.
#
# Usage (from scripts/):
#   python experiment_m_kk.py --dry-run                  # size map, no solves
#   python experiment_m_kk.py                            # full run
#   nohup python experiment_m_kk.py > run.log 2>&1 &     # on the server

import sys, os, csv, time, argparse, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

# Set the BLAS thread count before numpy is imported (see model_building.py);
# an existing setting is respected.
os.environ.setdefault('OMP_NUM_THREADS', '4')

import numpy as np
import gurobipy as gp
from gurobipy import GRB

from pyModules.Graphs import read_graph_from_dimacs
from pyModules.SDPLifting import _compute_m_plus_model, read_constr_from_lp


data_dir    = os.path.join('..', 'data', 'StableSets')
results_dir = os.path.join('..', 'results', 'm_kk_test')

# Instances: every smallDIMACS graph, the DIMACS graphs in DIMACS_SUBSET and
# the Random graphs whose size is in RANDOM_SIZES
datasets    = ['smallDIMACS', 'DIMACS', 'Random']
relaxations = ['nod_gamma', 'nod_theta', 'nod_alpha', 'edge', 'cov']

DIMACS_SUBSET = [
    'brock400_1', 'brock400_2', 'brock400_3', 'brock400_4',
    'p_hat300-1', 'p_hat300-2', 'p_hat300-3',
    'keller4', 'sanr400_0.5', 'sanr400_0.7',
]
RANDOM_SIZES = ['150', '175', '200']

CSV_FIELDS = [
    'dataset', 'instance', 'relax', 'n', 'edges', 'graph_density',
    'lp_rows', 'cols', 'est_rows', 'est_nnz',
    'rows', 'nnz', 'A_density', 'avg_row_nnz', 'max_row_nnz',
    'build_time', 'solve_time', 'status', 'objval', 'lp_bound',
    'alpha', 'rel_gap', 'bar_iters', 'simplex_iters', 'threads',
]

# One-line warnings, in the style of the [SKIP] messages
warnings.formatwarning = lambda message, *args, **kwargs: '  [WARNING] %s\n' % message


def _banner(title):
    print("\n--- %-44s" % (title + ' ') + '-' * max(0, 46 - len(title)))


def experiment_instances(d, graph_dir):
    """Names of the graphs of dataset d that are part of the experiment."""
    if d == 'DIMACS':
        return DIMACS_SUBSET
    names = sorted(os.path.splitext(f)[0] for f in os.listdir(graph_dir)
                   if f.endswith('.stb'))
    if d == 'Random':
        # Random graph names are G_<n>_<density>_<seed>
        names = [g for g in names if g.split('_')[1] in RANDOM_SIZES]
    return names


def load_alpha(data_path, d):
    """{graph name: alpha(G)} from the dataset's aux_data csv, {} if absent."""
    path = os.path.join(data_path, 'aux_data_%s.csv' % d.lower())
    alpha = {}
    if os.path.exists(path):
        with open(path) as f:
            next(f)                     # header
            for line in f:
                parts = line.split()    # whitespace-separated
                if len(parts) >= 2:
                    alpha[parts[0]] = float(parts[1])
    return alpha


def estimate(constrs):
    """(n, m, est_rows, est_nnz) of the M(K,K) model with squares.

    The homogenized forms have supports s = |a| + 1 for an LP row a.x <= b,
    and 1 and 2 for the bounds x_i >= 0 and 1 - x_i >= 0. The product row of
    forms k <= l has at most s_k * s_l nonzeros, so
    sum_{k <= l} s_k s_l = ((sum s)^2 + sum s^2) / 2 bounds the matrix mass.
    """
    n, lp_rows = len(constrs[0]), constrs[1:]
    s = np.array([len(c) + 1 for c, _ in lp_rows] + [1] * n + [2] * n,
                 dtype=np.float64)
    est_rows = len(s) * (len(s) + 1) // 2
    est_nnz  = (s.sum() ** 2 + (s ** 2).sum()) / 2
    return n, len(lp_rows), est_rows, int(est_nnz)


def completed_runs(csv_path):
    """{(dataset, instance, relax)} of the runs with a complete row in the csv.

    A row is complete when it has every column and a solver status; a line
    cut short by an interrupted write is not.
    """
    done = set()
    if os.path.exists(csv_path):
        with open(csv_path, newline='') as f:
            for row in csv.DictReader(f):
                if all(row.get(k) is not None for k in CSV_FIELDS) and row['status']:
                    done.add((row['dataset'], row['instance'], row['relax']))
    return done


def append_row(csv_path, row):
    """Append one result row, writing the header if the csv is new."""
    header = None
    if os.path.exists(csv_path):
        with open(csv_path, newline='') as f:
            header = next(csv.reader(f), None)
    with open(csv_path, 'a', newline='') as f:
        # an existing csv keeps its own column layout
        writer = csv.DictWriter(f, fieldnames=header or CSV_FIELDS,
                                extrasaction='ignore', restval='')
        if not header:
            writer.writeheader()
        writer.writerow(row)


def solve_barrier(model, time_limit, threads, log_file, lp_file):
    """Solve the M(K,K) LP of model with Gurobi barrier, without crossover.

    The lifted LP is written to lp_file before solving.
    """
    d = model.to_lp()

    # Gurobi logs to log_file only (OutputFlag = 0 would silence it too)
    with gp.Env(empty=True) as env:
        env.setParam('LogToConsole', 0)
        env.setParam('LogFile', log_file)
        env.start()
        with gp.Model('m_kk', env=env) as lp:
            lp.Params.Method    = 2          # barrier
            lp.Params.Crossover = 0          # bound only: no basic solution needed
            lp.Params.TimeLimit = time_limit
            lp.Params.Threads   = threads

            y = lp.addMVar(d['num_cols'], lb=d['lb'], ub=d['ub'], name='y')
            lp.setObjective(d['obj'] @ y, GRB.MINIMIZE)
            for sense in ('<', '>', '='):
                mask = d['senses'] == sense
                if mask.any():
                    lp.addMConstr(d['A'][mask], y, sense, d['rhs'][mask])
            lp.write(lp_file)

            t0 = time.time()
            lp.optimize()
            solve_time = time.time() - t0

            status = {GRB.OPTIMAL: 'optimal', GRB.TIME_LIMIT: 'timelimit',
                      GRB.NUMERIC: 'numeric'}.get(lp.Status, 'status_%d' % lp.Status)
            try:
                objval = lp.ObjVal
            except gp.GurobiError:
                objval = float('nan')
            return {
                'status':        status,
                'objval':        objval,
                'solve_time':    solve_time,
                'bar_iters':     int(lp.BarIterCount),
                'simplex_iters': int(lp.IterCount),
            }

parser = argparse.ArgumentParser(
    description='Solve the M(K,K) LP relaxations with Gurobi barrier.')
parser.add_argument('--time-limit', type=float, default=7200.,
                    help='Gurobi TimeLimit in seconds, solve phase only '
                         '(default 7200)')
parser.add_argument('--threads', type=int, default=0,
                    help='Gurobi Threads (default 0 = all cores)')
parser.add_argument('--rows-cap', type=float, default=2e7,
                    help='skip models with more estimated rows (default 2e7)')
parser.add_argument('--nnz-cap', type=float, default=8e8,
                    help='skip models with more estimated nonzeros '
                         '(default 8e8, ~10 GB peak)')
parser.add_argument('--dry-run', action='store_true',
                    help='list the runs and their estimated sizes; '
                         'solve nothing, write nothing')
args = parser.parse_args()

csv_path   = os.path.join(results_dir, 'results_m_kk.csv')
log_dir    = os.path.join(results_dir, 'gurobi_logs')
lp_out_dir = os.path.join(results_dir, 'lp')        # lifted M(K,K) LPs

if not args.dry_run:
    for path in [results_dir, log_dir, lp_out_dir]:
        os.makedirs(path, exist_ok=True)

done = completed_runs(csv_path)

# ------------------------------------------------------------------
# PHASE 1: Run selection
# ------------------------------------------------------------------
# One run per (graph, relaxation). Runs with a complete row in the csv
# are done; runs whose graph or LP file is missing are skipped with a
# warning. The others get the size estimate of their M(K,K) model.
_banner("Phase 1: Run selection")
runs = []
for d in datasets:
    data_path = os.path.join(data_dir, d)
    graph_dir = os.path.join(data_path, 'graphs')
    lp_dir    = os.path.join(data_path, 'lp')

    if not os.path.exists(graph_dir):
        warnings.warn('%s: graph directory not found, dataset skipped' % graph_dir)
        continue

    alpha = load_alpha(data_path, d)
    n_done = n_runs = 0
    for graphname in experiment_instances(d, graph_dir):
        graph_path = os.path.join(graph_dir, graphname + '.stb')
        if not os.path.exists(graph_path):
            warnings.warn('%s: graph not found, runs skipped' % graph_path)
            continue
        G = None
        for relax in relaxations:
            if (d, graphname, relax) in done:
                n_done += 1
                continue
            lp_path = os.path.join(lp_dir, '%s_%s.lp' % (graphname, relax))
            if not os.path.exists(lp_path):
                warnings.warn('%s: LP file not found, run skipped' % lp_path)
                continue
            if G is None:
                G = read_graph_from_dimacs(graph_path)
            n, m, est_rows, est_nnz = estimate(list(read_constr_from_lp(lp_path)))
            runs.append({
                'dataset':  d,
                'instance': graphname,
                'relax':    relax,
                'lp_path':  lp_path,
                'n':        n,
                'edges':    G.number_of_edges(),
                'density':  2. * G.number_of_edges() / (n * (n - 1)),
                'm':        m,
                'est_rows': est_rows,
                'est_nnz':  est_nnz,
                'alpha':    alpha.get(graphname),
            })
            n_runs += 1
    print("  > %-12s %4d runs to do, %4d already done" % (d, n_runs, n_done))

# ------------------------------------------------------------------
# PHASE 2: M(K,K) build and solve
# ------------------------------------------------------------------
# Cheapest runs first. Each run builds the M+(K,K) lifting of the LP
# (with squares) in memory, solves the M(K,K) LP — the lifting without
# the PSD constraint — with Gurobi barrier, and appends one row to the
# csv. Runs over the size caps are skipped and leave no row, so a later
# start with larger caps picks them up.
_banner("Phase 2: M(K,K) build and solve")
runs.sort(key=lambda r: r['est_nnz'])
for r in runs:
    d, graphname, relax = r['dataset'], r['instance'], r['relax']
    label = '%-12s %-24s %-9s' % (d, graphname, relax)

    if r['est_rows'] > args.rows_cap or r['est_nnz'] > args.nnz_cap:
        print("  [SKIP] %s est_rows=%.2e est_nnz=%.2e (over the size caps)"
              % (label, r['est_rows'], r['est_nnz']), flush=True)
        continue
    if args.dry_run:
        print("  > %s n=%-4d m=%-6d est_rows=%.2e est_nnz=%.2e"
              % (label, r['n'], r['m'], r['est_rows'], r['est_nnz']))
        continue

    t0 = time.time()
    model = _compute_m_plus_model(r['lp_path'], lift_mode='kk',
                                  include_squares=True)
    build_time = time.time() - t0

    res = solve_barrier(
        model, args.time_limit, args.threads,
        log_file=os.path.join(log_dir, '%s_%s.log' % (graphname, relax)),
        lp_file=os.path.join(lp_out_dir, '%s_%s_m_kk.lp' % (graphname, relax)),
    )

    # The LP maximizes sum x: Gurobi minimizes its negation
    lp_bound = -res['objval'] if res['status'] == 'optimal' else ''
    rel_gap  = ''
    if r['alpha'] and lp_bound != '':
        rel_gap = (lp_bound - r['alpha']) / r['alpha']

    row_nnz = np.diff(model.A.indptr)
    append_row(csv_path, {
        'dataset':       d,
        'instance':      graphname,
        'relax':         relax,
        'n':             r['n'],
        'edges':         r['edges'],
        'graph_density': r['density'],
        'lp_rows':       r['m'],
        'cols':          model.packed_dim,
        'est_rows':      r['est_rows'],
        'est_nnz':       r['est_nnz'],
        'rows':          model.num_rows,
        'nnz':           model.A.nnz,
        'A_density':     model.A.nnz / (model.num_rows * model.packed_dim),
        'avg_row_nnz':   '%.1f' % row_nnz.mean(),
        'max_row_nnz':   int(row_nnz.max()),
        'build_time':    '%.2f' % build_time,
        'solve_time':    '%.2f' % res['solve_time'],
        'status':        res['status'],
        'objval':        res['objval'],
        'lp_bound':      lp_bound,
        'alpha':         '' if r['alpha'] is None else r['alpha'],
        'rel_gap':       rel_gap,
        'bar_iters':     res['bar_iters'],
        'simplex_iters': res['simplex_iters'],
        'threads':       args.threads,
    })
    print("  > %s %-9s rows=%-9d nnz=%.2e build=%.2fs solve=%.2fs bound=%s"
          % (label, res['status'], model.num_rows, model.A.nnz,
             build_time, res['solve_time'], lp_bound), flush=True)
    del model

print("\n  Done: %s" % csv_path)
