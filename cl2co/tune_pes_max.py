"""Gaussian widths for Cl2CO on the NN PES by the maximum validation residual. Deterministic search.
Objective: J = maximum over the 100 levels of the unweighted validation residual r_i = ||(H - E_i) psi_i|| / ||psi_i|| (energy rows, cm-1).
Fixed: N = 5000, M = 15000, energy rows only, Vmax = 5000, Ec = 1150 cm-1, 2000 validation points (R6 index from 10,000,000).
Stage 1: common width beta0 in {0.80, 0.85, 0.90, 0.95, 1.00}; extended by 0.05 if the minimum is at an end.
Stage 2: coordinate descent over nu3, nu6, nu2, nu4, nu5, nu1: x 0.95 / x 1.05, the better one accepted if J decreases; sweeps until a sweep
         accepts nothing (at most 5).   Stage 3: the same with x 0.99 / x 1.01 (at most 20 sweeps).
Reference levels are not used. Each trial is one run_pes.py run in its own process (1 thread); two trials run at a time.
Trials are cached in results/pes_maxres/tune/, so the script can be restarted; the log is rewritten from the cache on a restart.
usage: python3 tune_pes_max.py     output: results/pes_maxres/tune_pes_max.log, best_widths_pes_max.json"""
import json, os, subprocess, sys, numpy as np
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'results/pes_maxres'); TR = os.path.join(OUT, 'tune'); os.makedirs(TR, exist_ok=True)
LOG = open(os.path.join(OUT, 'tune_pes_max.log'), 'w'); ntrial = 0
def log(s): print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
def trial(beta):
    tag = 'tune_' + '-'.join(f'{b:.6f}' for b in beta); fn = os.path.join(TR, tag + '.json')
    if not os.path.exists(fn):
        env = dict(os.environ, OUTDIR='results/pes_maxres/tune', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_MAX_THREADS='1')
        subprocess.run([sys.executable, 'run_pes.py', '5000', '5000', '1150', '15000', '-1', ','.join(repr(float(b)) for b in beta), '2000', tag],
                       cwd=HERE, env=env, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return json.load(open(fn))['recs'][-1]
def Jmany(betas):
    global ntrial
    with ThreadPoolExecutor(2) as ex: rs = list(ex.map(trial, betas))
    for b, r in zip(betas, rs):
        ntrial += 1; log(f"beta={[round(x, 6) for x in b]} J={r['res_max']:.4f} | res med {r['res_med']:.3f} | maxIm {r['maxim']:.2f} | "
                         f"(not used: errors vs reference, levels 1-99 med/max {r['med99']:.3f}/{r['max99']:.3f})")
    return [r['res_max'] for r in rs]
grid = [0.80, 0.85, 0.90, 0.95, 1.00]; Js = dict(zip(grid, Jmany([[b] * 6 for b in grid])))
while True:
    b = min(Js, key=Js.get)
    if b == min(Js): nb = round(b - 0.05, 2)
    elif b == max(Js): nb = round(b + 0.05, 2)
    else: break
    Js[nb] = Jmany([[nb] * 6])[0]
    if Js[nb] >= Js[b]: break
b0 = min(Js, key=Js.get); Jc = Js[b0]; alpha = [1.0] * 6
log(f'stage 1: J(beta0) = { {k: round(v, 4) for k, v in sorted(Js.items())} } -> beta0 = {b0}')
def descend(alpha, Jc, step, maxsw, name):
    for sweep in range(1, maxsw + 1):
        changed = False
        for k in range(6):
            A2 = []
            for f in (1 - step, 1 + step):
                a = list(alpha); a[k] *= f; A2.append((a, f))
            js = Jmany([[b0 * x for x in a] for a, f in A2]); jt, a, f = min([(j, a, f) for j, (a, f) in zip(js, A2)], key=lambda t: t[0])
            if jt < Jc: alpha, Jc, changed = a, jt, True; log(f'  {name} sweep {sweep}: accepted alpha[{k + 1}] x{f} -> {a[k]:.6f}, J = {Jc:.4f}')
            else: log(f'  {name} sweep {sweep}: alpha[{k + 1}] unchanged (J = {js[0]:.4f}, {js[1]:.4f}; current {Jc:.4f})')
        if not changed: break
    return alpha, Jc, sweep
alpha, Jc, s2 = descend(alpha, Jc, 0.05, 5, 'stage 2 (5%)'); log(f'stage 2 result after {s2} sweeps: beta = {[round(b0 * x, 6) for x in alpha]}, J = {Jc:.4f}')
alpha, Jc, s3 = descend(alpha, Jc, 0.01, 20, 'stage 3 (1%)'); beta = [b0 * x for x in alpha]
json.dump(dict(beta0=b0, alpha=alpha, beta=beta, J=Jc, sweeps=s3), open(os.path.join(OUT, 'best_widths_pes_max.json'), 'w'))
log(f'=== result after {s3} 1% sweeps, {ntrial} trials: beta = {[round(x, 6) for x in beta]}, J = {Jc:.4f}')
