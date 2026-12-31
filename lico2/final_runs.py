"""Collocation runs behind Table 3 and Figure 6 (LiCO2) and the convergence ranges.
Ec = 1200, Vmax = 5000 cm-1, p = 0, widths (0.932065, 0.99, 1.0, 1.018814, 1.0, 1.0), 100 levels; for each basis set N = 10000 and 14000, each on two
independent point sets (cache_adz, cache_adz7; cache_atz, cache_atz7); then the intensities for the N = 14000 runs on the first set.
usage: THREADS=24 WORKERS=10 python3 final_runs.py       (threads and accumulation processes; defaults 2 and 1)
One step at a time; finished steps are skipped. Memory: about 3.5 GB (N = 10000) or 7-8 GB (N = 14000) for WORKERS=1."""
import os, json, time, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
BETA = '0.932065,0.99,1.0,1.018814,1.0,1.0'
WK = os.environ.get('WORKERS', '1'); TH = os.environ.get('THREADS', '2');
ENV = dict(os.environ, OMP_NUM_THREADS=TH, OPENBLAS_NUM_THREADS=TH, MKL_NUM_THREADS=TH)
STEPS = [  # ('run', tag, cache, N, Ms, nvalraw)  /  ('int', tag, cache)
    ('run', 'fmax_adz_N10000', 'cache_adz', 10000, '1000000', 3920),
    ('run', 'fmax_atz_N10000', 'cache_atz', 10000, '1000000', 0),
    ('run', 'fmax_adz7_N10000', 'cache_adz7', 10000, '1000000', 6900),
    ('run', 'fmax_atz7_N10000', 'cache_atz7', 10000, '16000', 1735),
    ('run', 'fmax_adz_N14000', 'cache_adz', 14000, '1000000', 3920),
    ('run', 'fmax_atz_N14000', 'cache_atz', 14000, '1000000', 0),
    ('int', 'fmax_adz_N14000', 'cache_adz'),
    ('int', 'fmax_atz_N14000', 'cache_atz'),
    ('run', 'fmax_adz7_N14000', 'cache_adz7', 14000, '1000000', 6900),
    ('run', 'fmax_atz7_N14000', 'cache_atz7', 14000, '16000', 1735)]
for st in STEPS:
    kind, tag, cache = st[:3]
    out = os.path.join(HERE, 'results', (tag if kind == 'run' else f'intens_{tag}') + '.json')
    if os.path.exists(out): continue
    print(time.strftime('%H:%M'), 'start', kind, tag, flush=True)
    if kind == 'run':
        N, Ms, nval = st[3], st[4], st[5]
        cmd = ['python3', 'run_rc.py', '--pes', 'dft', '--cache', f'data/{cache}', '--N', str(N), '--ec', '1200', '--beta', BETA, '--vmax', '5000',
               '--p', '0', '--Ms', Ms, '--nev', '100', '--workers', WK, '--threads', TH, '--vval', '5000', '--nvalraw', str(nval), '--batch', '1500', '--tag', tag]
        log = tag + '.out'
    else:
        M = json.load(open(os.path.join(HERE, 'results', tag + '.json')))['recs'][-1]['M']
        cmd = ['python3', 'intens.py', f'data/{cache}', f'results/vec_{tag}_M{M}.npz', tag, '5000']; log = f'intens_{tag}.out'
    with open(os.path.join(HERE, log), 'w') as f: subprocess.run(cmd, cwd=HERE, env=ENV, check=True, stdout=f, stderr=subprocess.STDOUT)
    if kind == 'run':
        r = json.load(open(out))['recs'][-1]
        print(time.strftime('%H:%M'), 'done', tag, 'M', r['M'], 'ZPE %.2f' % r['zpe'], 'res med %.1f max %.1f' % (r['res_med'], r['res_max']), 't %.0f' % r['t'], flush=True)
    else: print(time.strftime('%H:%M'), 'done intensities', tag, flush=True)
print('all done', flush=True)
