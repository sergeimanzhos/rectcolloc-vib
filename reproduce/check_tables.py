"""Compare every number of Tables 1-3 of the paper (reproduce/paper_values/*.csv) with the final data files. Reads files only; computes no spectra.
usage: python3 reproduce/check_tables.py [1 2 3]
Wavenumbers and errors agree if they are within 0.1 cm-1, which is below the accuracy of the method (a fraction of 1 cm-1 to about 1 cm-1);
intensities if they are within 2% or 0.1 km/mol. Differences beyond the printed rounding are listed. Exit code 1 if an entry does not agree.
A band is looked up by its printed wavenumber (nearest level); the harmonic-oscillator label of the level found is printed next to it."""
import csv, json, os, re, sys, numpy as np
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); P = lambda *a: os.path.join(R, *a); J = lambda *a: json.load(open(P(*a)))
want = sys.argv[1:] or ['1', '2', '3']; bad = tot = rnd = 0
def tol(s): return 0.5 * 10.0 ** (-len(s.split('.')[1]) if '.' in s else 0) * 1.0001 + 1e-9       # half a unit of the last printed digit
def cmp(name, s, x, note=''):
    global bad, tot, rnd
    d = abs(float(s) - x); tot += 1; same = d <= tol(s); rnd += same
    ok = same or d <= (max(0.1, 0.02 * abs(float(s))) if name.endswith(' A') else 0.1); bad += not ok
    if not same: print(f"   {'rounding' if ok else 'DIFFERS'} {name}: paper {s}, data {x:.4f} {note}")
def rows(t): return list(csv.DictReader(open(P('reproduce', 'paper_values', f'table{t}.csv'))))
MODES = {'cl2co': [3, 6, 2, 4, 5, 1], 'lico2': [1, 2, 3, 4, 5, 6]}
def qn(name, mol):
    v = dict.fromkeys(range(1, 7), 0)
    for a, b in re.findall(r'(\d*)nu(\d)', name): v[int(b)] += int(a or 1)
    return ''.join(str(v[k]) for k in MODES[mol])
if '1' in want:
    print('Table 1: cl2co/results/pes_maxres/<run>.json, reference cl2co/reference.txt'); ref = np.array(open(P('cl2co', 'reference.txt')).read().split(), float)
    for r in rows(1):
        rec = next(x for x in J('cl2co/results/pes_maxres', r['run_file'] + '.json')['recs'] if x['M'] == int(r['M'])); d = np.abs(np.array(rec['E'])[1:] - ref[1:100])
        v = dict(med_1_19=np.median(d[:19]), max_1_19=d[:19].max(), med_1_99=np.median(d), max_1_99=d.max())
        print(f"  {r['run_file']:12s} M={r['M']:>5s} " + ' '.join(f'{x:.3f}' for x in v.values()))
        for k, x in v.items(): cmp(f"{r['run_file']} M={r['M']} {k}", r[k], x)
def bands(t, cols, mol):
    for col, f in cols.items():
        L = J(f)['rows']; print(f'  {col}: {f}')
        for r in rows(t):
            key = 'state' if t == 2 else 'band'; s, a = r[col + '_E'], r[col + '_A']
            if not s: continue
            z = min(L, key=lambda x: abs(x['E'] - float(s))); lab = qn(r[key], mol); note = f"(level {z['label']}, w = {z['w']:.2f})" if 'w' in z else f"(level {z['label']})"
            if z['label'] != lab: print(f"   note {r[key]}: printed label {lab}, dominant label in the data file {z['label']}" + (f", weight {z['w']:.2f}" if 'w' in z else ''))
            cmp(f'{r[key]} E', s, z['E'], note); cmp(f'{r[key]} A', a, z['A'], note)
if '2' in want:
    print('Table 2 (Cl2CO; labels nu3 nu6 nu2 nu4 nu5 nu1)')
    bands(2, {'PES': 'cl2co/results/pes_maxres/ir_G_N5000_M5000_dipder_atz.json', 'colloc_aDZ': 'cl2co/results/ir_dftw_dft_adz_M5000_dipfit_adz_d4.json',
              'colloc_aTZ': 'cl2co/results/ir_dftw_dft_atz_M5000_dipfit_atz_d4.json', 'GVPT2_aDZ': 'cl2co/vpt2_adz.json', 'GVPT2_aTZ': 'cl2co/vpt2_atz.json'}, 'cl2co')
if '3' in want:
    print('Table 3 (LiCO2; labels nu1 ... nu6)')
    c = {}
    for b in ('aDZ', 'aTZ'):
        c['colloc_' + b] = f'lico2/results/ir_colloc_fmax_{b.lower()}_N14000.json'; c['GVPT2_' + b] = f'lico2/vpt2_{b.lower()}_hi.json'
        w = J(c['GVPT2_' + b])['omega']
        for r in rows(3):
            if r['harm_' + b]: cmp(f"{r['band']} harmonic {b}", r['harm_' + b], sum(int(n) * x for n, x in zip(qn(r['band'], 'lico2'), w)))
    bands(3, c, 'lico2')
print(f'{tot - bad} of {tot} values agree; {rnd} of {tot} to the last printed digit'); sys.exit(bad > 0)
