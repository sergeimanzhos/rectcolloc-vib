"""Cl2CO on the NN PES: production driver behind Table 1, Figures 2-4 and the PES column of Table 2.

usage: python3 run_pes.py N Vmax Ec M1,M2,... p widths|FILE.json Nval tag [save]
  N       number of Gaussians                      Vmax   potential cutoff of the collocation/validation points (cm-1)
  Ec      cutoff of the Gaussian centres (V'max)   M list collocation points; S and H are accumulated, one solution per M
  p       exponent of the gradient-row weight (1 - V/Vmax)^p; -1 = energy rows only
  widths  six comma-separated widths (nu3,nu6,nu2,nu4,nu5,nu1) or a JSON file with key "beta"
  save    also write the eigenvectors, vec_<tag>_M<M>.npz (not in the repository; needed by ir_pes.py)

Points (R6 sequence, r2.py): box = 1D cuts V(q_k) = 6500 cm-1 (box.npz) for every run;
collocation = first M members from index 1 with V <= Vmax; validation = first Nval from index 10,000,000 with V <= Vmax;
centres = first N from index 20,000,000 with V <= Ec.  100 eigenpairs, shift-invert at 2250 cm-1.
The reference levels are used only to report errors; nothing here selects a parameter.
Output: results/pes_maxres/<tag>.json (levels, validation residual of every level, errors, times); a finished run is skipped."""
import json, os, sys, time, numpy as np
from collo6 import Basis, accumulate, solve, residual, V, gradV, NQ, H2CM as H
from r2 import r2
HERE = os.path.dirname(os.path.abspath(__file__)); ref = np.array(open(os.path.join(HERE, 'reference.txt')).read().split(), float)
def box(E=6500/H):
    from scipy.optimize import brentq
    lo,hi=np.zeros(NQ),np.zeros(NQ)
    for k in range(NQ):
        for s in (-1,1):
            t=np.arange(0.05,25,0.05); v=V(np.outer(s*t,np.eye(NQ)[k]))-E; i=np.argmax(v>0)
            r=brentq(lambda tt: V(np.eye(NQ)[k][None]*s*tt)[0]-E,t[i-1],t[i]); (hi if s>0 else lo)[k]=s*r
    return lo,hi
if not os.path.exists('box.npz'):
    lo,hi=box(); np.savez('box.npz',lo=lo,hi=hi)
b=np.load('box.npz'); lo,hi=b['lo'],b['hi']
def points(start,n,vmax):
    """first n members of the R6 sequence from index start with V <= vmax (cm-1), with V and dV/dq (hartree); cached in pts_*.npz"""
    fn=f'pts_{start}_{vmax:.0f}_{n}.npz'
    if os.path.exists(fn): d=np.load(fn); return d['q'],d['V'],d['g']
    Q=[];Vs=[];i=start
    while sum(len(x) for x in Q)<n:
        q=lo+(hi-lo)*r2(np.arange(i,i+200000),NQ); i+=200000; v=V(q); w=v<=vmax/H
        assert v.min()>-1e-6, 'hole in PES'
        Q.append(q[w]); Vs.append(v[w])
    q=np.concatenate(Q)[:n]; v=np.concatenate(Vs)[:n]; g=gradV(q)
    np.savez(fn,q=q,V=v,g=g); return q,v,g
OUT = os.path.join(HERE, os.environ.get('OUTDIR', 'results/pes_maxres'))
SIGMA, NEV = 2250.0, 100
def widths(s): return [float(x) for x in (json.load(open(s))['beta'] if s.endswith('.json') else s.split(','))]
def run(N, vmax, ec, Ms, p, beta, nval, tag, save=False, quiet=False):
    fn = os.path.join(OUT, tag + '.json'); Ms = sorted(Ms)
    if os.path.exists(fn):
        d = json.load(open(fn))
        if [r['M'] for r in d['recs']] == Ms and np.allclose(d['beta'], beta, rtol=0, atol=1e-12): return d
    grad = p >= 0
    q, Vq, g = points(1, max(Ms), vmax); qv, Vv, _ = points(10_000_000, nval, vmax); cq, _, _ = points(20_000_000, N, ec)
    bas = Basis(cq, beta); lam = np.clip(1 - Vq * H / vmax, 0, 1) ** p if grad else None
    out = dict(tag=tag, N=N, vmax=vmax, ec=ec, p=p if grad else None, rows='energy + gradient' if grad else 'energy', beta=list(map(float, beta)),
               nval=nval, nev=NEV, sigma_cm=SIGMA, box_cm=6500, R6_start=dict(collocation=1, validation=10_000_000, centres=20_000_000), recs=[])
    S = Hm = None; done = 0; t0 = time.time()
    for M in Ms:
        S, Hm = accumulate(bas, q[done:M], Vq[done:M], g[done:M] if grad else None, lam=lam[done:M] if grad else 1.0, S=S, H=Hm); done = M
        E, C = solve(S, Hm, NEV, SIGMA / H); r = residual(bas, qv, Vv, E, C); Er = E.real * H
        d = np.abs(Er[1:] - Er[0] - ref[1:NEV])
        rec = dict(M=M, zpe=Er[0], E=(Er - Er[0]).tolist(), res=r.tolist(), res_med=float(np.median(r)), res_max=float(r.max()),
                   maxim=float(np.abs(E.imag).max() * H), zpe_err=Er[0] - ref[0], med19=float(np.median(d[:19])), max19=float(d[:19].max()),
                   med99=float(np.median(d)), max99=float(d.max()), t=time.time() - t0)
        out['recs'].append(rec)
        if save: np.savez(os.path.join(OUT, f'vec_{tag}_M{M}.npz'), E=E, C=C, centres=cq, beta=np.asarray(beta))
        if not quiet: print(f"{tag} M={M} ZPE {Er[0]:.3f} | err 1-19 {rec['med19']:.3f}/{rec['max19']:.3f} | 1-99 {rec['med99']:.3f}/{rec['max99']:.3f} | "
                            f"res med {rec['res_med']:.3f} max {rec['res_max']:.3f} | maxIm {rec['maxim']:.2f} | {rec['t']:.0f}s", flush=True)
    json.dump(out, open(fn + '.tmp', 'w')); os.replace(fn + '.tmp', fn); return out
if __name__ == '__main__':
    a = sys.argv; os.makedirs(OUT, exist_ok=True)
    run(int(a[1]), float(a[2]), float(a[3]), [int(x) for x in a[4].split(',')], float(a[5]), widths(a[6]), int(a[7]), a[8], save='save' in a[9:])
