"""Local count formula versus direct counts, kappa=1/9 (needs a C compiler).

Compares p**(-1/2) I_beta(r) with inertia counts for fixed axes and for the
admissible schedule theta' = B min(1, exp(p(y-y_p))). Floating point only.
"""
from pathlib import Path
import subprocess, tempfile
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
kappa, B = 1/9, 3/4
_exe = None

def direct(p, r, turning, h=.02):
    global _exe
    if _exe is None:
        _exe = str(Path(tempfile.mkdtemp())/'local_counts')
        subprocess.check_call(['cc','-O3',str(HERE/'local_counts.c'),'-o',_exe,'-lm'])
    return int(subprocess.check_output([_exe,str(p),str(r),str(int(turning)),str(h)]))

def nu(g, beta):
    a0, b0 = (1+kappa)/2, (1-kappa)/2
    c = beta**2+.25-a0*g
    P, C = 2*c-4*beta**2, c*c-(b0*g)**2
    D = P*P-4*C
    if D <= 0: return 0.
    lo, hi = (-P-D**.5)/2, (-P+D**.5)/2
    if hi <= 0: return 0.
    q = max(lo,0)**.5
    return (hi**.5+(q if c < 0 else -q))/np.pi

def integral(r, beta):
    if r <= .25: return 0.
    breaks = (.25,2.25) if beta == 0 else (27/64,13/16,117/16)
    e = sorted({0., np.log(4*r)**.5, *(np.log(r/g)**.5 for g in breaks if r > g)})
    return 2*sum(quad(lambda x: nu(r*np.exp(-x*x),beta),a,b,limit=200)[0] for a,b in zip(e,e[1:]))

if __name__ == '__main__':
    print('density crossover:', brentq(lambda g: nu(g,B)-nu(g,0),.45,1), 'exact', (1233-1180089**.5)/280)
    d = lambda r: integral(r,B)-integral(r,0)
    print('integrated crossovers:', brentq(d,.5,1), brentq(d,4,8))
    for p in (1e-2,1e-3,1e-4,1e-5):
        for r in (.3,.6,2,20):
            for beta in (0,B):
                a, b = direct(p,r,beta>0), direct(p,r,beta>0,.01)
                print(f'p={p:g} r={r:g} beta={beta:g}: counts {a}, {b}; formula {integral(r,beta)/p**.5:.2f}')
