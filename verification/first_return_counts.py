"""Piecewise-constant Sturm comparison for the fixed-axis log-time problem.
The enclosure uses Dirichlet/Neumann bracketing and endpoint extrema on cells.
The arithmetic is floating point, not interval certified.
"""
from pathlib import Path
import math
import numpy as np
from numba import njit

HERE = Path(__file__).resolve().parent
R = .30

@njit
def count(cells, dx_over_h, neumann):
    u, v = (1., 0.) if neumann else (0., 1.)
    theta = math.pi / 2 if neumann else 0.
    for c in cells:
        if abs(c) < 1e-14:
            un, vn = u + dx_over_h*v, v
        elif c > 0:
            k = math.sqrt(c)
            C, S = math.cos(k*dx_over_h), math.sin(k*dx_over_h)/k
            un, vn = C*u + S*v, -c*S*u + C*v
        else:
            k = math.sqrt(-c)
            C, S = math.cosh(k*dx_over_h), math.sinh(k*dx_over_h)/k
            un, vn = C*u + S*v, -c*S*u + C*v
        theta += math.atan2(v*un-u*vn, u*un+v*vn)
        norm = math.hypot(un, vn)
        u, v = un/norm, vn/norm
    # Strict index; no sampled endpoint is assumed to be exactly resonant.
    return max(0, int(math.ceil((theta-(math.pi/2 if neumann else 0.))/math.pi))-(0 if neumann else 1))

def bracket(p, dx_over_h=.1, extent=3.):
    h = np.sqrt(p)
    n = 2*int(np.ceil(extent/(dx_over_h*h)))
    x = np.linspace(-extent, extent, n+1)
    s = h*x
    # expm1(s)-s is accurate here; a Taylor series prevents cancellation at small s.
    a = s*s*(.5+s*(1/6+s*(1/24+s*(1/120+s*(1/720+s/5040)))))
    a = np.where(np.abs(s)<1e-2, a, np.expm1(s)-s)
    F = np.exp(-2*a/p)
    assert R*F[0] < .25 and R*F[-1] < .25
    c = R*F-.25
    # F is increasing up to x=0, then decreasing; the grid contains zero.
    lower = np.minimum(c[:-1],c[1:]); upper = np.maximum(c[:-1],c[1:])
    return count(lower, 2*extent/n/h, False), count(upper, 2*extent/n/h, True)

def main():
    ps=np.unique(np.r_[np.geomspace(1e-8,1e-2,181),1/6400,1/1600,1e-4,1e-3,.009,.0095,.0096,.0097])
    rows=[]
    for p in ps:
        lo,hi=bracket(p)
        if lo!=hi:
            lo2,hi2=bracket(p,.025)
            lo,hi=max(lo,lo2),min(hi,hi2)
        if lo!=hi:
            lo2,hi2=bracket(p,.00625,extent=4.)
            lo,hi=max(lo,lo2),min(hi,hi2)
        assert hi>=lo
        rows.append((p,lo,hi))
    np.savetxt(HERE/'first-return-counts.csv',rows,delimiter=',',header='p,lower_computed,upper_computed',comments='',fmt=['%.12g','%d','%d'])
    for p in (1e-2,.0097,.0096,.0095,1e-3,1/1600,1/6400,1e-8):
        j=min(range(len(rows)),key=lambda j: abs(rows[j][0]-p)); print(f'p={p:.10g}: {rows[j][1:]}')
    print(f'{sum(lo==hi for _,lo,hi in rows)}/{len(rows)} sampled counts agree.')

if __name__=='__main__': main()
