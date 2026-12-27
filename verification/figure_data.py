"""Write figures/data/*.dat, the numbers behind every computed curve and marker.

  figure_data.py            write the files
  figure_data.py --check    compare with the tracked files, up to rounding

The figures read these files directly. Floating point only. It reads the tracked outputs
slow-aging-counts.txt and first-return-counts.csv, and compiles local_counts.c.
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from local_counts import direct, integral  # noqa: E402
from quartic_limit import quartic, scaled_thresholds  # noqa: E402

OUT = HERE.parent / 'figures/data'
KAPPA, B, G = 1/9, 3/4, 27/64
BC2 = (1-KAPPA)/(4*(3+KAPPA))
FILES = {}


def table(name, header, *columns):
    rows = [' '.join(f'{x:.6g}' for x in row) for row in zip(*columns, strict=True)]
    FILES[name + '.dat'] = '\n'.join([header, *rows]) + '\n'


def threshold(beta, k=KAPPA):
    """G(beta), equation (2.8)."""
    v = np.asarray(beta, float)**2
    a = (1+k)/2
    c = (1-k)**2/(16*np.maximum(v, 1e-100))
    return np.where(v <= (1-k)/(4*(3+k)), .25+v, .5/(a+np.sqrt(a*a+c)))


def launches(beta, ys, g=.42):
    """psi = x/sqrt(t) at y = log t for x(1)=0, x'(1)=I and turning speed beta."""
    I, J, D = np.eye(2), np.array([[0., -1], [1, 0]]), np.diag([1, KAPPA])
    A = np.block([[np.zeros((2, 2)), I], [(beta**2+.25)*I-g*D, -2*beta*J]])
    step, S, out = expm(A*(ys[1]-ys[0])), np.vstack([np.zeros((2, 2)), I]), []
    for y in ys:
        c, s = np.cos(beta*y), np.sin(beta*y)
        out.append(np.array([[c, -s], [s, c]])@S[:2])
        S = step@S
    return np.array(out)


def motion():
    first = np.pi/np.sqrt(.17)
    ys = np.linspace(0, first, 401)
    fixed, turning = (np.exp(ys/2)[:, None]*launches(b, ys)[:, :, 0] for b in (0, B))
    table('motion-push', 'y fixed turning', ys, np.abs(fixed[:, 0]).round(6), np.hypot(*turning.T))
    ys = np.linspace(0, 25, 1001)
    near = [np.linalg.svd(launches(b, ys), compute_uv=False)[:, 1] for b in (0, B)]
    table('motion-nearest', 'y fixed turning', ys, *near)


def ceiling():
    b = np.linspace(0, B, 151)
    table('ceiling-speed', 'beta G', b, threshold(b))
    s = np.linspace(.001, .999, 334)
    k = s*s
    best = 2*s/(1-k)
    table('ceiling-ratio', 's G', s, np.where(best**2 < (1-k)/(4*(3+k)), .25+best**2, 4*s/(1+s)**4))


def regimes():
    rows = [r.split(',') for r in (HERE/'slow-aging-counts.txt').read_text().splitlines()[1:] if r.count(',') > 5]
    get = lambda kind: [(float(r[0]), int(r[3])) for r in rows if r[1].strip() == kind]
    fixed, turning = get('fixed'), get('max')
    table('regimes-strong', 'Lambda fixed turning', *zip(*fixed), [n for _, n in turning])
    with open(HERE/'first-return-counts.csv') as f:
        data = [(float(r['p']), int(r['lower_computed']), int(r['upper_computed'])) for r in csv.DictReader(f)]
    assert all(lo == hi for _, lo, hi in data)
    # The count axis is linear up to one and logarithmic above; `height` is the position on it.
    height = lambda n: n if n < 1 else 1+np.log10(n)
    table('regimes-first', 'p N height', *zip(*[(p, n, height(n)) for p, n, _ in data]))
    p = np.geomspace(1e-8, 1/6400, 61)
    bound = 1/(40*np.sqrt(p))-1
    table('regimes-bound', 'p N height', p, bound, [height(max(n, 1)) for n in bound])


def reversal():
    r = np.unique(np.r_[np.geomspace(.22, 30, 240), .25, G])
    i0, i1 = (np.array([integral(x, b) for x in r]) for b in (0, B))
    table('reversal-formula', 'r fixed turning difference', r, i0, i1, i1-i0)
    pt = np.array([.3, .36, .42, .5, .6, .85, 1.1, 1.5, 2, 3, 4.5, 6.6, 10, 16, 25])
    n0, n1 = (np.array([direct(1e-5, x, m) for x in pt]) for m in (0, 1))
    q = 1e-5**.5
    table('reversal-counts', 'r fixed turning difference', pt, n0*q, n1*q, (n1-n0)*q)


def beam():
    x, k = np.linspace(0, 1, 201), 4.730040744862704
    c = (np.cosh(k)-np.cos(k))/(np.sinh(k)-np.sin(k))
    f = np.cosh(k*x)-np.cos(k*x)-c*(np.sinh(k*x)-np.sin(k*x))
    df = np.sinh(k*x)+np.sin(k*x)-c*(np.cosh(k*x)-np.cos(k*x))
    table('beam-mode', 's f df', x, (f/f.max()).round(9), (.6*df/np.abs(df).max()).round(9))
    d = np.geomspace(1e-8, 1e-2, 121)

    def density(beta):
        g, v, a, b = threshold(beta)+d, beta**2, (1+KAPPA)/2, (1-KAPPA)/2
        mid = 2*v-(v+.25-a*g)
        root = np.sqrt(np.maximum(0, mid**2-(v+.25-a*g)**2+(b*g)**2))
        return (np.sqrt(np.maximum(mid+root, 0))-np.sqrt(np.maximum(mid-root, 0)))/np.pi
    table('beam-onset', 'excess fixed optimal limit', d, density(0), density(B), (4*BC2*d)**.25/np.pi)
    table('beam-critical', 'excess critical', d[::8], density(BC2**.5)[::8])


def cone():
    """Orthographic view of the cone of 2x2 matrices, from 17 degrees above the horizontal."""
    e, turn = np.radians(17), np.radians(-90+8)
    right = np.array([-np.sin(turn), np.cos(turn), 0])
    up = np.array([-np.sin(e)*np.cos(turn), -np.sin(e)*np.sin(turn), np.cos(e)])
    view = lambda x, y, z: (right[0]*x+right[1]*y, up[0]*x+up[1]*y+up[2]*z)
    T = np.exp(-np.linspace(0, 7, 401))
    p = -2.0-.75*np.log(T)
    table('cone-turning', '# x y', *view(.8*T*np.cos(p), .8*T*np.sin(p), T))
    t = np.array([1., 0])
    table('cone-fixed', '# x y', *view(.8*t*np.cos(-2.), .8*t*np.sin(-2.), t))
    a = np.linspace(0, 2*np.pi, 121)
    x, y = view(1.06*np.cos(a), 1.06*np.sin(a), 1.06+0*a)
    table('cone-rim', '# x y', x, y)
    # The two edges of the silhouette touch the rim where it is seen from the tip at the widest angle.
    i, j = np.argmin(np.arctan2(y, x)), np.argmax(np.arctan2(y, x))
    table('cone-edges', '# x y', [x[i], 0, x[j]], [y[i], 0, y[j]])


def crossover():
    xi = np.linspace(-1.5, 1.5, 121)
    table('crossover-potential', 'xi minus zero plus', xi, *((xi**4+eta*xi**2)/(4*BC2) for eta in (-2, 0, 2)))
    ps, limit = [1e-4, 1e-6, 1e-8], quartic(0)
    v = np.array([scaled_thresholds(p, 0) for p in ps])
    table('crossover-shifts', 'p first second', ps, v[:, 0]/limit[0], v[:, 1]/limit[1])


def clock():
    """One finite piece of the random clock of the companion note, for constant stiffness 1."""
    cuts, U, rows = [.25, .8, 1.17, 1.53], 1., []
    for a, b in zip(cuts, cuts[1:]):
        for t in np.linspace(a, b, 31):
            rows.append((t, U, U*(1-(t*t-a*a)/2)))
        U = rows[-1][2]
    table('clock', 't U W', *zip(*rows))


for draw in (motion, ceiling, regimes, reversal, beam, cone, crossover, clock):
    draw()
if '--check' in sys.argv:
    for name, text in FILES.items():
        new, old = ([[float(x) for x in line.split()] for line in s.splitlines()[1:]]
                    for s in (text, (OUT/name).read_text()))
        assert np.allclose(new, old, rtol=2e-5, atol=2e-5), name
    assert set(FILES) == {p.name for p in OUT.glob('*.dat')}
    print('PASS figure data')
else:
    OUT.mkdir(parents=True, exist_ok=True)
    for name, text in FILES.items():
        (OUT/name).write_text(text)
    print('wrote', len(FILES), 'files')
