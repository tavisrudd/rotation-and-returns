"""Exact symbolic checks of the closed forms in the paper. The proofs in the text do not need them."""
import sympy as sp

s, k, b, g, X, xi, y = sp.symbols('s kappa beta g X xi y', positive=True)
R = sp.Rational
zero = lambda e: sp.simplify(sp.expand(e)) == 0


def check(name, ok):
    assert ok, name
    print('ok  ', name)


# The speed limit and its rank-one case, with Q' / |q'/q| in the moving frame.
J, D = sp.Matrix([[0, -1], [1, 0]]), sp.diag(1, k)
top = sp.sqrt(k)/(1-k)
Q = -D+top*(J*D-D*J)
v = sp.Matrix([1, -sp.sqrt(k)])
check('rank-one loss of stiffness at the speed limit', all(zero(e) for e in Q+v*v.T))

# The bands: characteristic polynomial of the symbol.
a0, b0 = (1+k)/2, (1-k)/2
symbol = (sp.I*xi*sp.eye(2)+b*J).H*(sp.I*xi*sp.eye(2)+b*J)+sp.eye(2)/4-g*D
center = xi**2+b**2+R(1, 4)-a0*g
check('energy bands', zero(symbol.trace()-2*center) and zero(symbol.det()-(center**2-b0**2*g**2-4*b**2*xi**2)))

# The threshold: value of the lower band at its split minimum, and the critical speed.
xmin = b**2-b0**2*g**2/(4*b**2)
check('split minimum', zero(4*b**4-(b0**2*g**2+4*b**2*xmin))
      and zero(xmin+b**2+R(1, 4)-a0*g-2*b**2-(R(1, 4)-a0*g-b0**2*g**2/(4*b**2))))
bc2 = (1-k)/(4*(3+k))
check('critical speed', zero(2*bc2-b0*(R(1, 4)+bc2)))

# The ceiling.
B = 2*s/(1-s**2)
G = 4*s/(1+s)**4
check('closed form at the speed limit', zero((R(1, 4)-a0*g-b0**2*g**2/(4*b**2)).subs({k: s**2, b: B}).subs(g, G)))
check('derivative of the closed form', zero(sp.diff(G, s)-4*(1-3*s)/(1+s)**5))
check('27/64 at ratio 1/9, speed 3/4', G.subs(s, R(1, 3)) == R(27, 64) and B.subs(s, R(1, 3)) == R(3, 4))
check('other branch below 1/3', zero(R(1, 3)-R(1, 4)-bc2-k/(3*(3+k))))
check('55/64 of the possible gain', (R(27, 64)-R(1, 4))/(R(9, 20)-R(1, 4)) == R(55, 64))

# The reversal at 9:1.
P = sp.expand((X+R(13, 16)-R(5, 9)*g)**2-R(16, 81)*g**2-R(9, 4)*X)
c = (g-R(13, 16))*(g-R(117, 16))/9
check('product of the bands', zero(P-(X**2-(R(5, 8)+R(10, 9)*g)*X+c)))
check('crossing polynomial', zero(648*(4*c-(R(7, 8)+g/9)**2)-(280*g**2-2466*g+1215)))
check('crossing point', zero((280*g**2-2466*g+1215).subs(g, (1233-sp.sqrt(1180089))/280)))
check('upper range', zero(P.subs(X, g-R(1, 4))-(R(225, 256)-R(7, 4)*g)))

# The beam: difference of the energy and the square is a total derivative.
u, w = sp.Function('u')(y), sp.Function('v')(y)
gc = R(1, 4)+bc2
bc = sp.sqrt(bc2)
energy = (u.diff(y)-bc*w)**2+(w.diff(y)+bc*u)**2+(u**2+w**2)/4-gc*(u**2+k*w**2)
square = (u.diff(y)-2*bc*w)**2+w.diff(y)**2
check('exact square at the critical speed', zero(energy-square-sp.diff(2*bc*u*w, y)))
check('admissible critical speed', zero((4*k/(1-k)**2-bc2)*4*(3+k)*(1-k)**2-(16*k*(3+k)-(1-k)**3)))

# The logarithmic term: square of the averaged generator, as a real 4x4 matrix.
c1, b1 = sp.symbols('c1 b1', real=True)
S = sp.Matrix([[0, 1], [1, 0]])
O, I = sp.zeros(2), sp.eye(2)
L = sp.Matrix(sp.BlockMatrix([[O, c1*I-b1*S], [-c1*I-b1*S, O]]))
check('averaged generator', L.trace() == 0 and all(zero(e) for e in L*L-(b1**2-c1**2)*sp.eye(4)))
print('PASS exact identities')
