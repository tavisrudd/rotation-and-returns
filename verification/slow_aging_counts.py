"""Finite-window ODE phase counts and an independent finite-difference inertia check."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import jn_zeros

KAPPA = 1/9
D = np.diag([1., KAPPA])
D4 = np.diag([1., KAPPA**.25])

def rotation(theta):
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s], [s, c]])

def orient(u, b):
    return b*u

def phase_count(lam, b, T, tol=2e-10):
    def rhs(t, state):
        Y, V = state.reshape(2, 2, 2)
        R = rotation(orient(t, b))
        P = lam**2*np.exp(-t)*(R@D@R.T)
        return np.stack([V, -P@Y]).ravel()
    grid = np.linspace(0, T, max(500, int(T*lam*8)+1))
    sol = solve_ivp(rhs, (0., T), np.stack([np.zeros((2,2)), np.eye(2)]).ravel(),
                    method='DOP853', t_eval=grid, rtol=tol, atol=tol/10)
    if not sol.success:
        raise RuntimeError(sol.message)
    phases, C = [], None
    for t, state in zip(sol.t, sol.y.T):
        Y, V = state.reshape(2,2,2)
        R = rotation(orient(t,b))
        S = np.sqrt(lam)*np.exp(-t/4)*(R@D4@R.T)
        Z = np.linalg.solve(S, V)+1j*S@Y
        phases.append(np.angle(np.linalg.det(Z)))
        if t == T:
            C = Z@np.linalg.inv(Z.conj())
    phi = np.unwrap(phases)[-1]
    residual = np.mod(np.angle(np.linalg.eigvals(C)), 2*np.pi).sum()
    count_float = (2*phi-residual)/(2*np.pi)
    count = int(round(count_float))
    assert abs(count_float-count) < 1e-6
    return count, phi, np.min(np.abs(np.linalg.eigvals(C)-1))

def fd_inertia(lam, b, T, points_per_wavelength):
    # Block LDL^T inertia of a Dirichlet central-difference stiffness matrix.
    n = int(np.ceil(T*lam*points_per_wavelength))+1
    dx = T/n
    Piv = None
    count = 0
    I = np.eye(2)
    for j in range(1,n):
        u = j*dx
        R = rotation(orient(u,b))
        P = (lam*dx)**2*np.exp(-u)*(R@D@R.T)
        Piv = 2*I-P if Piv is None else 2*I-P-np.linalg.inv(Piv)
        Piv = (Piv+Piv.T)/2
        count += np.count_nonzero(np.linalg.eigvalsh(Piv)<0)
    return int(count)

def integrated(lam):
    return 2*lam*(1+np.sqrt(KAPPA))/np.pi

def main():
    lams = np.array([3., 4.5, 6.25, 8., 9.25, 12.5, 16., 20., 32., 50., 80., 128.])
    speed = np.sqrt(KAPPA)/(1-KAPPA)
    records = []
    print('Lambda, orientation, T, N(T), integrated(0,T), phase error, phase bound, FD checks, endpoint distance')
    for lam in lams:
        T = 4*np.log(lam)+3
        tail_budget = lam**2*np.exp(-T)
        assert tail_budget < 1
        for label,b in [('fixed',0.),('max',speed)]:
            N,phi,dist = phase_count(lam,b,T)
            op = integrated(lam)*(1-np.exp(-T/2))
            phase_bound = KAPPA**(-1/8)*T/(2*np.pi)
            assert abs(phi/np.pi-op) <= phase_bound+1e-6
            assert abs(N-op) <= 2+phase_bound+1e-6
            n2,_,_ = phase_count(lam,b,T,tol=1e-12)
            assert n2==N
            if lam in (8.,32.,80.):
                fd = [fd_inertia(lam,b,T,k) for k in (12,24,48)]
                assert fd[-1]==N
            else:
                fd = []
            if b==0:
                roots=jn_zeros(0,int(2*lam/np.pi)+10)
                total=np.count_nonzero(roots<2*lam)+np.count_nonzero(roots<2*lam*np.sqrt(KAPPA))
                assert 0<=total-N<=2
            records.append((lam,label,N))
            print(f'{lam:5g}, {label:5s}, {T:.3f}, {N:3d}, {op:9.4f}, {phi/np.pi-op:+.5f}, {phase_bound:.4f}, {str(fd):15s}, {dist:.2e}')
    print('All phase checks passed. FD results are non-certified; counts are at T, not at infinity.')
if __name__=='__main__':
    main()
