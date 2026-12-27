import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh_tridiagonal
kappa=1/9
bc2=(1-kappa)/(4*(3+kappa)); rc=1/4+bc2

def quartic(eta, m=2):
    n=20000; width=10; dx=2*width/(n+1); k=-width+dx*np.arange(1,n+1)
    return eigh_tridiagonal(2*rc/dx**2+(k**4+eta*k*k)/(4*bc2),np.full(n-1,-rc/dx**2),select='i',select_range=(0,m-1))[0]

def scaled_thresholds(p, eta, m=2, n=9000):
    s=p**(1/6); b2=bc2-eta*s*s/(3+kappa); b=np.sqrt(b2); r0=.25+b2
    width=12; dx=2*width/(n+1); x=-width+dx*np.arange(1,n+1)
    v=p*x/s
    logF=-(2/p)*np.where(np.abs(v)<1e-3,v*v*(.5+v*(1/6+v*(1/24+v/120))),np.expm1(v)-v)
    F=np.exp(logF); V=-np.expm1(logF)/s**4
    M=sp.diags([np.full(n-1,dx/6),np.full(n,2*dx/3),np.full(n-1,dx/6)],[-1,0,1],format='csc')
    K=sp.diags([np.full(n-1,-1/dx),np.full(n,2/dx),np.full(n-1,-1/dx)],[-1,0,1],format='csc')
    D=sp.diags([np.full(n-1,.5),np.full(n-1,-.5)],[-1,1],shape=(n,n),format='csc')
    Q=sp.bmat([[K/s**2+sp.diags(dx*r0*V),-2*b*D/s**2],[-2*b*D.T/s**2,(4*b2/s**2+eta)*M+K+sp.diags(dx*r0*V*kappa*s**2)]],format='csc')
    B=sp.diags(dx*np.r_[F,F*kappa*s**2],format='csc')
    # use shift below spectrum, including when eta is negative
    shift=-10-max(0,-eta)**2/(16*b2)
    return np.sort(eigsh(Q,k=m,M=B,sigma=shift,which='LM',tol=1e-9,return_eigenvectors=False))

if __name__=='__main__':
    for eta in [-2,0,2]:
        print('eta',eta,'limit',quartic(eta),flush=True)
        for p in [1e-4,1e-6,1e-8]:
            print('p',p,'scaled',scaled_thresholds(p,eta),flush=True)
