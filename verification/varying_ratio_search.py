"""Try to beat 27/64 with a time-varying stiffness ratio (numerical search only).

In y=log t put M=t^2 Q, with eigenvalues 1 and kappa(y), both periodic up to a rotation.
Weakening from node i to i+1 (step h, E=exp(2h)) means M_{i+1} <= E M_i. For a relative
turn d this is  sin(d)^2 <= (E-1)(E k_i-k_{i+1}) / (E (1-k_i)(1-k_{i+1})),  k_{i+1} <= E k_i.
The ratio may drop suddenly and may touch 1, where the axes can be exchanged freely.
The objective is the bottom of the Bloch spectrum of (-d^2/dy^2+1/4) relative to M.
A covariance-adapting evolution strategy searches period, ratios and turning fractions.
"""
import json, sys
from pathlib import Path
import numpy as np, scipy.linalg as la

def threshold(k, d, P, nq=11, refine=True):
    n=len(k); h=P/n; i=np.arange(n); j=(i+1)%n
    s=np.empty(2*n); s[0::2]=1; s[1::2]=k**-.5
    c,q=np.cos(d),np.sin(d); R=((c,-q),(q,c))
    def low(th):
        A=np.zeros((2*n,2*n),complex); A[np.arange(2*n),np.arange(2*n)]=2/h**2+.25
        ph=np.exp(1j*th/n)
        for a in (0,1):
            for b in (0,1):
                A[2*i+a,2*j+b]-=R[a][b]*ph/h**2; A[2*j+b,2*i+a]-=R[a][b]*ph.conj()/h**2
        return la.eigh(A*np.outer(s,s),eigvals_only=True,subset_by_index=[0,0],check_finite=False)[0]
    t=np.linspace(0,np.pi,nq); v=np.array([low(x) for x in t])
    if refine:
        m=int(v.argmin()); a,b=t[max(m-1,0)],t[min(m+1,nq-1)]
        for _ in range(14):
            x,y=a+.382*(b-a),a+.618*(b-a)
            fx,fy=low(x),low(y); v=np.append(v,[fx,fy])
            if fx<fy: b=y
            else: a=x
    return v.min()

def path(z, n):
    P=np.exp(np.clip(z[0],-1.5,2.7)); m=(len(z)-1)//2
    x=np.arange(n)/n*m; f=x.astype(int); w=x-f
    interp=lambda u: u[f]*(1-w)+u[(f+1)%m]*w
    k=np.minimum(np.exp(interp(z[1:m+1])),1-1e-6); k=np.maximum(k,1e-4)
    lk=np.log(k); h=P/n
    for _ in range(2):                      # enforce k_{i+1} <= exp(2h) k_i cyclically
        for a in range(n): lk[(a+1)%n]=min(lk[(a+1)%n],lk[a]+2*h)
    k=np.exp(lk); kn=np.roll(k,-1); E=np.exp(2*h)
    s2=(E-1)*np.maximum(E*k-kn,0)/(E*(1-k)*(1-kn))
    d=np.arcsin(np.sqrt(np.clip(s2,0,1)))/(1+np.exp(-interp(z[m+1:])))
    return k,d,P

def search(seed, n=24, m=8, gens=260):
    r=np.random.default_rng(seed); N=2*m+1; lam=18; mu=9
    x=np.r_[np.log(r.uniform(.5,9)),np.log(r.uniform(.03,.9))+r.normal(size=m)*r.uniform(.1,1.3),r.normal(1.5,1.2,size=m)]
    C=np.eye(N); sig=.5; w=np.log(mu+.5)-np.log(np.arange(1,mu+1)); w/=w.sum(); me=1/(w**2).sum()
    pc=ps=np.zeros(N); cs=(me+2)/(N+me+5); cc=4/(N+4); c1=2/((N+1.3)**2+me); cm=min(1-c1,2*(me-2+1/me)/((N+2)**2+me)); chi=N**.5*(1-1/(4*N))
    best=(-1,None)
    for g in range(gens):
        D,V=np.linalg.eigh(C); D=np.sqrt(np.maximum(D,1e-14)); Y=(r.normal(size=(lam,N))*D)@V.T; X=x+sig*Y
        f=np.array([threshold(*path(z,n),nq=9,refine=False) if g<gens//2 else threshold(*path(z,n),nq=7) for z in X]); o=f.argsort()[::-1]
        if g>=gens//2 and f[o[0]]>best[0]: best=(f[o[0]],X[o[0]].copy())
        y=w@Y[o[:mu]]; x=x+sig*y; ps=(1-cs)*ps+np.sqrt(cs*(2-cs)*me)*(V@((V.T@y)/D)); pc=(1-cc)*pc+np.sqrt(cc*(2-cc)*me)*y
        C=(1-c1-cm)*C+c1*np.outer(pc,pc)+cm*(Y[o[:mu]].T*w)@Y[o[:mu]]; sig*=np.exp(cs/2*(np.linalg.norm(ps)/chi-1)); sig=min(sig,1.5)
    return best

def uniform(n, P=2.):
    k=np.full(n,1/9); E=np.exp(2*P/n); d=np.arcsin(np.sqrt((E-1)**2*k/(E*(1-k)**2)))
    return threshold(k,d,P,nq=17)

def report(seed, z, note=''):
    fine=[threshold(*path(z,n),nq=17) for n in (96,192)]; k,d,P=path(z,96)
    print(f'seed {seed:2d}: refined n=96 {fine[0]:.6f}, n=192 {fine[1]:.6f}; P={P:.2f}, ratio {k.min():.3f}..{k.max():.3f}{note}',flush=True)
    return fine[1]

BEST=Path(__file__).resolve().parent/'varying-ratio-paths.json'
if __name__=='__main__':
    if sys.argv[1]=='check':                 # evaluate the stored best path of every run again
        paths=json.loads(BEST.read_text()); top=max(report(int(q),np.array(z)) for q,z in paths.items())
        print(f'largest value at n=192: {top:.6f}; 27/64 = {27/64}')
        print(f'uniform turning, ratio 1/9, P=2: n=96 {uniform(96):.6f}, n=192 {uniform(192):.6f}')
        assert top<27/64
    else:                                    # search with one seed and print its best path; slow
        seed=int(sys.argv[2]); f,z=search(seed); print(json.dumps({str(seed):[float(x) for x in z]}))
