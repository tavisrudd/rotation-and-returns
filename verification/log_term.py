"""Numerical diagnostic for the chirped small-angle example, p=1.
Integrates the two-channel interaction-picture phase in optical time z.
The phase, rather than its rounded crossing count, resolves the small log term.
"""
import numpy as np
from numba import njit

s = 1/3
B = 2*s/(1-s*s)
A = 3*B/(4*(1+s))
b = A*(1-s*s)/(4*np.sqrt(s))
c = b/2
z0 = 20.

@njit
def rhs(z, a):
    theta = A/z*np.cos((1+s)*z+2*c*np.log(z))
    st, ct = np.sin(theta), np.cos(theta)
    W00 = -(1-s*s)*st*st+1/(4*z*z)
    W11 = ((1-s*s)*st*st+1/(4*z*z))/s
    W01 = (1-s*s)*st*ct/np.sqrt(s)
    e0, e1 = np.exp(1j*z), np.exp(1j*s*z)
    out = np.empty_like(a)
    for j in range(2):
        v0=e0*a[0,j]-np.conj(e0*a[0,j])
        v1=e1*a[1,j]-np.conj(e1*a[1,j])
        out[0,j]=.5j*np.conj(e0)*(W00*v0+W01*v1)
        out[1,j]=.5j*np.conj(e1)*(W01*v0+W11*v1)
    return out

@njit
def det(a):
    return a[0,0]*a[1,1]-a[0,1]*a[1,0]

@njit
def integrate(a0, targets, step):
    a=a0.copy()
    z=z0
    phase=0.
    dprev=det(a)
    out=np.empty(len(targets))
    n=0
    for i in range(len(targets)):
        target=targets[i]
        while z<target:
            h=min(step,target-z)
            k1=rhs(z,a)
            k2=rhs(z+h/2,a+h*k1/2)
            k3=rhs(z+h/2,a+h*k2/2)
            k4=rhs(z+h,a+h*k3)
            a=a+h*(k1+2*k2+2*k3+k4)/6
            z+=h
            n+=1
            d=det(a)
            phase+=np.angle(d*np.conj(dprev))
            dprev=d
            if n%1000==0:
                # Real Gram-Schmidt: changes det(a) by a positive real factor.
                a[:,0]/=np.sqrt(np.sum(np.abs(a[:,0])**2))
                a[:,1]-=np.real(np.vdot(a[:,0],a[:,1]))*a[:,0]
                a[:,1]/=np.sqrt(np.sum(np.abs(a[:,1])**2))
                dprev=det(a)
        out[i]=phase
    return out

if __name__=='__main__':
    targets=np.array([20.,100.,1000.,10000.,100000.])
    # Limiting hyperbolic expanding plane, in the interaction picture.
    S=np.array([[0.,1.],[1.,0.]])
    M=np.block([[np.zeros((2,2)),c*np.eye(2)-b*S],[-c*np.eye(2)-b*S,np.zeros((2,2))]])
    vals,vecs=np.linalg.eig(M)
    v=np.real(vecs[:,vals.real>0]); a0=(v[:2]+1j*v[2:])*np.exp(1j*c*np.log(z0))
    dirichlet=np.diag(np.exp(-1j*np.array([1.,s])*z0))
    phases=integrate(a0,targets,.15)
    phases2=integrate(a0,targets,.075)
    phases_d=integrate(dirichlet,targets,.15)
    print(f's={s:.8f}, A={A:.8f}, b={b:.8f}, c={c:.8f}, predicted slope={2*c:.8f} rad/log z')
    print('z, exp-plane phase residual, fine, Dirichlet, predicted log contribution')
    for z,ph,ph2,phd in zip(targets,phases,phases2,phases_d):
        print(f'{z:10.0f}, {ph:.8f}, {ph2:.8f}, {phd:.8f}, {2*c*np.log(z/z0):.8f}')
    print(f'last-decade slope, expanding plane: {(phases2[-1]-phases2[-2])/np.log(10):.8f}')
    print(f'last-decade slope, Dirichlet: {(phases_d[-1]-phases_d[-2])/np.log(10):.8f}')
