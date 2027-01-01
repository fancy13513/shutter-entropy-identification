import numpy as np
from scipy.linalg import expm
from numpy.polynomial.legendre import leggauss
from fractions import Fraction as Q
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from numpy.linalg import inv,norm
p=2*np.pi
J=np.array([[0.,-1],[1,0]])
I=np.eye(2)
def pair(w,u):
    h=u*(9+w*w)/(6*w)
    s=np.sqrt(max(0,h*h-1))
    d=np.array([9-w*w+6*w*s,9-w*w-6*w*s])/(9+w*w)
    T=np.diag(np.sqrt((9+w*w)/abs(d)))
    return T@(p*(-3*I+w*(h*J+np.diag([s,-s]))))@inv(T),T@T.T
def rate(A,C):
    D=-(A@C+C@A.T)/2
    assert np.linalg.eigvalsh(D).min()>0
    V=A+D@inv(C)
    return np.trace(V.T@inv(D)@V@C)/p
def integrate(A,C,n=64):
    t,b=leggauss(n)
    t=(t+1)/2
    b=b/2
    L=sum(v*expm(x*A) for x,v in zip(t,b))
    R=sum(2*(1-x)*v*expm(x*A) for x,v in zip(t,b))
    P=sum(v*expm((1-x)*A) for x,v in zip(t,b))
    return L@P@C,R@P@C,R@expm(A)@P@C
def solve(K,H,G):
    E=np.eye(len(K))
    F=G@inv(H)
    B=inv(H@inv(K)/2+inv(F-E))
    return B,B@B@inv(F-E)@inv(F-E)@K
u=Q(12,13)
for w in (1,2):
    h=u*(9+w*w)/(6*w)
    z=h*h-1
    assert z>=0 and 9>w*w*z
    assert ((9-w*w)**2-36*w*w*z)/(9+w*w)**2==1-u*u
    print(w,h,z,6*w*w*h*h/(9-w*w*z))
models=[pair(w,float(u)) for w in (1,2)]
models.extend([(np.array([[-1.,1,0],[0,-1,1],[0,0,-1]]),np.eye(3)),(-I,I),(-I+8*p*J,I)])
for i,(A,C) in enumerate(models):
    K,H,G=integrate(A,C)
    B,S=solve(K,H,G)
    e=max(norm(B-A)/norm(A),norm(S-C)/norm(C))
    print(i,rate(A,C),format(e,'.3g'))
    assert e<1e-5
    if i<2:
        assert norm(K-(1-np.exp(-3*p))**2*(I+2.4*J)/p**2)<1e-12
        assert abs(rate(A,C)-[80/43,8/3][i])<1e-11
x=np.linspace(1.02,6/np.sqrt(13)-.0001,300)
for w in (1,2):
    y=[rate(*pair(w,v)) for v in x]
    plt.semilogy(x,y,label=f'w = {w}')
    if w==1: first=y
np.savetxt('scan.csv',np.c_[x,first,y],delimiter=',',header='u,rate1_over_2pi,rate2_over_2pi')
plt.legend()
plt.xlabel('Common skew coefficient u')
plt.ylabel('Entropy per frame / (2 pi)')
plt.tight_layout()
plt.savefig('gap.png',dpi=150)
