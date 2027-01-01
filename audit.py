# Independent covariance propagation. No quadrature or matrix exponential.
import numpy as np
from scipy.integrate import solve_ivp
p=2*np.pi
def movie(w,u):
    h=u*(9+w*w)/(6*w)
    r=np.sqrt(h*h-1)
    t=(9+w*w)/np.sqrt(abs(9-w*w+np.array([1,-1])*6*w*r))
    A=p*np.array([[-3+w*r,-w*h*t[0]/t[1]],[w*h*t[1]/t[0],-3-w*r]])
    D=p*np.diag((3+np.array([-1,1])*w*r)*t*t)
    C=np.linalg.solve(np.kron(A,np.eye(2))+np.kron(np.eye(2),A),-2*D.flatten()).reshape(2,2)
    # State = X, integral in frame 0, 1, 2.
    S=np.zeros((8,8))
    S[:2,:2]=C
    Q=np.zeros_like(S)
    Q[:2,:2]=2*D
    for k in (2,4,6):
        B=np.zeros_like(S)
        B[:2,:2]=A
        B[k:k+2,:2]=np.eye(2)
        def rhs(t,x):
            y=B@x.reshape(8,8)
            return (y+y.T+Q).flatten()
        sol=solve_ivp(rhs,(0,1),S.flatten(),method='DOP853',rtol=2e-13,atol=1e-15)
        assert sol.success
        S=sol.y[:,-1].reshape(8,8)
    S=S[2:,2:]
    noise=100*np.eye(2)-S[:2,:2]
    assert np.linalg.eigvalsh(noise).min()>0
    return S+np.kron(np.eye(3),noise)
for u in (12/13,1.2,1.6):
    err=np.max(abs(movie(1,u)-movie(2,u)))
    print(u,err)
    assert err<1e-9
