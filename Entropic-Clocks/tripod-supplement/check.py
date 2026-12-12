"""Resonant tripod. Omega=1, initial state (|2>+i|3>)/sqrt(2)."""
import numpy as np
from scipy.integrate import solve_ivp, cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

T=7.
t=np.linspace(0,T,10001)
w=np.pi/T
s=np.sin(w*t)
c=np.cos(w*t)
def pulse(h,k):
    y=h*s**4
    dy=4*w*h*s**3*c
    ddy=4*w*w*h*(3*s**2*c**2-s**4)
    b=dy+k*y/2
    loss=k*cumulative_simpson(y*y,x=t,initial=0)
    d=np.sqrt(1-b*b-y*y-loss)
    u=(ddy+k*dy/2+y)/d
    angle=cumulative_simpson(u,x=t,initial=0)
    return angle,loss,d
def solve(k):
    h=brentq(lambda h:pulse(h,k)[0][-1]-np.pi/2,0,.58,xtol=1e-15)
    a,loss,d=pulse(h,k)
    print('kappa, h, quarter angle, min d:',k,h,a[-1],d.min())
    return CubicSpline(t,a),loss,d[-1]

def evolve(a,k,sign,scale=1.):
    # Fixed lab basis 1,2,3,e,s. Integrate both halves separately.
    psi=np.array([0,1,1j,0,0])/np.sqrt(2)
    rho=np.outer(psi,psi.conj())
    samples=[]
    for half in [0,1]:
        def rhs(time,vec):
            phi=scale*(a(time) if not half else a(T)+sign*a(time))
            H=np.zeros((5,5))
            H[3,:2]=H[:2,3]=[np.cos(phi),np.sin(phi)]
            r=vec.reshape(5,5)
            dr=-1j*(H@r-r@H)
            dr[3,:]-=k*r[3,:]/2
            dr[:,3]-=k*r[:,3]/2
            dr[4,4]+=k*r[3,3]
            return dr.ravel()
        sol=solve_ivp(rhs,[0,T],rho.ravel(),method='DOP853',rtol=2e-12,atol=2e-14,t_eval=t[::10])
        assert sol.success
        rows=sol.y.T.reshape(-1,5,5)
        assert np.max(abs(np.trace(rows,axis1=1,axis2=2)-1))<1e-10
        rho=rows[-1]
        samples.extend(rows[half:,4,4].real)
    return np.array(samples),-2*rho[1,2].imag

def holonomy(sign):
    # Discrete Kato transport via closest orthogonal link matrices
    def frame(phi):
        return np.array([[-np.sin(phi),0],[np.cos(phi),0],[0,1]])
    phi=np.r_[np.linspace(0,np.pi/2,81),np.pi/2+sign*np.linspace(0,np.pi/2,81)[1:]]
    U=np.eye(2)
    for x,y in zip(phi[:-1],phi[1:]):
        l,_,r=np.linalg.svd(frame(y).T@frame(x))
        U=l@r@U
    return frame(0).T@frame(phi[-1])@U

if __name__=='__main__':
    for sign in [-1,1]:
        U=holonomy(sign)
        print('sign, trace, det',sign,np.trace(U),np.linalg.det(U))
        assert np.allclose(U,np.diag([-sign,1]))
    for k in [1.,.3,0.]:
        a,loss,d=solve(k)
        back,yb=evolve(a,k,-1)
        through,yt=evolve(a,k,1)
        predicted=np.r_[loss[::10],loss[-1]+d*d*loss[10::10]]/2
        print('J(Total), max gap, prediction error, Y back/through:',back[-1],max(abs(back-through)),max(abs(back-predicted)),yb,yt)
        assert max(abs(back-through))<1e-10 and max(abs(back-predicted))<1e-10
        assert np.allclose([yb,yt],[d*d,-d*d])
        if k:
            # Untuned smooth pulse with the same endpoints and duration.
            bad=CubicSpline(t,np.pi/2*(t/T- np.sin(2*w*t)/(2*np.pi)))
            print('untuned smooth control max gap:',max(abs(evolve(bad,k,-1)[0]-evolve(bad,k,1)[0])))

            for factor in [.99,1.,1.01]:
                left=evolve(a,k*factor,-1)[0]
                right=evolve(a,k*factor,1)[0]
                print('actual damping, max gap',k*factor,max(abs(left-right)))
            if k==.3:
                raw=[evolve(bad,k,j)[0] for j in [-1,1]]
                np.savetxt('curves.csv',np.column_stack([np.linspace(0,2*T,len(back)),back,through,*raw]),delimiter=',',header='time,shaped_back,shaped_through,control_back,control_through',comments='')
    for eps in [0,.01,.05]:
        phi=np.linspace(0,np.pi,8193)
        m=np.stack([np.sqrt((1-eps)/2)*np.exp(1j*phi),-np.sqrt((1+eps)/2)*np.exp(-1j*phi)],axis=1)
        links=np.sum(m[1:].conj()*m[:-1],axis=1)
        det=-np.prod(links/abs(links))
        print('imbalance, determinant',eps,det)
        assert abs(det+np.exp(1j*np.pi*eps))<1e-8
