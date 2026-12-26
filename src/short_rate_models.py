"""Short-rate models: Vasicek, CIR, Hull-White. Exact simulation + bond pricing."""
import numpy as np
from scipy.optimize import minimize

def simulate_vasicek(r0,kappa,theta,sigma,T,steps,paths,seed=42):
    rng=np.random.default_rng(seed); dt=T/steps
    r=np.full(paths,r0); out=np.empty((paths,steps+1)); out[:,0]=r0
    a=np.exp(-kappa*dt); sd=sigma*np.sqrt((1-a*a)/(2*kappa))
    for i in range(steps):
        r=theta+(r-theta)*a+sd*rng.standard_normal(paths); out[:,i+1]=r
    return out

def simulate_cir(r0,kappa,theta,sigma,T,steps,paths,seed=42):
    rng=np.random.default_rng(seed); dt=T/steps
    r=np.full(paths,r0); out=np.empty((paths,steps+1)); out[:,0]=r0
    for i in range(steps):  # full-truncation Euler (Lord et al. 2010)
        rp=np.maximum(r,0)
        r=r+kappa*(theta-rp)*dt+sigma*np.sqrt(rp*dt)*rng.standard_normal(paths)
        out[:,i+1]=r
    return out

def vasicek_bond(r,kappa,theta,sigma,tau):
    B=(1-np.exp(-kappa*tau))/kappa
    A=np.exp((theta-sigma**2/(2*kappa**2))*(B-tau)-sigma**2*B**2/(4*kappa))
    return A*np.exp(-B*r)

def cir_bond(r,kappa,theta,sigma,tau):
    g=np.sqrt(kappa**2+2*sigma**2); e=np.exp(g*tau)
    B=2*(e-1)/((kappa+g)*(e-1)+2*g)
    A=(2*g*np.exp((kappa+g)*tau/2)/((kappa+g)*(e-1)+2*g))**(2*kappa*theta/sigma**2)
    return A*np.exp(-B*r)

def calibrate_vasicek(rates,dt):
    """Exact Gaussian MLE for Vasicek on equally spaced observations."""
    x,y=rates[:-1],rates[1:]
    def nll(p):
        kappa,theta,sigma=np.exp(p[0]),p[1],np.exp(p[2])
        a=np.exp(-kappa*dt); mu=theta+(x-theta)*a
        var=sigma**2*(1-a*a)/(2*kappa)
        return 0.5*np.sum(np.log(2*np.pi*var)+(y-mu)**2/var)
    res=minimize(nll,[np.log(0.5),x.mean(),np.log(0.01)],method="L-BFGS-B",bounds=[(np.log(0.01),np.log(5)),(-0.05,0.20),(np.log(1e-4),np.log(0.2))])
    return float(np.exp(res.x[0])),float(res.x[1]),float(np.exp(res.x[2])),float(res.fun)

def hull_white_theta(t,kappa,sigma,forward):
    """theta(t) matching initial forward curve: f'(t)+kappa f(t)+sigma^2/(2kappa)(1-exp(-2kappa t)).
    forward: callable returning (f, fprime)."""
    f,fp=forward(t)
    return fp+kappa*f+sigma**2/(2*kappa)*(1-np.exp(-2*kappa*t))
