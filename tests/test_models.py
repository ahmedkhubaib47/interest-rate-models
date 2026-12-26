import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__),'..','src'))
from short_rate_models import *
def test_vasicek_bond_limits():
    assert abs(vasicek_bond(0.03,0.5,0.04,0.01,0)-1)<1e-12
    assert 0<vasicek_bond(0.03,0.5,0.04,0.01,10)<1
def test_cir_bond_positive():
    assert 0<cir_bond(0.03,0.5,0.04,0.08,10)<1
def test_simulation_mean_reversion():
    s=simulate_vasicek(0.10,1.0,0.03,0.01,5,60,4000)
    assert abs(s[:,-1].mean()-0.03)<0.01
def test_calibration_recovers():
    sim=simulate_vasicek(0.04,0.8,0.035,0.012,30,1560,1,seed=7)[0]
    k,th,sg,_=calibrate_vasicek(sim,1/52)
    assert 0.2<k<2.5 and abs(th-0.035)<0.02
def test_hull_white_theta_flat_curve():
    # flat forward f: theta = kappa*f + sigma^2/(2kappa)(1-exp(-2kappa t))
    val=hull_white_theta(1.0,0.5,0.01,lambda t:(0.04,0.0))
    assert abs(val-(0.02+0.0001*(1-np.exp(-1))))<1e-9
