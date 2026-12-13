"""Thermal/jitter budget, checks of the temporal null port."""
from pathlib import Path
import numpy as np
from cascade_square import n, M, weights, route, phase


def budget(e, efficiency, thermal, jitter_deg):
    s = np.deg2rad(jitter_deg)**2
    m = np.exp(-2*s)
    v = .5 + efficiency*(e*n+(1-e)*thermal)
    b = efficiency*e*M
    aligned = v-b*m
    jitter_var = (1+np.exp(-8*s))/2-m*m
    sample_var = 2*aligned**2+3*b*b*jitter_var+2*v*v+1.5*b*b
    runs = np.ceil(9*sample_var/(b*m)**2)
    principal = .5+n+np.array([-M,M])
    fidelity = 1/np.sqrt(np.prod((2-e)*principal+e*(.5+thermal)))
    return 2*aligned, 2*v, runs, 1-fidelity


def verify():
    for efficiency,thermal,jitter in [(1,0,0),(.8,.01,5),(.36,.01,5)]:
        print('5% budget', budget(.05,efficiency,thermal,jitter))
    w1,w2 = weights[:2]
    analyzer = np.array([np.sqrt(w2),-np.sqrt(w1)])/np.sqrt(w1+w2)
    for when in (1,3):
        data = np.array([analyzer @ route(when,p)[1:3] for p in phase])
        transfer = abs(data)**2
        expected = 2*w1*w2/(w1+w2)*(1-np.cos(phase)) if when==1 else 0
        np.testing.assert_allclose(transfer,expected,atol=1e-14)
        print('temporal port, mean photon number',when,n*np.mean(transfer))
def plot(path):
    import matplotlib.pyplot as plt
    e = np.linspace(.005,.2,300)
    fig,axes = plt.subplots(1,2,figsize=(6.6,2.25),layout='constrained')
    for eff,th,jit,label in [(1,0,0,'Ideal'),(.8,.01,5,'80% efficiency, warm ancilla, 5° jitter')]:
        values = np.array([budget(x,eff,th,jit) for x in e])
        axes[0].semilogy(100*e,values[:,2],label=label)
        axes[1].plot(100*e,100*values[:,3])
    for ax in axes:
        ax.set_xlabel('Extracted fraction (%)')
        ax.grid(alpha=.22)
    axes[0].set_ylabel('Preparations per arm')
    axes[1].set_ylabel('Projection loss (%)')
    axes[0].legend(fontsize=6,loc='upper right')
    fig.savefig(path)
    plt.close(fig)


if __name__ == '__main__':
    import sys
    verify()
    if len(sys.argv)>1:
        plot(Path(sys.argv[1]))
