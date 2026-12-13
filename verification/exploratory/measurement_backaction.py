"""Sequential ground-state probes of one mode. Units and normalization as in quotient_detector."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from einstein_branch import background_rhs, mode_background


def experiment(levels, tolerance):
    options = dict(method="DOP853", rtol=tolerance, atol=tolerance * 0.01)
    def integrate(rhs, interval, state, dense=False):
        result = solve_ivp(rhs, interval, state, dense_output=dense, **options)
        assert result.success
        return result.sol if dense else result.y[:, -1]
    bg = integrate(background_rhs, (0, 4), np.zeros(7), True)
    edges = [brentq(lambda s: bg(s)[6] - eta, 0, 4) for eta in (.30, .45, .60)]
    start, middle, end = edges
    frequency = np.sqrt(9 + mode_background(bg, start)[0])
    vacuum = np.array([1., -1j*frequency]) / np.sqrt(2*frequency)
    X,Y = bg(start)[:2]
    gap = frequency / (np.sqrt(12)*np.exp(Y+X/2))
    def mode_rhs(s, data):
        potential, rate = mode_background(bg, s)
        return rate*np.array([data[1], -(9+potential)*data[0]])
    factors = np.sqrt(np.arange(1, levels))
    initial = np.zeros(levels, dtype=complex)
    initial[0] = 1
    for name, mode_start in [('fresh',start), ('bounce',-start)]:
        mode = integrate(mode_rhs, (mode_start,end), vacuum, True)
        def probe(left, right, field, strength):
            ta, tb = bg(left)[5], bg(right)[5]
            def rhs(s, state):
                X,Y,p,_,_,tau,_ = bg(s)
                scale = np.sqrt(12)*np.exp(Y+X/2)
                rate = np.exp(X+2*Y)/np.sqrt(12)
                v, momentum = mode(s)
                E = (momentum-1.5*p*v/rate)/(np.exp(1.5*X)*scale**2)
                rows = state.reshape(2,levels)
                action = np.zeros_like(rows)
                action[:,:-1] += E*factors*rows[:,1:]
                action[:,1:] += E.conjugate()*factors*rows[:,:-1]
                phase = np.exp(1j*gap*(tau-ta))
                shape = np.sin(np.pi*(tau-ta)/(tb-ta))**2
                return (-1j*strength*shape*rate*scale*np.array([
                    phase.conjugate()*action[1],phase*action[0]])).ravel()
            return integrate(rhs,(left,right),np.r_[field,0*field]).reshape(2,levels)
        norm = lambda v: np.vdot(v,v).real
        for g in [0.5, 1., 2.]:
            first = probe(start,middle,initial,g)
            assert abs(norm(first)-1)<1e-8
            p1 = norm(first[1])
            loss = 1 - norm(first[:,0])
            no_click_loss = 1-abs(first[0,0])**2/norm(first[0])
            baseline = norm(probe(middle,end,initial,1.)[1])
            monitored = sum(norm(probe(middle,end,branch,1.)[1]) for branch in first)
            print(name, g, *(f'{x:.10g}' for x in
                            [p1,loss,no_click_loss,baseline,monitored-baseline]))
if __name__ == '__main__':
    experiment(8,1e-9)
    experiment(12,1e-11)
