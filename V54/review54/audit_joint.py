"""Independent synthetic audit of shared Brier/MAE decoder. Python 3.11, NumPy, SciPy.

Run python audit_joint.py from any folder. No study files or network required.
Uses a convex epigraph and nonnegative stationarity multipliers for primal
solutions; recomputes dual values by scalar proximal minimization.
"""
import itertools
import numpy as np
from scipy.optimize import minimize, nnls, linprog

def dual_piece(l, b, u, rate_probs):
    """l,b already include channel probabilities, u is E[Y|e,m]."""
    n = u.shape[1]
    ticks = np.linspace(0, 1, n + 1)
    h = b @ rate_probs
    mass = l.sum()
    if mass < 1e-15:
        return np.min(abs(ticks[:, None] - ticks) @ h)
    mu = (l @ u) / mass

    def value(q):
        return mass * np.mean(q*q + (1 - 2*q)*mu) + abs(q.mean()-ticks) @ h

    # The minimizer either has its mean at a knot of the absolute term
    # or solves the quadratic plus one linear segment over the entire box.
    cands = []
    for t in ticks:
        a, z = -1., 1.
        for _ in range(56):
            d = .5*(a+z)
            if np.clip(mu+d, 0., 1.).mean() < t:
                a = d
            else:
                z = d
        cands.append(value(np.clip(mu+.5*(a+z), 0., 1.)))
    for slope in (2*h.cumsum() - h.sum())[:-1]:
        cands.append(value(np.clip(mu - slope/(2*mass), 0., 1.)))
    return min(cands)

def check(w, prob, c, cap, seed):
    # prob[e,m,k] = probability of kth label pattern, conditioned on (e,m).
    E,M,N = prob.shape
    G = int(np.log2(N))
    assert N == 2**G
    y = np.asarray(list(itertools.product([0., 1.], repeat=G)))
    u = prob @ y
    ticks = np.arange(G+1)/G
    tprob = prob @ (y.sum(1)[:, None] == np.arange(G+1))
    vals = tprob @ abs(ticks[:, None] - ticks)
    slopes = G * np.diff(vals, axis=2)
    offsets = vals[:,:,:-1] - slopes*ticks[:-1]
    # x = (M*G predictions, E*M expected absolute errors, worst regret)
    n = M*G + E*M + 1
    obj = np.eye(1,n,n-1).ravel()
    A, h = [], []
    for e in range(E):
        row = np.zeros(n)
        row[M*G+e*M:M*G+(e+1)*M] = w[e]
        A.append(row)
        h.append(cap[e])
    for e,m,g in itertools.product(range(E), range(M), range(G)):
        row = np.zeros(n)
        row[m*G:(m+1)*G] = slopes[e,m,g]/G
        row[M*G+e*M+m] = -1.
        A.append(row)
        h.append(-offsets[e,m,g])
    A.extend(np.eye(n)[:M*G])
    h.extend(np.ones(M*G))
    A.extend(-np.eye(n)[:M*G])
    h.extend(np.zeros(M*G))
    A, h = np.array(A), np.array(h)
    def all_constraints(x):
        q = x[:M*G].reshape(M,G)
        dif = q[:,None,:] - y
        sq = (dif*dif).mean(axis=-1)
        R = (prob * sq * w[:,:,None]).sum((1,2))
        J = np.zeros((E,n))
        J[:,:M*G] = (2 * w[:,:,None] * (prob[:,:,:,None] * dif).sum(2) / G).reshape(E,-1)
        J[:,-1] = -1.
        return np.r_[R-c-x[-1], A@x-h], np.vstack([J,A])

    # LP to find a feasible MAE point; epigraph QP constraints follow.
    lp = linprog(np.zeros(n), A_ub=A, b_ub=h, bounds=[(None,None)]*n, method='highs')
    if lp.status == 2:
        return None
    assert lp.success
    x0 = lp.x.copy()
    x0[-1] = 2 + abs(c).max()
    fit = minimize(lambda x: x[-1], x0, jac=lambda x: obj,
                   constraints={'type':'ineq',
                                'fun':lambda x:-all_constraints(x)[0],
                                'jac':lambda x:-all_constraints(x)[1]},
                   method='SLSQP', options={'maxiter':2000,'ftol':2e-13})
    x = fit.x
    gs, J = all_constraints(x)
    act = np.flatnonzero(gs > -1e-7)
    mult = np.zeros(len(gs))
    mult[act] = nnls(J[act].T, -obj, maxiter=2000)[0]
    lm = mult[:E] / sum(mult[:E])
    eta = mult[E:2*E]
    upper = x[-1]
    lower = -lm @ c - eta @ cap
    for m in range(M):
        lower += dual_piece(lm*w[:,m], eta*w[:,m], u[:,m], tprob[:,m])
    q = x[:M*G].reshape(M,G)
    mae = (prob * w[:,:,None] * abs(q.mean(1)[:,None] - y.mean(1))).sum((1,2))
    assert max(gs) < 3e-8 and max(mae-cap) < 3e-8, (seed,gs,mae,cap)
    assert abs(upper-lower) < 2e-7, (seed,upper,lower,fit.message)
    return abs(upper-lower), max(gs), int(max(eta)>1e-7)

def main():
    records = []
    for seed in range(36):
        rng = np.random.default_rng(12200+seed)
        E,M,G = 2+seed%3, 1+seed%2, 2+(seed//2)%3
        w = rng.dirichlet(np.ones(M),size=E)
        prob = rng.dirichlet(.25*np.ones(2**G),size=(E,M))
        c = rng.uniform(.05,.3,size=E)
        y = np.asarray(list(itertools.product([0.,1.],repeat=G)))
        cap = (w[:,:,None] * prob * abs(.5-y.mean(1))).sum((1,2)) + 1e-4
        records.append(check(w,prob,c,cap,seed))
    # A zero-probability message and a tight equality, no strictly feasible decoder.
    w = np.array([[1.,0.],[1.,0.]])
    prob = np.zeros((2,2,4))
    prob[0,:,0] = 1.
    prob[1,:,3] = 1.
    records.append(check(w,prob,np.array([0.,.4]),np.array([.35,.65]),36))
    assert check(w,prob,np.zeros(2),np.array([.35,.64]),37) is None
    # A zero Brier mass with positive absolute-loss weight.
    assert abs(dual_piece(np.zeros(2), np.array([.4,.6]), np.array([[0.,0.],[1.,1.]]),
                          np.array([[1.,0.,0.],[0.,0.,1.]]))-.4) < 1e-14
    # Equal conditional means, different rate distributions under intergene dependence.
    a,b = (np.array([[0.,1.],[1.,0.]]), np.array([[0.,0.],[1.,1.]]))
    assert np.all(a.mean(0)==b.mean(0))
    assert abs(.5-a.mean(1)).mean() == 0. and abs(.5-b.mean(1)).mean() == .5
    out = np.array(records)
    print('Feasible cases',len(records),'including a boundary with an unused message')
    print('Maximum primal-dual discrepancy %.3g; maximum constraint violation %.3g' % tuple(out[:,:2].max(axis=0)))
    print('Cases with a nonzero MAE multiplier',int(out[:,2].sum()))
    print('Passed infeasibility, zero Brier weight and equal-marginal examples')
if __name__=='__main__':
    main()
