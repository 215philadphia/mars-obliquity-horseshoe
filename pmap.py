"""Stroboscopic map P of the two-mode Mars spin model, in rotating coordinates.
u = chi * exp(i s2 t) evaluated at t = 0 (start) and t = T (end); chi = sin(eps) e^{i psi}.
P: (x, y) -> (x', y'), x + i y = u. Fixed points of P^k = period-k orbits of the T-periodic system.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
from sec import model, rhs_factory, AS, alpha

S, BETA = model([-5.2011, -6.5708])
s2 = S[1]
T = 2 * np.pi / abs(S[0] - S[1])
RHS = rhs_factory(S, BETA)

def P(v, k=1, rtol=1e-12):
    u = v[0] + 1j * v[1]
    for n in range(k):
        t0 = n * T
        chi0 = u * np.exp(-1j * s2 * t0)
        sol = solve_ivp(RHS, (t0, t0 + T), [chi0.real, chi0.imag], method="DOP853", rtol=rtol, atol=1e-14, max_step=T / 40)
        chi1 = sol.y[0, -1] + 1j * sol.y[1, -1]
        u = chi1 * np.exp(1j * s2 * (t0 + T))
    return np.array([u.real, u.imag])

def to_xy(eps_deg, sig_deg):
    e, s = np.radians(eps_deg), np.radians(sig_deg)
    return np.array([np.sin(e) * np.cos(s), np.sin(e) * np.sin(s)])

def to_es(v):
    u = v[0] + 1j * v[1]
    return np.degrees(np.arcsin(min(abs(u), 1))), np.degrees(np.angle(u)) % 360

def jac(v, k=1, h=1e-7):
    J = np.zeros((2, 2))
    for j in range(2):
        e = np.zeros(2); e[j] = h
        J[:, j] = (P(v + e, k) - P(v - e, k)) / (2 * h)
    return J

def Pinv(v, k=1, rtol=1e-12):
    u = v[0] + 1j * v[1]
    for n in range(k):
        t1 = -n * T            # backward: map from time t1 to t1 - T (system T-periodic)
        chi1 = u * np.exp(-1j * s2 * t1)
        sol = solve_ivp(RHS, (t1, t1 - T), [chi1.real, chi1.imag], method="DOP853", rtol=rtol, atol=1e-14, max_step=T / 40)
        chi0 = sol.y[0, -1] + 1j * sol.y[1, -1]
        u = chi0 * np.exp(1j * s2 * (t1 - T))
    return np.array([u.real, u.imag])

def manifold(fp, J, which, n_seed=200, n_iter=6, d0=1e-5, inv=False):
    ev, V = np.linalg.eig(J)
    k = np.argmax(abs(ev)) if which == "u" else np.argmin(abs(ev))
    lam = abs(ev[k]); vec = np.real(V[:, k]); vec /= np.linalg.norm(vec)
    lamu = lam if which == "u" else 1 / lam
    # fundamental segment between d0 and d0*lamu along +/- vec
    curves = []
    for sgn in (1, -1):
        ds = d0 * lamu ** np.linspace(0, 1, n_seed)
        pts = [fp + sgn * d * vec for d in ds]
        branch = list(pts)
        cur = pts
        for it in range(n_iter):
            cur = [ (P(p) if which == "u" else Pinv(p)) for p in cur]
            branch += cur
        curves.append(np.array(branch))
    return curves
