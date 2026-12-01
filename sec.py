"""Two-mode secular spin model of Mars (Colombo top with two inclination modes).
zeta(t) = q + i p = sum_k beta_k exp(i(s_k t + phi_k)), k in modes.
Regularised equations (Laskar; Brasser & Walsh 2011): chi = xi + i eta = sin(eps) e^{i psi}
 xi'  =  A w - eta (alpha w - 2 G)
 eta' = -B w + xi  (alpha w - 2 G),   w = sqrt(1 - xi^2 - eta^2) = cos(eps)
 G = p q' - q p',  A = 2(q' + p G)/sqrt(1-p^2-q^2),  B = 2(p' - q G)/sqrt(1-p^2-q^2)
Stroboscopic map at t = n T, T = 2pi/|s1 - s2|, in the frame rotating with s2 (psi_rot = psi - s2 t),
which makes the two-mode forcing exactly T-periodic.
"""
import numpy as np, sys
from scipy.integrate import solve_ivp
AS = np.pi / 180 / 3600
alpha = 8.373 * AS            # rad/yr  (Brasser & Walsh 2011 value)
s_all, br, bi = np.load("mars_zeta.npy")
beta_all = br + 1j * bi

def model(keep_freqs):
    idx = [int(np.argmin(np.abs(s_all / AS - f))) for f in keep_freqs]
    return s_all[idx], beta_all[idx]

def rhs_factory(s, beta):
    def rhs(t, y):
        xi, eta = y
        e = np.exp(1j * s * t)
        z = np.sum(beta * e); zd = np.sum(1j * s * beta * e)
        q, p = z.real, z.imag; qd, pd = zd.real, zd.imag
        G = p * qd - q * pd
        r = np.sqrt(1 - p * p - q * q)
        A = 2 * (qd + p * G) / r; B = 2 * (pd - q * G) / r
        w = np.sqrt(max(1 - xi * xi - eta * eta, 0.0))
        k = alpha * w - 2 * G
        return [A * w - eta * k, -B * w + xi * k]
    return rhs

def section(s, beta, eps0_deg, psi0_deg, n_iter, sref):
    T = 2 * np.pi / abs(s[0] - s[1])
    rhs = rhs_factory(s, beta)
    pts = []
    for e0, p0 in zip(eps0_deg, psi0_deg):
        e, ps = np.radians(e0), np.radians(p0)
        y = [np.sin(e) * np.cos(ps), np.sin(e) * np.sin(ps)]
        ts = np.arange(n_iter + 1) * T
        sol = solve_ivp(rhs, (0, ts[-1]), y, t_eval=ts, method="DOP853", rtol=1e-10, atol=1e-12, max_step=T / 40)
        xi, eta = sol.y
        eps = np.degrees(np.arcsin(np.clip(np.hypot(xi, eta), 0, 1)))
        psi = np.angle(xi + 1j * eta) + sref * ts          # rotating-frame angle
        pts.append(np.c_[np.degrees(np.mod(psi, 2 * np.pi)), eps])
    return T, pts
