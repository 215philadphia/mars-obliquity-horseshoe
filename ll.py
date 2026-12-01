"""Laplace-Lagrange secular inclination theory (Murray & Dermott ch.7) for the 8 planets.
Output: frequencies s_k ("/yr) and Mars' zeta = q + i p = sin(I/2) e^{i Omega} ~ sum_k beta_k e^{i(s_k t + phi_k)}.
Elements: J2000 ecliptic (JPL approximate elements, Standish), fixed reference plane.
"""
import numpy as np
from scipy.integrate import quad

GM_sun_au_yr = 4 * np.pi**2
names = ["Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
a = np.array([0.38709927, 0.72333566, 1.00000261, 1.52371034, 5.20288700, 9.53667594, 19.18916464, 30.06992276])
inc = np.array([7.00497902, 3.39467605, -0.00001531, 1.84969142, 1.30439695, 2.48599187, 0.77263783, 1.77004347])
Om = np.array([48.33076593, 76.67984255, 0.0, 49.55953891, 100.47390909, 113.66242448, 74.01692503, 131.78422574])
# Earth's node is undefined at ~0 inclination; use the EMB values (tiny I, node -11.26064 deg)
Om[2] = -11.26064
minv = np.array([6023600., 408523.71, 328900.56, 3098708., 1047.3486, 3497.898, 22902.98, 19412.24])  # Sun/planet
m = 1 / minv

def b32_1(al):
    f = lambda psi: np.cos(psi) / (1 - 2 * al * np.cos(psi) + al**2) ** 1.5
    return quad(f, 0, 2 * np.pi, limit=200)[0] / np.pi

n = np.sqrt(GM_sun_au_yr * (1 + m) / a**3)  # rad/yr
N = 8
B = np.zeros((N, N))
for j in range(N):
    for k in range(N):
        if j == k: continue
        if a[j] < a[k]:
            al = a[j] / a[k]; albar = al
        else:
            al = a[k] / a[j]; albar = 1.0
        c = n[j] / 4 * m[k] / (1 + m[j]) * al * albar * b32_1(al)
        B[j, k] = c
        B[j, j] -= c
rad2as = 180 / np.pi * 3600
s, V = np.linalg.eig(B)
s = s.real; V = V.real
order = np.argsort(-s)
s, V = s[order], V[:, order]
# initial conditions: p = sin(I/2)... M&D use p=I sinOm, q=I cosOm (linear); we use sin(I/2) convention consistently
I0 = np.radians(inc); O0 = np.radians(Om)
p0 = np.sin(I0 / 2) * np.sin(O0); q0 = np.sin(I0 / 2) * np.cos(O0)
# zeta_j(t) = q + i p = sum_k V[j,k] c_k e^{i s_k t}; solve V c = zeta0 (complex)
z0 = q0 + 1j * p0
c = np.linalg.solve(V.astype(complex), z0)
mars = 3
beta = V[mars, :] * c
if __name__ == "__main__":
    print("s_k (\"/yr):", np.round(s * rad2as, 4))
    print("Mars zeta terms (freq \"/yr, amplitude, phase deg):")
    for k in np.argsort(-np.abs(beta)):
        print(f"  {s[k]*rad2as:10.4f}  {abs(beta[k]):.6f}  {np.degrees(np.angle(beta[k])):8.2f}")
    np.save("mars_zeta.npy", np.array([s, beta.real, beta.imag]))
