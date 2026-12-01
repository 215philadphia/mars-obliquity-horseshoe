"""Design h-sets for the horseshoe: N0 at H2 plus a chain along a homoclinic orbit (numerical design).
Output: hsets.txt  (one line per set: cx cy  M00 M01 M10 M11, set = c + M [-1,1]^2, column 0 = unstable)
"""
import numpy as np, sys
from scipy.optimize import brentq, fsolve
from pmap import P, jac

fps = np.load("fps.npy")
H = fsolve(lambda v: P(v) - v, fps[2], xtol=1e-14)
J = jac(H, h=1e-6)
ev, V = np.linalg.eig(J)
iu, is_ = np.argmax(abs(ev)), np.argmin(abs(ev))
lu, ls = ev[iu].real, ev[is_].real
eu = V[:, iu].real / np.linalg.norm(V[:, iu]); es = V[:, is_].real / np.linalg.norm(V[:, is_])
Ei = np.linalg.inv(np.column_stack([eu, es]))
co = lambda x: Ei @ (x - H)

WHICH = int(sys.argv[1]) if len(sys.argv) > 1 else 0
brackets = [(1.1097e-05, 1.1203e-05), (1.9583e-05, 1.9769e-05)]
NREF = int(sys.argv[2]) if len(sys.argv) > 2 else 21

def g(c):
    x = H + c * eu
    for n in range(NREF):
        x = P(x)
    return co(x)[0]

grid = np.linspace(1.100e-5, 1.130e-5, 31); vals = [g(c) for c in grid]
print(np.array(vals))
k = [i for i in range(30) if vals[i]*vals[i+1] < 0 and abs(vals[i])<1e-2]; print('sign changes', k)
k = k[0]
cs = brentq(g, grid[k], grid[k+1], xtol=1e-24, rtol=1e-15)
print("c* =", repr(cs))
# orbit z_0..z_NREF+2
z = [H + cs * eu]
for n in range(NREF + 3):
    z.append(P(z[-1]))
z = np.array(z)
C = np.array([co(p) for p in z])
for n, (p, c) in enumerate(zip(z, C)):
    print(f"{n:2d} |z-H|={np.linalg.norm(p-H):.3e}  u={c[0]:+.3e} s={c[1]:+.3e}")
np.savez(f"horb{WHICH}.npz", H=H, eu=eu, es=es, lu=lu, ls=ls, cs=cs, z=np.asarray(z))
