"""h-set design v4 (three sets): N0 at H2, A on the outbound W^u branch (orbit index IA), B on the inbound
W^s branch (index IB). Coverings: N0=>N0 (P), N0=>A (P), A=>B (P^(IB-IA)), B=>N0 (P).
Frames: N0 = eigenbasis; A, B = (forward-transported W^u tangent, backward-transported W^s tangent).
Writes hsets_v4.txt (cx cy M00 M01 M10 M11) and covers_v4.txt (i j k).
The published sets were made with: python3 design4.py 6.5e-6 4e-9 6e-7 23 1
"""
import numpy as np, sys
from pmap import P, jac

d = np.load("horb0.npz")
H, eu, es, lu, ls, z = d["H"], d["eu"], d["es"], d["lu"], d["ls"], d["z"]
E = np.column_stack([eu, es]); Ei = np.linalg.inv(E)
IA = int(sys.argv[5]) if len(sys.argv) > 5 else 1
IB = int(sys.argv[4]) if len(sys.argv) > 4 else 21
NZ = len(z) - 1
Jz = [jac(z[n], h=1e-6) for n in range(NZ)]
t = [eu.copy()]
for n in range(NZ):
    v = Jz[n] @ t[-1]; t.append(v / np.linalg.norm(v))
w = [None] * (NZ + 1); w[NZ] = es.copy()
for n in range(NZ - 1, -1, -1):
    v = np.linalg.solve(Jz[n], w[n + 1]); w[n] = v / np.linalg.norm(v)
yA, yB = Ei @ (z[IA] - H), Ei @ (z[IB] - H)
ua, sb = yA[0], yB[1]
print("yA =", yA, " yB =", yB)
# eigen-coordinate lengths of the frame vectors (so radii below are in eigen units)
def frame(n):
    tu = Ei @ t[n]; ws = Ei @ w[n]
    tu = tu / tu[0]; ws = ws / ws[1]            # normalise so eigen-components along own axis = 1
    return E @ tu, E @ ws
fA, fB = frame(IA), frame(IB)
print("A frame (eig):", Ei @ fA[0], Ei @ fA[1], "  B frame (eig):", Ei @ fB[0], Ei @ fB[1])
du, ds = 0.4 * ua, 0.55 * sb
ruB = float(sys.argv[1]) if len(sys.argv) > 1 else 6.5e-6
ruA = float(sys.argv[2]) if len(sys.argv) > 2 else 3.5e-8
rsA = float(sys.argv[3]) if len(sys.argv) > 3 else 6.0e-6
rsB = 0.4 * sb
sets = [(H, E @ np.diag([du, ds])),
        (z[IA], np.column_stack([ruA * fA[0], rsA * fA[1]])),
        (z[IB], np.column_stack([ruB * fB[0], rsB * fB[1]]))]
covers = [(0, 0, 1), (0, 1, 1), (1, 2, IB - IA), (2, 0, 1)]
with open("hsets_v4.txt", "w") as f:
    for c, Mx in sets:
        f.write(" ".join(repr(float(x)) for x in [c[0], c[1], Mx[0, 0], Mx[0, 1], Mx[1, 0], Mx[1, 1]]) + "\n")
with open("covers_v4.txt", "w") as f:
    for a, b, k in covers:
        f.write(f"{a} {b} {k}\n")
print(f"du={du:.4e} ds={ds:.4e} ruA={ruA:.3e} rsA={rsA:.3e} ruB={ruB:.3e} rsB={rsB:.3e}")

def check(a, b, k, ns=21):
    ca, Ma = sets[a]; cb, Mb = sets[b]; Mbi = np.linalg.inv(Mb)
    img = lambda uv: Mbi @ (P(ca + Ma @ uv, k) - cb)
    tt = np.linspace(-1, 1, ns)
    L = np.array([img(np.array([-1, s])) for s in tt]); R = np.array([img(np.array([1, s])) for s in tt])
    B = np.array([img(np.array([u, sg])) for u in tt for sg in (-1, 0, 1)])
    smax = max(abs(np.concatenate([L[:, 1], R[:, 1], B[:, 1]])))
    if L[:, 0].mean() < R[:, 0].mean():
        l, r = L[:, 0].max(), R[:, 0].min(); o = +1
    else:
        l, r = -L[:, 0].min(), -R[:, 0].max(); o = -1
    return smax < 1 and l < -1 and r > 1, smax, l, r, o
if "--check" in sys.argv:
    for a, b, k in covers:
        ok, smax, l, r, o = check(a, b, k)
        print(f"N{a}=>N{b} (P^{k}): {'OK ' if ok else 'BAD'} max|s|={smax:.4f}  left u<={l:.4f} right u>={r:.4f} orient={o:+d}")
