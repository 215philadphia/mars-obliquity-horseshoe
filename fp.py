import numpy as np, time
from pmap import *
from scipy.optimize import fsolve
t=time.time(); v=to_xy(40,220); print("P eval", P(v), time.time()-t,"s")
# sanity: rotating-angle convention matches section plot (sigma = psi + s2 t)
found=[]
for e0 in np.arange(34,52,2.0):
    for s0 in np.arange(0,360,30.0):
        v0=to_xy(e0,s0)
        sol,info,ier,msg=fsolve(lambda v:P(v)-v, v0, full_output=True, xtol=1e-12)
        if ier==1 and np.linalg.norm(P(sol)-sol)<1e-10:
            es=to_es(sol)
            if not any(np.linalg.norm(sol-f)<1e-6 for f in found):
                found.append(sol)
                J=jac(sol); ev=np.linalg.eigvals(J)
                print(f"FP eps={es[0]:.4f} sig={es[1]:.3f}  eig={ev}  |det|={abs(np.linalg.det(J)):.6f}  {'HYPERBOLIC' if np.all(np.isreal(ev)) and max(abs(ev))>1+1e-6 else 'elliptic'}", flush=True)
print("time",time.time()-t)
np.save("fps.npy",np.array(found))
