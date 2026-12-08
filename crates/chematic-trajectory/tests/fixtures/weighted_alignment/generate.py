"""Reference weighted Kabsch fit using NumPy 2.5.5's SVD."""
from pathlib import Path
import numpy as np
ref = np.array([[0.,0.,0.], [1.,0.,0.], [0.,2.,0.], [0.,0.,3.], [1.,2.,3.]])
mobile = np.array([[1.,2.,3.], [1.1,3.,3.], [-.8,2.2,3.], [1.,2.,6.2], [-1.,3.1,6.]])
w = np.array([1.,2.,3.,4.,5.]); w /= w.sum()
rc = np.sum(ref*w[:,None],axis=0); mc = np.sum(mobile*w[:,None],axis=0)
u, _, vt = np.linalg.svd(((mobile-mc)*w[:,None]).T @ (ref-rc))
d = np.diag([1.,1.,np.linalg.det(vt.T @ u.T)])
r = vt.T @ d @ u.T
t = rc-r@mc
residual = (mobile @ r.T+t)-ref
rmsd = np.sqrt(np.sum(w[:,None]*residual**2))
Path(__file__).with_name('reference.txt').write_text(' '.join(f'{x:.17g}' for x in np.r_[rmsd, r.ravel(), t]) + '\n')
