"""Generate deterministic weighted rigid-fit cases using NumPy SVD."""
import sys
import numpy as np

rng = np.random.default_rng(20261209)
lines = ['120']
for case in range(120):
    n = 3 + case % 13
    scale = [1e-3, 1., 1e3][case % 3]
    a = rng.normal(size=(n, 3)) * scale
    b = rng.normal(size=(n, 3)) * scale
    if case % 4 == 0:
        a[:, 2] *= 1e-5
        b[:, 2] *= 1e-5
    elif case % 4 == 1:
        b = a @ np.diag([-1., 1., 1.]) + rng.normal(size=(n, 3)) * scale * .01
    a += rng.uniform(-100., 100., 3) * scale
    b += rng.uniform(-100., 100., 3) * scale
    weights = 10. ** rng.uniform(-2., 2., n)
    normalized = weights / weights.sum()
    ac = np.sum(a * normalized[:, None], axis=0)
    bc = np.sum(b * normalized[:, None], axis=0)
    covariance = ((b - bc) * normalized[:, None]).T @ (a - ac)
    u, _, vt = np.linalg.svd(covariance)
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(u @ vt)
    rotation = u @ correction @ vt
    residual = (b - bc) @ rotation - (a - ac)
    expected = np.sqrt(np.sum(normalized[:, None] * residual ** 2))
    lines.append(f'{n} {scale:.17g} {expected:.17g}')
    for left, right, w in zip(a, b, weights):
        lines.append(' '.join(f'{x:.17g}' for x in [*left, *right, w]))
with open(sys.argv[1], 'w', encoding='utf-8') as target:
    target.write('\n'.join(lines) + '\n')
