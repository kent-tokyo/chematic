# Periodic nearest-image enumeration check

A CPython 3.13 macOS arm64 development wheel built locally from
`158b659e62a840a25447e9d5de6caa34fb22e0b1` was checked on 600 deterministic
cases. Cells had lengths 3–15 Å, off-diagonal tilts sampled within 70% of the
relevant axis, and alternating handedness. Each pair was translated together
by a deterministic offset in ±10,000 Å. For each pair, the Python nearest API's
reported distance was compared with an independent exhaustive calculation
for 1,331 lattice shifts in `[-5, 5]^3`. The script checks a reciprocal-cell
lower bound to ensure, for every tested case, that an image outside that cube
cannot improve the minimum within the stated floating-point tolerance.

All 600 comparisons passed at 1e-9 Å tolerance; the largest absolute
difference was 7.105427357601002e-15 Å. This checks one query pair per case,
not every contacts/selection/limit behavior, tie policy, precision regime or
cell. It is development evidence, not a published wheel or general accuracy
claim.

The development wheel SHA-256 was
`9ad2547363116cf61b1173fe08df07f07958a3fea32fd1852ee2fe23ea64f46f`;
its loaded native extension SHA-256 was
`c450381b53d5e4c7dfe7004c33677df9454cc1ec76132d44218fa974090fde06`.
The script checks that the loaded native extension matches the supplied wheel:

```sh
PYTHONPATH=/path/to/installed/wheel python3 \
  scripts/validation/check_periodic_nearest_enumeration.py \
  --wheel /path/to/chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl
```

The random seed and input-generation procedure are fixed in the script. Values
can differ across platforms and Python/toolchain versions; compare to the
stated tolerance rather than requiring bitwise identical floating-point output.
