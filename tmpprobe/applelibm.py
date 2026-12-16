import math, struct, sys
def f(h): return struct.unpack('<d', bytes.fromhex(h)[::-1])[0]
def h(x): return struct.pack('<d', x)[::-1].hex()
fn = {'sin': math.sin, 'cos': math.cos, 'acos': math.acos, 'asin': math.asin, 'atan': math.atan,
      'atan2': math.atan2, 'exp': math.exp, 'log': math.log, 'pow': math.pow, 'tan': math.tan, 'cbrt': math.cbrt}
out = []
for line in open(sys.argv[1]):
    n, a, b = line.split()
    try:
        r = fn[n](f(a), f(b)) if n in ('atan2', 'pow') else fn[n](f(a))
    except (ValueError, OverflowError):
        continue
    out.append(f"{n} {a} {b} {h(r)}")
open(sys.argv[2], 'w').write("\n".join(out) + "\n")
