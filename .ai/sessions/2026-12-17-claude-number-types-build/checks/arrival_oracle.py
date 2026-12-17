"""Independent oracle for the Schwarzschild arrival benchmark (mpmath at 2000 bits).

Builds hard cases by bisection in mpmath, exactly as the Rust benchmark does but without any Rust code, then asks
the Rust `arrival` example for its answers and checks every decided answer against mpmath.
Run from the repository root after `cargo build --release -p grkit-prec --example arrival`.
"""
import subprocess
from mpmath import mp, mpf, log, floor

mp.prec = 2000
TICK = -20


def ticks(r1, r2):
    return ((r2 - r1) + 2 * log((r2 - 2) / (r1 - 2))) * mpf(2) ** (-TICK)


def rust(r1m, r1e, r2m, r2e, n):
    out = subprocess.run(['target/release/examples/arrival', str(r1m), str(r1e), str(r2m), str(r2e), str(TICK), str(n)],
                         capture_output=True, text=True, check=True).stdout
    return dict(line.split(' ', 1) for line in out.strip().splitlines())


bad = 0
rows = 0
for (k, x, F) in [(21, 3, 30), (77, 40, 50), (160, 222, 70), (333, 499, 90), (419, 12, 110), (25, 1, 116)]:
    r1 = mpf(k) / 8
    n = int(floor(ticks(r1, r1 + x)))
    lo, hi = (k << F) // 8 + 1, ((k + 8 * (x + 100)) << F) // 8
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ticks(r1, mpf(mid) / mpf(2) ** F) <= n:
            lo = mid
        else:
            hi = mid
    for m, truth in [(lo, 'yes'), (hi, 'no')]:
        margin = ticks(r1, mpf(m) / mpf(2) ** F) - n
        ans = rust(k, -3, m, -F, n)
        rows += 1
        wrong = [t for t, a in ans.items() if a.split()[0] in ('yes', 'no') and a.split()[0] != truth]
        print(f'F={F:3d} truth={truth:3s} margin={float(margin):+.1e} ticks; ' +
              ', '.join(f'{t}={a}' for t, a in ans.items()) + (f'  WRONG: {wrong}' if wrong else ''))
        certified_wrong = [t for t in wrong if t.startswith(('iv', 'ball', 'escalate'))]
        bad += len(certified_wrong)
print(f'{rows} cases; certified or escalated answers that disagree with mpmath: {bad}')
