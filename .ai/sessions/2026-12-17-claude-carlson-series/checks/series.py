"""Check the Dirichlet-average series for R_F and R_J (Carlson 1977, Special Functions of Applied
Mathematics, ch. 5-6; DLMF 19.19) used after a few duplication steps.

R_F(x,y,z) = A^(-1/2) sum_N T_N / (2N+1),          b = (1/2,1/2,1/2)
R_J(x,y,z,p) = A^(-3/2) sum_N 3 T_N / (2N+3),       b = (1/2,1/2,1/2,1)
with X_i = 1 - x_i/A, sum_N T_N t^N = prod (1 - X_i t)^(-b_i), so N T_N = sum_k s_k T_(N-k),
s_k = sum b_i X_i^k. Tail bounds: |T_N| <= eps^N (c)_N/N!, eps = max|X_i|, c = sum b_i.
Also checks the R_J duplication relation after s steps."""
from mpmath import mp, mpf, elliprf, elliprj, elliprc, sqrt, rf as poch, factorial
mp.dps = 80
ROUND = mpf(10)**-70  # working-precision allowance

def T(X, b, K):
    s = [None] + [sum(bi * xi**k for bi, xi in zip(b, X)) for k in range(1, K + 1)]
    t = [mpf(1)]
    for N in range(1, K + 1):
        t.append(sum(s[k] * t[N - k] for k in range(1, N + 1)) / N)
    return t

def rf_series(x, y, z, K):
    A = (x + y + z) / 3
    X = [1 - v / A for v in (x, y, z)]
    t = T(X, [mpf(1) / 2] * 3, K)
    eps = max(abs(v) for v in X)
    tail = eps ** (K + 1) / (1 - eps)
    # bound check: |T_N| <= eps^N (3/2)_N / N!
    for N, tn in enumerate(t):
        assert abs(tn) <= eps**N * poch(mpf(3)/2, N) / factorial(N) * (1 + mpf(10)**-50)
    return sum(tn / (2 * N + 1) for N, tn in enumerate(t)) / sqrt(A), tail / sqrt(A)

def rj_series(x, y, z, p, K):
    A = (x + y + z + 2 * p) / 5
    X = [1 - v / A for v in (x, y, z, p)]
    t = T(X, [mpf(1) / 2] * 3 + [mpf(1)], K)
    eps = max(abs(v) for v in X)
    for N, tn in enumerate(t):
        assert abs(tn) <= eps**N * poch(mpf(5)/2, N) / factorial(N) * (1 + mpf(10)**-50)
    tail = 2 * (K + 2) * eps ** (K + 1)  # valid for eps <= 1/4
    return sum(3 * tn / (2 * N + 3) for N, tn in enumerate(t)) / (A * sqrt(A)), tail / (A * sqrt(A))

def dup_rf(x, y, z, steps):
    for _ in range(steps):
        l = sqrt(x)*sqrt(y) + sqrt(y)*sqrt(z) + sqrt(z)*sqrt(x)
        x, y, z = (x + l) / 4, (y + l) / 4, (z + l) / 4
    return x, y, z

def dup_rj(x, y, z, p, steps):
    acc, fac = mpf(0), mpf(1)
    for _ in range(steps):
        sx, sy, sz, sp = sqrt(x), sqrt(y), sqrt(z), sqrt(p)
        l = sx*sy + sy*sz + sz*sx
        al = p*(sx+sy+sz) + sx*sy*sz
        be = sp*(p + l)
        acc += 3 * fac * elliprc(al**2, be**2)
        x, y, z, p = (x + l)/4, (y + l)/4, (z + l)/4, (p + l)/4
        fac /= 4
    return acc, fac, (x, y, z, p)

worst = 0
for args in [(mpf('0.3'), mpf('1.7'), mpf('2.2'), mpf('0.9')), (mpf(0), mpf('0.63'), mpf(1), mpf('0.2')),
             (mpf('0.04'), mpf('0.9'), mpf(1), mpf('3.5')), (mpf('1e-6'), mpf('0.5'), mpf(1), mpf('0.99'))]:
    x, y, z, p = args
    for steps in (3, 6, 10):
        for K in (4, 8, 16, 24):
            xs = dup_rf(x, y, z, steps)
            v, tl = rf_series(*xs, K)
            err = abs(v - elliprf(x, y, z))
            assert err <= tl + ROUND, (args, steps, K, err, tl)
            acc, fac, a4 = dup_rj(x, y, z, p, steps)
            eps = max(abs(1 - v_ / ((a4[0]+a4[1]+a4[2]+2*a4[3])/5)) for v_ in a4)
            if eps > mpf(1)/4:
                continue
            w, tl2 = rj_series(*a4, K)
            err2 = abs(acc + fac * w - elliprj(x, y, z, p))
            assert err2 <= fac * tl2 + ROUND, (args, steps, K, err2, fac * tl2)
            worst = max(worst, (err - ROUND) / tl, (err2 - ROUND) / (fac * tl2))
print('all series values inside their tail bounds; worst error/bound =', mp.nstr(worst, 5))
