"""Reference Kerr quasi-normal frequencies (spin weight -2) from the `qnm` package (L. C. Stein, JOSS 4, 1683 (2019);
spectral angular solver plus Leaver's continued fraction), for grkit-methods' own Leaver solver to be checked against.

    pip install qnm && python oracle/qnm_reference.py > oracle/qnm_reference.csv

Units M = 1, time dependence e^{-i w t}: Re w > 0, Im w < 0. Also the separation constant A (qnm's convention).
"""
import qnm

MODES = [(2, 2, 0), (2, 2, 1), (2, 1, 0), (2, 0, 0), (3, 3, 0), (3, 2, 0), (4, 4, 0), (2, -2, 0)]
SPINS = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.686430, 0.692085, 0.7, 0.8, 0.9, 0.95, 0.99]

print(f"# qnm {qnm.__version__}; l,m,n,a,re_w,im_w,re_A,im_A")
print("l,m,n,a,re_w,im_w,re_A,im_A")
for l, m, n in MODES:
    seq = qnm.modes_cache(s=-2, l=l, m=m, n=n)
    for a in SPINS:
        w, A, _ = seq(a=a)
        print(f"{l},{m},{n},{a},{w.real:.15g},{w.imag:.15g},{A.real:.15g},{A.imag:.15g}")
