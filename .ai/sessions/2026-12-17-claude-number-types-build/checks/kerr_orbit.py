from mpmath import mp, mpf, findroot, quad, sqrt, polyroots
mp.dps=30
a=mpf('0.9')
def R(r,E,L,Q): 
    D=r*r-2*r+a*a; P=E*(r*r+a*a)-a*L
    return P*P-D*(r*r+(L-a*E)**2+Q)
def Z(z,E,L,Q): return Q-z*z*(Q+L*L+a*a*(1-E*E))+a*a*(1-E*E)*z**4
rp,ra,zm=mpf(6),mpf(10),mpf('0.5')
sol=findroot(lambda E,L,Q:[R(rp,E,L,Q),R(ra,E,L,Q),Z(zm,E,L,Q)],(mpf('0.96'),mpf('3.0'),mpf('3.0')))
E,L,Q=sol
print(E,L,Q)
Ef,Lf,Qf=float(E),float(L),float(Q)
print(repr(Ef),repr(Lf),repr(Qf))
E,L,Q=mpf(Ef),mpf(Lf),mpf(Qf)
# roots of R with float params
D=lambda r: r*r-2*r+a*a
# R polynomial coefficients in r: expand numerically by sampling
import mpmath
cs=mpmath.taylor(lambda r:R(r,E,L,Q),0,4)
print('R coeffs',cs)
print('roots',polyroots(cs[::-1]))
# radial Mino period: 2∫ dr/sqrt(R) between rp ra
rts=sorted([x.real for x in polyroots(cs[::-1])])
r1,r2=rts[-1],rts[-2]
Lr=2*quad(lambda r:1/sqrt(R(r,E,L,Q)),[r2,r1])
print('Mino radial period',Lr, 'r range',r2,r1)
zr=polyroots([a*a*(1-E*E),0,-(Q+L*L+a*a*(1-E*E)),0,Q])
print('z roots',zr)
