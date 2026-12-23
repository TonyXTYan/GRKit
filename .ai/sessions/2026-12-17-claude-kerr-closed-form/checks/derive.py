from mpmath import mp, mpf, sqrt, ellipfun, elliprf, elliprj, elliprd, elliprc, quad, polyroots, odefun, ellipk, pi, floor, nint
mp.dps = 40
# R_J duplication coefficient test
x,y,z,p = mpf('0.3'),mpf('1.7'),mpf('2.2'),mpf('0.9')
lam = sqrt(x)*sqrt(y)+sqrt(y)*sqrt(z)+sqrt(z)*sqrt(x)
al = p*(sqrt(x)+sqrt(y)+sqrt(z))+sqrt(x*y*z); be = sqrt(p)*(p+lam)
lhs = elliprj(x,y,z,p); rest = 2*elliprj(x+lam,y+lam,z+lam,p+lam)
print('RJ coef', (lhs-rest)/elliprc(al**2,be**2))
# V2 formula
def sn_cn_dn(u,m): return ellipfun('sn',u,m),ellipfun('cn',u,m),ellipfun('dn',u,m)
def reduce(u,m):
    K=ellipk(m); j=nint(u/(2*K)); return j, u-2*K*j, K
def Pi_u(n,u,m):
    j,up,K=reduce(u,m); s=ellipfun('sn',up,m)
    Pic = elliprf(0,1-m,1)+n/3*elliprj(0,1-m,1,1-n)
    return 2*j*Pic + s*elliprf(1-s*s,1-m*s*s,1)+n/3*s**3*elliprj(1-s*s,1-m*s*s,1,1-n*s*s)
def E_u(u,m):
    j,up,K=reduce(u,m); s=ellipfun('sn',up,m)
    Ec = elliprf(0,1-m,1)-m/3*elliprd(0,1-m,1)
    return 2*j*Ec + s*elliprf(1-s*s,1-m*s*s,1)-m/3*s**3*elliprd(1-s*s,1-m*s*s,1)
def V2_u(n,u,m):
    s,c,d=sn_cn_dn(u,m)
    return (n*E_u(u,m)+(m-n)*u+(2*n*m+2*n-n*n-3*m)*Pi_u(n,u,m)-n**2*s*c*d/(1-n*s*s))/(2*(n-1)*(m-n))
m=mpf('0.37'); n=mpf('0.6'); u=mpf('5.3')
print('Pi', Pi_u(n,u,m)-quad(lambda t:1/(1-n*ellipfun('sn',t,m)**2),[0,1,2,3,4,5,u]))
print('E ', E_u(u,m)-quad(lambda t:ellipfun('dn',t,m)**2,[0,1,2,3,4,5,u]))
print('V2', V2_u(n,u,m)-quad(lambda t:1/(1-n*ellipfun('sn',t,m)**2)**2,[0,1,2,3,4,5,u]))
n=mpf('-0.8')
print('V2neg', V2_u(n,u,m)-quad(lambda t:1/(1-n*ellipfun('sn',t,m)**2)**2,[0,1,2,3,4,5,u]))

# orbit
a=mpf(0.9); E=mpf(0.9416437460366555); L=mpf(2.6986351151957764); Q=mpf(2.4504885070714595)
def R(r):
    D=r*r-2*r+a*a; P=E*(r*r+a*a)-a*L
    return P*P-D*(r*r+(L-a*E)**2+Q)
cs=[(E*E-1), 2, a*a*(E*E-1)-L*L-Q, 2*((L-a*E)**2+Q), -a*a*Q]
import mpmath
print('coef check', R(mpf('3.3'))-mpmath.polyval(cs,mpf('3.3')))
rts=sorted([t.real for t in polyroots(cs,maxsteps=200,extraprec=200)],reverse=True)
r1,r2,r3,r4=rts; print('roots',[mpmath.nstr(t,20) for t in rts])
beta=a*a*(1-E*E); C=Q+L*L+beta
um=2*Q/(C+sqrt(C*C-4*beta*Q)); up_=Q/(beta*um); zm,zp=sqrt(um),sqrt(up_)
rpl=1+sqrt(1-a*a); rmi=1-sqrt(1-a*a)
kap=sqrt((1-E*E)*(r1-r3)*(r2-r4))/2; mr=(r1-r2)*(r3-r4)/((r1-r3)*(r2-r4)); hr=(r1-r2)/(r1-r3)
mz=um/up_; sz=sqrt(beta)*zp
def P_(r): return E*(r*r+a*a)-a*L
Ap=2*rpl*P_(rpl)/(rpl-rmi); Am=-2*rmi*P_(rmi)/(rpl-rmi)
Bp=a*P_(rpl)/(rpl-rmi); Bm=-a*P_(rmi)/(rpl-rmi)
def J(h,u):
    nh=(r3-h)*hr/(r2-h)
    return ((hr/nh)*u+(1-hr/nh)*Pi_u(nh,u,mr))/(r2-h)
def closed(lam):
    ur=kap*lam; uz=sz*lam
    s=ellipfun('sn',ur,mr)**2
    r=r3+(r2-r3)/(1-hr*s)
    z=zm*ellipfun('sn',uz,mz)
    Pi=Pi_u(hr,ur,mr)
    I1=r3*ur+(r2-r3)*Pi
    I2=r3**2*ur+2*r3*(r2-r3)*Pi+(r2-r3)**2*V2_u(hr,ur,mr)
    t=(E*I2+2*E*I1+4*E*ur+Ap*J(rpl,ur)+Am*J(rmi,ur))/kap + a*a*E*um*(uz-E_u(uz,mz))/mz/sz
    ph=(Bp*J(rpl,ur)+Bm*J(rmi,ur))/kap + L*Pi_u(um,uz,mz)/sz
    return r,z,t,ph
# ODE oracle: second order, start at r2 (true periapsis), z=0, pz = sqrt(Q)
def dR(r):
    return mpmath.diff(R,r)
def Zf(z): return Q-z*z*C+beta*z**4
def rhs(lam,y):
    r,z,t,ph,pr,pz=y
    D=r*r-2*r+a*a; s2=1-z*z; P=P_(r)
    return [pr,pz,(r*r+a*a)*P/D-a*a*E*s2+a*L, a*P/D-a*E+L/s2,
            mpmath.polyval([4*cs[0],3*cs[1],2*cs[2],cs[3]],r)/2,
            (4*beta*z**3-2*C*z)/2]
f=odefun(rhs,0,[r2,mpf(0),mpf(0),mpf(0),mpf(0),sqrt(Q)])
for lam in [mpf('0.7'),mpf('2.0'),mpf('4.1'),mpf('6.3')]:
    c=closed(lam); o=f(lam)
    print(float(lam),[mpmath.nstr(c[i]-o[i],5) for i in range(4)], mpmath.nstr(c[2],12), mpmath.nstr(c[3],12))
