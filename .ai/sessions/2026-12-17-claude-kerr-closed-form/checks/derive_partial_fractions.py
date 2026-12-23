from sympy import *
r,a,E,L,rp,rm=symbols('r a E L rp rm')
P=E*(r**2+a**2)-a*L
D=(r-rp)*(r-rm)
Tr=(r**2+a**2)*P/D
Pr=a*P/D
for name,f in [('Tr',Tr),('Pr',Pr)]:
    ap=apart(f,r)
    print(name)
    for t in Add.make_args(ap): print('  ',factor(t))
