from sympy import *
S,n,m,A,B,C,D=symbols('S n m A B C D')
gp=1-2*S-2*m*S+3*m*S**2
fp=gp/(1-n*S)+2*n*S*(1-S)*(1-m*S)/(1-n*S)**2
expr=together(fp-(A+B*(1-m*S)+C/(1-n*S)+D/(1-n*S)**2))
num=Poly(numer(expr),S)
sol=solve(num.coeffs(),[A,B,C,D],dict=True)[0]
for k,v in sol.items(): print(k,'=',factor(v))
