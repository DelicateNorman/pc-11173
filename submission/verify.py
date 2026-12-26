"""Exact symbolic certificate for all polynomial and sign tests in the paper."""
import sympy as s
from fractions import Fraction as F

m,g,t,v,y,h,n=s.symbols("m g t v y h n")
k=m-1
x=2*(m-g)/(m*k)
D=1+(m+1)*x/2
z=(2+x)*(2-k*x)/(2-(m-3)*x)
alpha=2*x/(2-(m-3)*x)
r=m*k/2
d=m*n
N=(m*m-1)*n
U=m/N
kappa=2*x*(2+x)/(2-(m-2)*x)
gamma=(2-k*x)/(2*(2-(m-2)*x))


def check(yes):
    if not yes:
        raise ValueError("failed identity or sign")


def zero(expr):
    check(s.cancel(expr)==0)


def positive(poly, var=v):
    p=s.Poly(s.cancel(poly),var)
    check(all(c.is_Integer and c>0 for c in p.all_coeffs()))
    return p.degree()


def shift(poly):
    return positive(s.cancel(poly).subs(m,64+v))


def check_pair(candidate):
    zero((2-x)-candidate-(m-2)*alpha*x)
    zero(2*alpha-2*x-(m-3)*alpha*x)
    rhs=2*(2+x)
    # Schur expression prior to subtracting the equality case
    zero(candidate**2+2*x*candidate+k*x*x+x*(candidate+k*x)**2/(2-(m-2)*x)-rhs)
    zero((1-gamma)*candidate-(2+x)*(2-k*x)/(2*(2-(m-2)*x)))
    zero(kappa-4*x/(2-(m-2)*x)-2*x*x/(2-(m-2)*x))


check_pair(z)
zero(d*(1+x)-(2+x)**2/(4*U)-g*D*n/m**2)
for parity in [0,1]:
    x0=2/k
    h0=(k*n+parity)/2
    S=d+h0*x0
    zero((d+h0*x0*(2+x0))/S**2-U*(1-parity/(N+1)**2))
for bound,mm in [(F(1),F(7)),(F(1,8),F(64))]:
    kk=mm-1
    loss=2*(1+3/kk)/(1-1/mm**2)**2 * (
        (1+1/(4*mm*(mm**2-1)))/(4*mm)+(1+1/mm**2)/kk)
    check(loss<bound)
print("Schur root, diagonal bound, continuous comparison and parity verified")

R0=(x+z*z/g+g/(4*k))/D
q=s.cancel((4/m+m/(4*k)-R0.subs(g,m*y/(1+y)))*
           (2*m*k*(k*y+2*m)*(k*y+2)**2))
zero(q-(k**2*(m**3-4*m**2+36*m-32)*y**2
     -4*k*(m**3-14*m**2+4*m+8)*y+4*m*(m**2+12*m-12)))
zero(s.discriminant(q,y)+64*(m-2)**2*k**3*(3*m-2)**2)
print("coarse threshold quadratic and discriminant verified")

b0=s.Rational(1,4)+s.Rational(5,4)/m
factor=((m-3)*g+2*m)**2*(2*m*m-(m+1)*g)
H=s.cancel((b0-R0)*4*m*k*factor)


def interval(poly,a,b):
    p=s.Poly(s.cancel(poly),g,m)
    check(p.degree(g)<=3 and p.degree(m)<=6)
    Q=s.Poly(sum(c*(a+b*t)**i*(1+t)**(3-i)*(64+v)**j
                 for (i,j),c in p.terms()),t,v)
    co=[Q.nth(i,j) for i in range(4) for j in range(7)]
    check(all(i.is_Integer and i>0 for i in co))
    return min(co)


for a,b,least in [(0,1,2),(4,32,8)]:
    check(interval(H,a,b)==least)
    print("H interval",a,b,"28 coefficients strictly positive, minimum",least)
check(F(1,8)+F(1,10)<F(1,4))
check(F(1,5)+(4-F(63,25))/32<F(1,4))

# Rational monotone estimates used on [1,2] and [2,4].
for a,b in [(F(1),F(2)),(F(2),F(4))]:
    xl=F(2,63)
    pl=b/62
    zl=2*a/(2+a)
    al=2*(1-b/64)/(2+b)
    kl=4*(1-b/64)/(1+b)
    ql=pl+xl/al**2
    test=ql/zl+(ql+pl)/kl
    check(test<1)
    print("inner interval",a,b,"sufficient expression",test)

R1=z*(z+x)/(g*D)
P3=s.cancel((b0+s.Rational(15,8)/m**2-R1)*8*m*m*factor)
c=2+6/m
pp=s.Poly(P3,g)
check(pp.degree()==3)
zero(pp.LC()-(-2*m**5+29*m**3-37*m**2-7*m-135))
shift(-pp.LC())
A=P3.subs(g,c)
B=s.diff(P3,g).subs(g,c)
C=s.diff(P3,g,2).subs(g,4)/2
deg=[shift(C),shift(m**4*(4*A*C-B**2))]
lower=s.cancel((R1.subs(g,c)-b0-s.Rational(13,8)/m**2)
               *8*m**2*(2*m**2-9)**2*(m**3-m**2-4*m-3))
deg.append(shift(lower))
print("positive shifted coefficient tests, degrees",deg)
check(deg==[6,14,7])

for bad in [lambda:check_pair(z+x),lambda:check_pair(z-1),
            lambda:interval(H-10*m**6,0,1),
            lambda:shift(-C),lambda:shift(lower-10*m**7)]:
    try:
        bad()
    except ValueError:
        continue
    raise RuntimeError("altered claim accepted")
print("five altered formulas or certificates rejected")

# New homogeneous comparison and the grouped-tail coefficient.
rho,aa,bb,tt=s.symbols("rho aa bb tt")
zero((8-4*rho+2/(1-rho/2))-10+2*rho*(3-2*rho)/(2-rho))
# (15) equality at B=2sqrt(2)/(1-sqrt(5A)).
zero((16/bb+(2-10*aa)*bb-8*s.sqrt(2)).subs(
    {aa:tt**2/5,bb:2*s.sqrt(2)/(1-tt)}))
# Convex interpolation joining the tangent and ordered-entry tests.
z1,w,eta=s.symbols("z1 w eta")
slope,z=s.symbols("slope z")
theta=slope/(slope+z+z1)
zero((1-theta)*slope*w+theta*(z*eta-z1*w)-theta*z*(w+eta))
print("aspect comparison, tail coefficient and tightened Schur weights verified")
