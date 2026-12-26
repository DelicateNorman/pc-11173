"""Independent exact discrete tests. Only Python standard library is used."""
from fractions import Fraction as F
from math import isqrt
from random import Random


def check(ok):
    if not ok:
        raise ValueError("failed witness")


def purity(m,n,h,x,z):
    # Direct sum over one singleton and two repeated values.
    a=1+x+z
    b=1+x
    c=m*n-h
    return (a*a+(h-1)*b*b+c)/(a+(h-1)*b+c)**2


def example(m):
    r=m*(m-1)//2
    n=(m*m+5*m+7)//4
    x=(m-2-F(6,m))/r
    # Solve the null-vector equations in the other order.
    alpha=2*x/(2-(m-3)*x)
    z=2-x*(1+(m-2)*alpha)
    U=F(m,n*(m*m-1))
    h=round(((2+x)/(2*U)-m*n-z)/x)
    return m,n,h,x,z,alpha


def validate(m,n,h,x,z,alpha):
    check(m>=64 and n==(m*m+5*m+7)//4)
    check(m*(m-1)//2<=h<=m*n-m*(m+1)//2)
    check(x>0 and z>0 and 0<alpha<1)
    check(2-(x+z)-(m-2)*x*alpha==0)
    check((2-(m-3)*x)*alpha-2*x==0)
    # The congruence by diag(1,1,alpha,...,alpha) gives a weighted Laplacian.
    Fstar=purity(m,n,h,x,z)
    U=F(m,n*(m*m-1))
    check(Fstar>U)
    return Fstar-U


gaps=[]
for m in list(range(64,2064))+[10000,10**6+3,10**12+2]:
    gaps.append(validate(*example(m)))
print("boundary witnesses tested by direct purity and Laplacian equations",len(gaps))
print("positive m=64 margin over the continuous bound",gaps[0])
for pos in [1,2,3,4,5]:
    z=list(example(64))
    z[pos]=z[pos]+1 if pos!=2 else 1
    try:
        validate(*z)
    except ValueError:
        continue
    raise RuntimeError("a changed witness was accepted")
print("rejected five changed witnesses")

# For both parities recompute the central split by direct integer search.
for m in range(7,36):
    x=F(2,m-1)
    for n in [m,m+1,4*m,4*m+1]:
        V=[purity(m,n,h,x,0) for h in range(m*n+1)]
        h0=((m-1)*n+1)//2
        check(V.count(max(V))==1 and V[h0]==max(V))
print("central multiplicity and uniqueness on 116 integer grids")

# Build spectra with head and tail perturbations. Each new list is a
# convex combination in unnormalized coordinates of three lists.
# The first component lies on the single-spike boundary. The second
# has one tail loss saturating the diagonal rank-one test. The third
# distributes small losses with total at most half the all-ones
# eigenvalue of the base matrix, which ensures feasibility.
rng=Random(7789)
for m in [7,8,16,32,64,100]:
    k=m-1
    r=m*k//2
    s=r+m
    n=15*m
    d=m*n
    for i in range(20):
        g=F(rng.randrange(1,1000*m),1000)
        x=(m-g)/r
        al=2*x/(2-(m-3)*x)
        top=2-x-(m-2)*x*al
        bot=(2+x)*(2-k*x)/(2*(2-(m-2)*x))
        q1=F(rng.randrange(101),100)
        q2=(1-q1)*F(rng.randrange(101),100)
        q3=1-q1-q2
        u0=sorted([rng.randrange(100) for j in range(r-1)],reverse=True)+[0]* (s-r+1)
        f0=sorted([rng.randrange(100) for j in range(s-1)],reverse=True)+[0]
        scale=q3*(2-k*x)/(2*(sum(u0)+sum(f0)+1))
        u=[scale*t for t in u0]
        f=[scale*t for t in f0]
        u[0]+=top*q1
        f[0]+=bot*q2
        z=[a+b for a,b in zip(u,f)]
        T=sum(z)
        Q=sum(a*a+b*b for a,b in zip(u,f))
        Z=sum(z[:k])
        C=sum(t*t for t in z[:k])
        eta=top-z[0]
        check(T<=g and eta>=0)
        if g>=1:
            a=-((-g)//2)
            b=m-a
            J=[sum(z[j*b:(j+1)*b]) for j in range(a)]
            bound=4*(1-x*(b-1)/2)
            check(sum(t*t for t in J)<=b*bound)
            check(sum(t*t for t in z[k:])<=bound+g*g/(a*b))
        bs=x/(2-(m-2)*x)*(1+Z/(2+x))
        slope=2*x*(1+(top+k*x)/(2-(m-2)*x))
        theta=slope/(slope+z[0]+top)
        rhs=((theta*top-g/(m-2))*(Z-z[0])+
             2*(2+x)*(1-theta)*min(1,bs)**2*(T-Z)+2*u[0]*f[0])
        check(top*top-Q>=rhs)
        h=rng.randrange(r,d-s+1)
        S=d+h*x+sum(u)-sum(f)
        Sstar=d+h*x+top
        qsum=(d+h*x*(2+x)+2*(1+x)*sum(u)-2*sum(f)+Q)
        P=qsum/S**2
        Ps=purity(m,n,h,x,top)
        check((Ps-P)*S**2==top**2-Q+x*(top-T)+(Ps*(S+Sstar)-2-x)*(S-Sstar))
print("120 exact mixed-deviation checks including both parity types")

# Integer boundary cases and the threshold in (15).
for c in [14,15,16,32,100]:
    # 8/(sqrt(c)-sqrt(5))^2 < 4 iff c>7 and (c-7)^2>40.
    check(c>7 and (c-7)**2>40)
check((13-7)**2<40)
print("aspect threshold strictly between 13 and 14")
