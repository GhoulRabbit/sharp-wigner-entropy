"""Certified finite parts of the Airy example. Python 3, python-flint 0.9."""
from flint import acb, arb, ctx
ctx.prec=192
I=acb(0,1)
pi=arb.pi()
# A_1(x)=1/3-integral from 0 to x of Ai.
def A1(x):
    a,c,*_=arb(0).airy()
    # 0F1 Airy Taylor series integrated term by term
    def one(idx,val):
        f=val*x**(idx+1)/(idx+1)
        v=f
        for k in range(idx,idx+3*60,3):
            f*=x**3*(k+1)/((k+3)*(k+2)*(k+4))
            v+=f
        assert 0<=x<=3 and abs(f)<arb('1e-120')
        return v+arb(0,'1e-120')
    return arb(1)/3-one(0,a)-one(1,c)

y=-arb(14)/5
u,v,*_=y.airy()
w,r,*_=arb(-1).airy()
print('Ai(-2), Ai(-4), Ai(1) primitive',arb(-2).airy_ai(),arb(-4).airy_ai(),A1(arb(1)))
print('Sonin(-1)',w*w+r*r)
print('Tangent',u+20*A1(y+5),v-20*(y+5).airy_ai())
assert u<arb('-.29')
assert arb(-2).airy_ai()>0 and arb(-4).airy_ai()<0
assert A1(arb(1))>arb('.09')
assert w*w+r*r<arb('.30')
assert u+20*A1(y+5)>arb('.0006')
assert abs(v-20*(y+5).airy_ai())<arb('.00001')
L=arb(33)/16
b=1/(2*L.sqrt())
a=b/L
d=5*b
eps=20/(20+L*(5*L).exp())
cost=eps*(d*d+2*a*d+2*a*a)
print('a,d,eps',a,d,eps)
print('second moment penalty',cost)
def cert(N,M=36):
    assert N>0 and M>=36
    coeff=[]
    gauss=[]
    for k in range(1,M+1):
        s=k*pi/6
        h=2*(-s*s/4).exp()*(arb(k)/N).sinc_pi()
        gauss.append(h)
        coeff.append(h*(I*a*s**3/12).exp()*(1-eps+eps*(I*d*s).exp()/(1-I*a*s)))
    def p(j):
        z=(acb(arb(N-2*j-1)/N)).exp_pi_i()
        u=acb(0)
        v=acb(0)
        for c,h in zip(coeff[::-1],gauss[::-1]):
            u=(u+c)*z
            v=(v+h)*z
        tail=arb(0,'1e-39')
        return (1+u.real+tail)/N,(1+v.real+tail)/N
    total=arb(0)
    mass=arb(0)
    for j in range(N):
        x,y=p(j)
        assert min(x,y)>0
        total+=x*(x/y).log()
        mass+=x
    assert mass.contains(1)
    print(N,'binned KL and gap',total,total-cost)
    return total-cost
def check_airy():
    assert cost<arb('.001184')
    result=cert(480)
    assert arb('.00506780')<result+cost<arb('.00506782')
    assert result>arb('.00388')
    print('Airy certificate passed')
"""Additional checks of rational thresholds and exact finite identities."""
from fractions import Fraction as Q
from math import factorial
from itertools import permutations, product

def check_constants():
    # For 0 < x < 1, first 24 terms give a lower bound on -log x.
    def phi_low(x):
        r=(1-x)/(1+x)
        return x*(x-1+2*sum(r**(2*j+1)/(2*j+1) for j in range(24)))
    assert all(phi_low(x)>Q(8,125) for x in [Q(1,40), Q(1,2)])
    assert phi_low(Q('0.586'))>Q('0.586')**2/5
    assert all(phi_low(x)>Q(1,20) for x in map(Q,['0.02','0.025','0.586','0.591']))
    assert (Q('.586')-Q('.02'))**2>Q(8,25)
    assert (Q('.591')-Q('.025'))**2>Q(8,25)

    l=Q('.8433')
    el=1-l
    e_hi=sum(Q(1,factorial(n)) for n in range(14))+2*Q(1,factorial(14))
    assert 4/e_hi-1>(2*l-1)**2
    assert Q('.7071')**2<Q(1,2)<Q('.7072')**2
    assert (Q('.5')+el**2)/l**2<Q('.738')
    assert (Q('.5')+Q('.14')**2)/Q('.86')**2<Q('.7071')
    assert l*l>Q('.711') and el**2<Q('.025')
    assert el*(2*l-1)<Q('.108') and Q('.72')**2<Q('.519')
    assert 2*Q('.738')*(1-Q('.738')**2)>Q('.67')
    assert Q('.738')+Q('.7072')<Q('1.446') and Q('.738')-Q('.7071')<Q('.031')
    lower0=Q('.5')+Q('.67')*(Q('.711')*Q('.7071')-Q('.5'))/Q('.025')
    lower1=(Q('.67')*Q('.711')-Q('2.738')*Q('.108')*Q('1.446'))/Q('.025')
    assert lower0>Q('.573') and lower1>Q('1.95')
    def high(u):return ((Q('.525')+Q('.519')*Q('1.446')*u)/Q('.711'))**2
    # convex quadratic minus line
    assert high(0)<Q('.546') and high(Q('.031'))<Q('.546')+Q('1.68')*Q('.031')
    print('Rational scalar and halving thresholds passed.')

    eta=Q('0.0000000008')
    delta=Q('.001')
    assert el**2+2*delta+2*eta<Q('.17')**2
    assert (eta+Q('.17')*delta)/(l-Q('.17'))<delta
    assert (1-2*delta/l)**2/(1+(el/l)**2)>Q('.96')
    assert Q('.97')**2<Q('.96')
    assert l*l*Q('.97')-el*el>Q('.5')
    assert 3*(1-Q('.97')**2)/Q('.97')**2<Q(1,4)
    assert Q(49,128)<Q(25,64)<Q(2,5)
    assert all(t*t+Q(9,5)*(1-t)**2<=Q('.712')<2/e_hi for t in (Q('.5'),Q('.8')))
    from flint import arb
    assert -(7*(arb(7)/8).log()+(arb(9)/40).log())/8>arb('.30329')
    assert 1-arb(2).log()-arb('.00388')<arb('.30298')
    first=(-arb(37)**2*pi*pi/144).exp()
    ratio=(-arb(75)*pi*pi/144).exp()
    assert 2*first/(1-ratio)<arb('1e-39')
    print('Localization, dominant profile and Fourier-tail thresholds passed.')

def check_labels():
    labels=[-5,-4,-2,-1,0,1,2,3,5]
    used=set()
    for j,k in permutations(labels,2):
        freq=(j-k,j*j-k*k)
        assert freq not in used
        used.add(freq)
        i=Q(j+k,2)
        assert freq[1]==2*i*(j-k)
        assert Q(4,(j-k)**2)==1/(i-k)**2==1/(j-i)**2
    print(len(used),'distinct ordered character frequencies and half-displacement identities.')
    # Arbitrary nonnegative masses on seven labels. The bound min(p_j p_k,p_i^2)
    # tests the integrated reindexing step without constructing an operator.
    checks=0
    for masses in product(range(4),repeat=7):
        p=dict(enumerate(masses))
        J=V=Q(0)
        for j,k in permutations(range(7),2):
            J+=Q(p[j]*p[k],(j-k)**2)
            V+=Q(min(p[j]*p[k],p.get(Q(j+k,2),0)**2),(j-k)**2)
        assert 4*V<=J
        checks+=1
    print(checks,'finite mass tables passed the integrated reindexing inequality.')

if __name__=='__main__':
    check_airy()
    check_constants()
    check_labels()
