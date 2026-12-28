"""Distant parameter region for PC-91106, integer and rational comparisons."""
from fractions import Fraction as F

SCALE=10**9
L=128
mom=(0,F(4),F(178,100),F(143,100))

def ceiling_root(power, value):
    # Newton descent to the integer upper bound in units of SCALE**-1.
    n=(value.numerator*SCALE**power-1)//value.denominator+1
    x=1<<((n.bit_length()+power-1)//power)
    while True:
        y=((power-1)*x+n//(x**(power-1)))//power
        if y>=x: break
        x=y
    return x+(x**power<n)

def min_norm(left,right):
    return max(0,left,-right)

def cost(l,h,b,g,w,depth):
    b0,b1=b
    g0,g1=g
    w0,w1=w
    c0=min_norm(l**4+min(b0*l*l,b0*h*h)+min(g0*l,g0*h)-w1,
                h**4+max(b1*l*l,b1*h*h)+max(g1*l,g1*h)-w0)
    c1=min_norm(4*l**3+2*min(b0*l,b0*h)+g0,
                4*h**3+2*max(b1*l,b1*h)+g1)
    c2=min_norm(6*l*l+b0,6*h*h+b1)
    options=[]
    if c0>0:
        options.append(ceiling_root(3,(F(32,5)*(h-l)/c0**2)**3*h**7/L**14))
    if not options or options[0]>100:
        for m,c in enumerate((c1,c2,4*l),start=1):
            if c>0:
                value=2**(6*m-3)*mom[m]**(3*m)*h**4/(L**(8-2*m)*c**3*l**m)
                options.append(ceiling_root(3*m,value))
    v=min(options)
    if depth==0 or v<=100: return v
    middle=(l+h)/2
    left=cost(l,middle,b,g,w,depth-1)
    if left>=v: return v
    return min(v,left+cost(middle,h,b,g,w,depth-1))

def compact(b,g,w,depth):
    return sum(cost(F(3,2**(k+1)),F(3,2**k),b,gs,w,depth)
         for gs in [g,(-g[1],-g[0])] for k in range(0,40))

if __name__=='__main__':
    unit=(0,1)
    signed=(-1,1)
    fixed=(1,1)
    boxes=[(fixed,unit,unit),((-1,-1),(0,F(1,2)),unit),
           ((-1,-1),(F(1,2),1),unit),(signed,fixed,unit),(signed,unit,fixed)]
    for box in boxes:
        result=compact(*box,7)
        print(box,result,flush=True)
        if result>=1887*SCALE//1000:
            raise ArithmeticError("Bound exceeded")
