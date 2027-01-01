"""Upper bound for mean auxiliary witness angle in turns, on one x interval."""
from flint import arb as A

def mean_turn(d,b,W,n=256):
    result=A(0)
    for k in range(n):
        t=1+b*k/n
        T=1+b*(k+1)/n
        cosine=(1+t*t-b*b)/(2*t)
        D=cosine.acos()
        if d==2:
            result+=(T*T-t*t)*D**2/(2*A.pi())
        else:
            result+=(T**3-t**3)*((1-cosine*cosine).sqrt()-cosine*D)/2
    return result/(2*A.pi()*W)
