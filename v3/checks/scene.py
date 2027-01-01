"""Exact two-scene checks for a common flat slice in 113a and 113b."""

from fractions import Fraction as Q
import json


def square(a, b):
    return sum((x-y)**2 for x, y in zip(a,b))


def ratio(seq):
    return [str(item) for item in seq]


z = (Q(0), Q(0))
x = (Q(2,3), Q(0))
y = (Q(2,3), Q(1,2))
r, s = Q(21,20), Q(7,5)
p = (-r, Q(0))
near = (-s*Q(20,29), -s*Q(21,29))
far = (-s*Q(7,25), -s*Q(24,25))
w = (Q(-33,20), Q(3,10))

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
assert square(z, x) == Q(2,3)**2 and square(z,y) == Q(5,6)**2
assert square(x,y) == Q(1,2)**2 and square(z,p) == r*r
assert square(z, near) == square(z,far) == s*s
assert all(square(v,z)<min(square(v, x), square(v,y)) for v in [p,near,far,w])
assert s*s < square(z, w)

out = dict(points={k:ratio(v) for k,v in zip(
    ("z","x","y","p","near","far","w"), (z,x,y,p,near,far,w))},
    squared_distances={k:str(square(i,j)) for k,i,j in (
        ("p-near", p,near), ("w-near", w,near), ("p-w", p,w), ("p-far", p,far))})
for d,a,c in ((2,Q(17,20),Q(3,4)),(3,Q(3,4),Q(33,50))):
    Y = min(c,(1+a-a*Q(3,4))/2)
    t = Q(3,4)-Y
    B = min(1/(2-2*c),(1-a*Q(2,3))/(1-a))

    def level(v):
        return max((v-Q(1,2))/c,(v-1)/a+Q(2,3))

    assert t>0 and 1 < r < s < B
    assert square(p,w)<level(r)**2<square(p,near)<level(s)**2<square(w,near)
    assert level(s)**2<square(p,far)
    assert min(Q(20,29),1) >= max((1+s*s-level(s)**2)/(2*s),1-level(s)**2/(2*s*s))
    assert Q(7,25)<1/(2*s)
    out[str(d)]=dict(t=str(t),B=str(B),early=str(level(r)),late=str(level(s)),
                     helper_kind="later test" if square(z,w)<B**2 else "free")
print(json.dumps(out, indent=2))
