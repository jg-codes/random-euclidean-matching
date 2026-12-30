"""Small arithmetic regression checks, run with python3 test_triples.py."""
import best as b

b.constants()
U=b.U
for i in list(range(1000))+[2**64, 10**120]:
    for j in [i**3, i**3+1, (i+1)**3-1]:
        k=b.cubert(j)
        b.need(k**3<=j<(k+1)**3)
b.need(b.acoslo(U)==0)
b.need(b.PL//2-2*b.A_STEP<=b.acoslo(0)<=b.PH//2)
b.need(b.cap(-U)==U and b.cap(U)==0)
b.need(b.overlap(U,U,U,3)==5*U//16)
b.need(39090000<=b.overlap(U,U,U,2)<=39100300)
for d in (2,3):
    b.need(b.radii(U,0,d)==(U,U))
    b.need(b.overlap(U,2*U,U,d)==U)
    b.need(b.overlap(U,2*U,3*U,d)==0)
    for i in range(1,1000):
        s,t=U+i*700000,i*500000
        x,z=b.radii(s,t,d)
        b.need(s<=x and s<=z)
        for X,Z in [b.radii(s+1,t,d),b.radii(s,t+1,d)]:
            b.need(x<=X and z<=Z)
print("Arithmetic checks passed.")
