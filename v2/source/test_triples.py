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
    b.need(b.overlap(U,2*U,U,d)==U)
    b.need(b.overlap(U,2*U,3*U,d)==0)
print("Arithmetic checks passed.")
