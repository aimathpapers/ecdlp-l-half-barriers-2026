from fractions import Fraction as Fr
# x and s from recurrence
x = {-2:1, -1:2, 0:4, 1:5, 2:8, 3:1, 4:7, 5:-11, 6:10}
s = {-3:-2, -2:-6, -1:-14, 0:-25, 1:-34, 2:-52, 3:-38, 4:-74, 5:30, 6:32}
def conv(A,B,lo,hi):
    C={}
    for i,ai in A.items():
        for j,bj in B.items():
            if lo<=i+j<=hi: C[i+j]=C.get(i+j,Fr(0))+ai*bj
    return C
x2=conv(x,x,-4,12); x3=conv(x2,x,-6,12)
for m in range(-6,5):
    R = 4*x3.get(m,0)-4*x2.get(m,0)-40*x.get(m,0)-(79 if m==0 else 0)
    ss = sum(s[i]*s[j] for i in s for j in s if i+j==m)
    print(m, R, ss, R-ss)
