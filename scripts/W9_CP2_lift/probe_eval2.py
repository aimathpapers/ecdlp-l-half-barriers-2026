import numpy as np, cmath, math, random
from exact_series import x_series_exact

def j_series_exact(N):
    # sigma_3, sigma_5
    s3 = [0]*(N+3); s5 = [0]*(N+3)
    for d in range(1, N+3):
        for m in range(d, N+3, d):
            s3[m] += d**3
            s5[m] += d**5
    E4 = [1] + [240*s3[n] for n in range(1, N+3)]
    E6 = [1] + [-504*s5[n] for n in range(1, N+3)]
    def mul(A,B,n):
        C=[0]*(n+1)
        for i,ai in enumerate(A[:n+1]):
            if ai:
                for j in range(min(len(B)-1,n-i)+1):
                    C[i+j] += ai*B[j]
        return C
    E42=mul(E4,E4,N+2); E43=mul(E42,E4,N+2); E62=mul(E6,E6,N+2)
    Delta=[(E43[i]-E62[i])//1728 for i in range(N+3)]
    # j = E43/Delta ; Delta = q*Dq
    Dq=[Delta[n+1] for n in range(N+2)]
    # exact division of E43 (constant 1) by Dq as formal power series with integer result
    invDq=[0]*(N+2); invDq[0]=1
    for n in range(1,N+2):
        tot=sum(Dq[k]*invDq[n-k] for k in range(1,n+1))
        invDq[n]=-tot
    J={}
    for n in range(-1,N+1):
        m=n+1
        J[n]=sum(E43[k]*invDq[m-k] for k in range(0,m+1))
    return J

N = 110
x, y, ni, niy = x_series_exact(N)
J = j_series_exact(N)
print("x nonint", ni[:5], "y nonint", niy[:5])

def eval_series(coeffs, q, N):
    # coeffs dict order->int, orders >= -3
    return sum(c * (q**n) for n, c in coeffs.items() if n <= N)

random.seed(1)
D, mu = 16, 12
nmon = (D+1)*mu
M = 520
Z = []
for _ in range(M):
    yy = 0.55 + 0.5*random.random()
    xx = random.random()
    z = complex(xx, yy)
    q = cmath.exp(2j*math.pi*z)
    j1 = eval_series(J, q, N)
    j2 = eval_series(J, q**11, N)  # j(q^11): sum J[k] q^{11k}
    xc = eval_series(x, q, N)
    J1 = q*j1
    J2 = (q**11)*j2
    X = (q**2)*xc
    Z.append((J1,J2,X))
# build matrix
cols = []
for i in range(D+1):
    for b in range(mu):
        cols.append((i,b,'A'))
        cols.append((i,b,'B'))
mat = np.zeros((M, 2*nmon), dtype=np.complex128)
for r,(J1,J2,X) in enumerate(Z):
    t=0
    for i in range(D+1):
        for b in range(mu):
            val = (J1**i)*(J2**b)
            mat[r,t] = val
            mat[r, nmon+t] = X*val
            t+=1
# rank via SVD
s = np.linalg.svd(mat, compute_uv=False)
print("singular values max/min", s[0], s[-1])
tol = s[0]*1e-9
print("rank at tol", np.sum(s > tol), "of", 2*nmon)
print("smallest 10:", s[-10:])
