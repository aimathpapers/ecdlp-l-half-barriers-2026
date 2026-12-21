P = 1000000007
N = 40

def ap(p):
    cnt = 1
    for xx in range(p):
        rhs = (xx**3 - xx**2 - 10*xx - 20) % p
        d = (4*rhs + 1) % p
        if d == 0:
            cnt += 1
        else:
            cnt += 2 if pow(d, (p-1)//2, p) == 1 else 0
    return p + 1 - cnt

import sympy as sp
def an(n):
    if n == 1: return 1
    fac = sp.factorint(n)
    res = 1
    for p, e in fac.items():
        a = ap(p)
        if e == 1:
            res *= a
        else:
            x0, x1 = 1, a
            for k in range(2, e+1):
                x0, x1 = x1, a*x1 - p*x0
            res *= x1
    return res

a = {n: an(n) % P for n in range(1, N+12)}

# offsets: index = order + OFF
OFF = 10
L = 3*N + 40
x = [0]*L
x2 = [0]*L
x3 = [0]*L
s = [0]*L
def idx(k): return k + OFF

x[idx(-2)] = 1
x[idx(-1)] = 2
# init x2, x3
for i in range(-2, 0):
    for j in range(-2, 0):
        x2[idx(i+j)] = (x2[idx(i+j)] + x[idx(i)]*x[idx(j)]) % P
for i in range(-4, 0):
    for j in range(-2, 0):
        x3[idx(i+j)] = (x3[idx(i+j)] + x2[idx(i)]*x[idx(j)]) % P

s[idx(-3)] = P - 2  # -2

def Rcoef(m):
    return (4*x3[idx(m)] - 4*x2[idx(m)] - 40*x[idx(m)] - (79 if m == 0 else 0)) % P

# s_{-2}
s[idx(-2)] = (Rcoef(-5) * pow(2*(P-2), P-2, P)) % P
# verify s_{-2} = -6
print("s_-2 =", s[idx(-2)] if s[idx(-2)] < P//2 else s[idx(-2)]-P)

for n in range(0, N+1):
    m = n - 4
    Rm0 = Rcoef(m)
    known = 0
    for i in range(-3, n-1):
        j = m - i
        if -3 <= j <= n-2:
            known = (known + s[idx(i)]*s[idx(j)]) % P
    base = ((Rm0 - known) * pow(2*(P-2), P-2, P)) % P
    rhs_known = 0
    for j in range(-3, n-1):
        k = n - j
        if k >= 1:
            rhs_known = (rhs_known + s[idx(j)]*a[k]) % P
    xn = ((base + rhs_known) * pow(n+3, P-2, P)) % P
    # add x_n and update x2, x3
    # snapshot old x2 (orders -4..n-2 maybe) before update
    oldx = [(j, x[idx(j)]) for j in range(-2, n)]
    oldx2 = [(k, x2[idx(k)]) for k in range(-4, 2*n-1) if x2[idx(k)]]
    x[idx(n)] = xn
    for j, v in oldx:
        x2[idx(n+j)] = (x2[idx(n+j)] + 2*xn*v) % P
    x2[idx(2*n)] = (x2[idx(2*n)] + xn*xn) % P
    for k, v in oldx2:
        x3[idx(n+k)] = (x3[idx(n+k)] + 3*xn*v) % P
    for j, v in oldx:
        x3[idx(2*n+j)] = (x3[idx(2*n+j)] + 3*xn*xn*v) % P
    x3[idx(3*n)] = (x3[idx(3*n)] + xn*xn*xn) % P
    s[idx(n-1)] = (base - 3*xn) % P

def show(v):
    return v if v < P//2 else v - P
print("x:", [show(x[idx(n)]) for n in range(0, 21)])
print("s:", [show(s[idx(n)]) for n in range(-3, 15)])
