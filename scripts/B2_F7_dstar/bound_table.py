import math

n = 259
sn = math.sqrt(n)
l2n = math.log2(n)
a = math.ceil(sn)
d = math.ceil(math.sqrt(4*n/math.ceil(l2n)))
g = math.ceil(a/d)
Arad = 2**math.ceil(n/(2*a))
B = Arad**2 + 1
Y = B**g
l2Y = g*math.log2(B)
s = 2*g*d + d
hp = g + 10

Hd = (d*(4*B)**2)//12
coeff_bits = 2*d*math.log2(1+2*math.sqrt(Hd))
LA = (Hd+1)*(coeff_bits + 0.5*math.log2(Hd+1))
Lw = hp*LA + hp*math.log2(hp)
C = 1 + math.ceil((1+Arad)*math.sqrt(Hd)/(B-1))
top = d*C*C
Qmax = max(Hd, top)

cD = 8; h = 40; E0 = 1000; cE = 10; E1 = cE*E0
k0_bits = cD*s
kh_bits = 2*(h+1) + cD*s + 2
D1_bits = math.log2(2*s) + 2*math.log2(E1) + kh_bits
log2_b = D1_bits + math.log2(2*hp) + 2
nprimes = math.log2(Lw/log2_b)

freq_h = hp*math.log2(8*hp)
freq_d = g*(1+math.log2(d))

U = 2*(Hd+1)
Bstar = s*math.log2(1+math.ceil(math.sqrt(U)))
P0 = 10 + 2*math.ceil(log2_b)
Pf = P0 + math.ceil(Bstar) + hp*math.ceil(log2_b) + 12
atab = hp+1
sumlogm = g*math.log2(Hd+1) + (hp-g)*max(math.log2(Hd+1), math.log2(top+1))
log2W = sumlogm + atab*math.ceil(log2_b) + 5*atab*Pf
log2Nf = 2*l2Y + freq_h + freq_d + log2_b
M = P0 + 8 + log2Nf + Bstar + log2W
A0 = 1 + math.sqrt(M + log2_b + d + 20)
Ji = math.ceil(A0 + 1 + math.log2(Y))
NG = d*math.log2(1+2*Ji)

R = M + Bstar + 20*d + 40
J = 8*R*R
l1 = 8*(M + Bstar + d*math.ceil(math.log2(8*J)) + 40)
A1 = 64*J + 4*l1
B0 = max(J, A1)
k = 0
while (0.6**k)*math.ceil(math.log2(2*B0)) > 1:
    k += 1
m = 2*d
rank = s + m + 2*m*k
cF = 6; cG = 2 + 2*cF
gauss = cG*rank
Wk = 2*(41**2.5)
Np = m*math.log2(2*(3**k)*math.ceil(24*(1+Wk)))

p = 70000
degDelta = D1_bits + math.log2(1+s*s)
side = degDelta + 2
grid = p*side
poly = 10*math.log2(Lw)

terms = [
 ("frequency polynomial overhead (8h')^{h'} and 2^g d^g", freq_h+freq_d, "eq. (J.1), §1.3"),
 ("frequency D_*: generator period b-1 and extra tables", log2_b, "§2.2, (B.5), (J.1)"),
 ("interval expansion N_G", NG, "Thm C.1, (C.3), §J.2"),
 ("auxiliary prime count", nprimes, "Lemma 2.1 proof, App. B"),
 ("nodes (at most D_*)", D1_bits, "Lemma 2.1 proof, §15"),
 ("short-box paths N_p", Np, "App. E"),
 ("Gaussian 2^{O(r)} at r=s+2d+4dk", gauss, "Thm C.1, App. E, F, G, H"),
 ("polynomial arithmetic factor L_w^{10}", poly, "App. I, J, §14.2"),
 ("workspace scan factor (same order as Gaussian)", gauss, "§J.3"),
 ("§23 numerical calls", D1_bits, "§23.5, §J.4"),
 ("additional balls radii", math.log2(Lw), "Lemma 2.1 statement"),
 ("§15 markings", D1_bits, "§15"),
 ("algebra rank (g0!)^s", s*math.log2(24), "§14.1"),
 ("number of monomials ≤ D_*", D1_bits, "§9, §15"),
 ("chart tuples 4^{4s}", s*4*2, "§14.1"),
 ("§15 specialization grid p*(deg bound)", grid, "§15"),
]
tot_core = sum(t[1] for t in terms[:-1])
tot_full = tot_core + grid
print(f"n={n} sqrt={sn:.4f} a={a} d={d} g={g} B={B} log2Y={l2Y:.3f} s={s}")
print(f"Hd={Hd} log2Hd={math.log2(Hd):.3f} LA={LA:.4g} log2LA={math.log2(LA):.3f} Lw={Lw:.4g} log2Lw={math.log2(Lw):.3f}")
print(f"C={C} Qmax={Qmax:.4g} D1_bits={D1_bits:.2f} log2b={log2_b:.2f} k={k} rank={rank} cF={cF} cG={cG}")
print(f"Bstar={Bstar:.1f} P0={P0} Pf={Pf} log2W={log2W:.1f} M={M:.1f} A0={A0:.1f} Ji={Ji} NG={NG:.2f}")
print(f"Wk={Wk:.1f} Np={Np:.2f} degDelta={degDelta:.2f} side={side:.2f} grid={grid:.0f}")
print()
print("| term | log2 (bits) | ratio to sqrt n | source |")
print("|---|---:|---:|---|")
for name, bits, src in terms:
    print(f"| {name} | {bits:.1f} | {bits/sn:.1f} | {src} |")
print(f"| **core total** | **{tot_core:.0f}** | **{tot_core/sn:.0f}** | |")
print(f"| **full total** | **{tot_full:.0f}** | **{tot_full/sn:.0f}** | |")
print()
print("log2 T at n=259: leading 108.09 + C*sqrt n")
print("core:", 108.09 + tot_core, "full:", 108.09 + tot_full)
print("threshold log2 D_* < 19.91; core bound", tot_core, "full bound", tot_full)
