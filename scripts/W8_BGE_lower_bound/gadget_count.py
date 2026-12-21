#!/usr/bin/env python3
"""
gadget_count.py -- coordinate counts for the one-coordinate CCZ gadget
applied to the Bu-Koh/Montanaro circuit, using the same crude constants as
F3 check.py part 4.

F3 check.py part 4 (n variables, m=n clauses, s=3m gates):
  qubits = n + 1 + 3*s
  toff   = 3*s
  H      = 2*(n+1) + 2*toff
  N1     = H + qubits
  H2     = 2*qubits + 3*toff
  N2     = H2 - qubits
With the CCZ gadget (one 4-valued coordinate per CCZ, no H/CS gadget):
  d_gadget = qubits + toff
"""

def main():
    print(f"{'n':>6} {'qubits':>8} {'toff':>8} {'N1':>8} {'N2':>8} {'N2/n':>7} {'d_gad':>8} {'d_gad/n':>8}")
    for n in [64, 256, 1024, 4096]:
        m = n
        s = 3 * m
        qubits = n + 1 + 3 * s
        toff = 3 * s
        H = 2 * (n + 1) + 2 * toff
        N1 = H + qubits
        H2 = 2 * qubits + 3 * toff
        N2 = H2 - qubits
        d_gad = qubits + toff
        print(f"{n:6d} {qubits:8d} {toff:8d} {N1:8d} {N2:8d} {N2/n:7.2f} {d_gad:8d} {d_gad/n:8.2f}")

if __name__ == "__main__":
    main()
