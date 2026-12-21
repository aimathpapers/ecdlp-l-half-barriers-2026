import numpy as np, itertools

def mat_CS(c,t,phase=1j):
    M=np.eye(8,dtype=complex)
    # qubit indices 0,1,2; basis index = 4*b0+2*b1+b2
    for a in range(2):
        for b in range(2):
            for c2 in range(2):
                bits=[a,b,c2]
                if bits[c]==1 and bits[t]==1:
                    idx=4*a+2*b+c2
                    M[idx,idx]=phase
    return M

def CNOT(c,t):
    M=np.zeros((8,8),dtype=complex)
    for a in range(2):
        for b in range(2):
            for c2 in range(2):
                bits=[a,b,c2]
                bits[t]^=bits[c]
                idx=4*a+2*b+c2
                idx2=4*bits[0]+2*bits[1]+bits[2]
                M[idx2,idx]=1
    return M

CCZ=np.eye(8,dtype=complex); CCZ[7,7]=-1
S=1j; Sd=-1j
# try variants: order of cols 1..5, choices of S/Sd, control pairs
for perm in [0,1]:
    for s1,s3 in [(S,Sd),(Sd,S),(S,S),(Sd,Sd)]:
        gates=[mat_CS(1,2,s1), CNOT(0,1), mat_CS(1,2,s3), CNOT(0,1), mat_CS(0,2,S)]
        if perm==0:
            U=gates[0]@gates[1]@gates[2]@gates[3]@gates[4]
        else:
            U=gates[4]@gates[3]@gates[2]@gates[1]@gates[0]
        if np.allclose(U,CCZ):
            print('MATCH',perm,s1,s3)
        elif np.max(np.abs(U-CCZ))<1.0:
            print('close',perm,s1,s3,np.max(np.abs(U-CCZ)))
print('done')
