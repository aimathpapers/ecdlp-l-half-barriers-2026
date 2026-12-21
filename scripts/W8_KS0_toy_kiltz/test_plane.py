import time, plane
for ell in [13,17,29,37,61,8191,8161,8179]:
    t=time.time()
    a0,b0 = plane.plane_23_1(ell)
    e1,e2,d1,d2 = plane.plane_basis(ell,a0,b0)
    okp = plane.check_pairings(e1,e2,d1,d2,ell)
    X = 3 if ell>5 else 2
    u = plane.u_of_X(e1,d2,X,ell); v = plane.v_of_X(e2,d1,X,ell)
    iso = plane.dot_mod(u,u,ell)==0 and plane.dot_mod(u,v,ell)==0 and plane.dot_mod(v,v,ell)==0
    res = plane.build_lattice_and_M(ell,u,v)
    M = res['M']
    okM, info = plane.verify_M(M,ell,u,v) if M else (False,{})
    rec = plane.recover_x(M,ell,a0,b0,X) if M else None
    print(f"ell={ell} mod4={ell%4} a0={a0} b0={b0} pair_ok={okp} iso={iso} norms={res['norm_ell_vectors']}/{res['uniq_norm_ell']} M_ok={okM} {info} rec_x={rec['x'] if rec else None} match={rec['matches'] if rec else None} gcddeg={rec['gcd_degree'] if rec else None} t={time.time()-t:.2f}s", flush=True)
