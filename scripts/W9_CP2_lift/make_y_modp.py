s = open('cp2_bounded_p_fix.py').read()
s = s.replace('    return x\n\ndef j_series_exact', '    return x, s\n\ndef j_series_exact')
s = s.replace('    xf=x_series_frac(N)', '    xf, sf = x_series_frac(N)\n    xf = {n: (sf.get(n,0) - (1 if n==0 else 0))/2 for n in sf}')
s = s.replace('    lo=-D-11*(mu-1)-2', '    lo=-D-11*(mu-1)-3')
s = s.replace('XJ1=[conv_mod(J1p[i],xc,-i-2,N,p) for i in range(D+1)]',
              'XJ1=[conv_mod(J1p[i],xc,-i-3,N,p) for i in range(D+1)]')
open('cp2_bounded_p_fix_y.py', 'w').write(s)
print('written cp2_bounded_p_fix_y.py')
