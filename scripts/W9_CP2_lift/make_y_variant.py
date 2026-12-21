import re

s = open('cp2_bounded_fix.py').read()
s = s.replace('def run(D, mu, N, P, label):', 'def run(D, mu, N, P, label, which="x"):')
s = s.replace('    xd, yd, a = series_x_s(N, P)\n    print(f"[{label}] series done',
              '    xd, yd, a = series_x_s(N, P)\n    xd = yd if which == "y" else xd\n    off = 3 if which == "y" else 2\n    print(f"[{label}] series done')
s = s.replace('    lo = -D - 11*(mu-1) - 2  # lowest order needed (with x_c)',
              '    lo = -D - 11*(mu-1) - off  # lowest order needed (with x_c or y_c)')
s = s.replace('        XJ1[i] = conv(J1p[i], xd, -i-2, N)', '        XJ1[i] = conv(J1p[i], xd, -i-off, N)')
s = s.replace('        run(16, 12, 1200, P, "x")', '        run(16, 12, 1200, P, "y", which="y")')
open('cp2_bounded_fix_y.py', 'w').write(s)
print('written cp2_bounded_fix_y.py')
