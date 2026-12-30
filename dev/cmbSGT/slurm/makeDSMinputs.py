# Inputs of classic DSM (tish, tipsv) for the comparison of dev/cmbSGT: PREM with Q, source at 200 km, stations on
# the equator every 5 deg (phi = 90 deg), split in frequency ranges of equal cost.
#   python3 makeDSMinputs.py mkinf.py_dir PREM.psv.model OUT_DIR
import os, sys, shutil
src, model, out = (os.path.abspath(a) for a in sys.argv[1:4])
os.makedirs(out, exist_ok=True); shutil.copy(model, os.path.join(out, 'PREM.psv.model')); os.chdir(out)
sys.path.insert(0, src); import mkinf
N, nc, lines = 409, 16, []
edges = [0] + [max(k, round((N + 1) * (k / nc) ** (1 / 3))) for k in range(1, nc)] + [N + 1]
for kind, re in (('psv', 1e-4), ('psv', 1e-5), ('sh', 1e-3), ('sh', 1e-4), ('shquad', 1e-3)):
    for c in range(nc):
        a, b = edges[c], edges[c + 1] - 1
        d = '%s_re%.0e/c%02d' % (kind, re, c); os.makedirs(d + '/o', exist_ok=True)
        k = 'psv' if kind == 'psv' else 'sh'
        os.chdir(d)
        mkinf.write(k, 'o', 200.0, (1.0, 0.6, -0.8, -0.3, 0.4, -0.7), list(range(10, 141, 5)), 2048.0, 2048, a, b, re_=re)
        s = open('o_%s.inf' % k).read().replace('   1.d-2\nc imin', '   1.d-4\nc imin'); assert '1.d-4\nc imin' in s
        open('run.inf', 'w').write(s); os.remove('o_%s.inf' % k); os.chdir(out)
        lines.append('%s %s' % ({'psv': 'tipsv', 'sh': 'tish', 'shquad': 'tishquad'}[kind], d))
open('tasks.txt', 'w').write('\n'.join(lines) + '\n'); print(len(lines), edges)
