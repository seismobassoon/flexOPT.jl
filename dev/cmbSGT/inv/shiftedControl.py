#!/usr/bin/env python
"""Control of the S/N test: same processing with a false arrival SHIFT seconds early (Claude, 2 Jan 2027).   python shiftedControl.py SHIFT FAMILY START END DATA OUT
The share of traces kept there is what the test lets through by chance (and by the coda of earlier phases)."""
import sys, os; sys.path.insert(0, os.environ.get("PHASES", "/gpfs/users/nobuaki/github/flexOPT.jl/dev/seismology/global/cmbPrecursors/scripts"))
import make_envelopes as M
s = float(sys.argv.pop(1)); r = M.ref_time
M.ref_time = lambda *a: None if r(*a) is None else r(*a) - s
exec(compile(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "envAgain.py")).read(), "envAgain.py", "exec"))
