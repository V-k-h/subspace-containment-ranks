"""The block b_{3,4,8} = 6263 in the paper, Section 4.3, after Proposition 4.3.

Enumerate the GL(3,2)-orbits of nonzero columns and all subspaces L of
dimensions ceil(s/3)..c. The C helper computes the exact rank of the support
projections of [rowspace(X) <= L^perp]. Smaller blocks serve as controls.
The equality b_{4,3,8} = b_{3,4,8} uses duality, Theorem A(a).
Usage: python3 support8.py (NumPy and a C compiler with OpenMP).
"""
import struct
import subprocess

import numpy as np
from common import canonical_tuples, check, executable, finish


def atom_span(s, c):
    reps = np.array(canonical_tuples(3, s), dtype=np.uint8)
    exe = executable("atom_span_orbits", ("-O2", "-fopenmp"))
    data = struct.pack("4i", s, (s + 2) // 3, c, len(reps)) + reps.tobytes()
    out = subprocess.run([exe], input=data, capture_output=True, check=True).stdout.split()
    return len(reps), int(out[0]), int(out[1])


controls = []
for s, c, want in ((6, 2, 5), (6, 3, 254), (7, 3, 308), (7, 4, 2808)):
    controls.append(atom_span(s, c)[2] == want)
check(all(controls), "Sections 1.3, 4.2: control blocks b_(3,2,6) = 5, b_(3,3,6) = 254, "
      "b_(3,3,7) = 308, b_(3,4,7) = 2808")
norb, nsub, rank = atom_span(8, 4)
check(norb == 35135 and rank == 6263,
      f"Section 4.3: b_(3,4,8) = {rank} ({norb} GL(3,2)-orbits, {nsub} subspaces); "
      "b_(4,3,8) = 6263 by Theorem A(a)")
finish("support8")
