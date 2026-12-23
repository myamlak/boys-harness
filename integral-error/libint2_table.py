"""Write the coefficient table of FmEval_Chebyshev7 (Libint2 2.13.1) as raw doubles for codes.hpp.
usage: libint2_table.py boys_cheb7_v2.h table.bin

The header is include/libint2/boys_cheb7_v2.h of the Libint2 2.13.1 source. The table has 819 intervals,
41 orders and 8 coefficients."""
import re
import struct
import sys

COUNT = 819 * 41 * 8
text = open(sys.argv[1]).read()
marker = "LIBINT2_CONSTEXPR_STATICS\n        {{"
start = text.index("{{", text.index(marker) if marker in text else 0)
body = re.sub(r"//[^\n]*", "", text[start:])
values = [float(t) for t in re.findall(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?", body)[:COUNT]]
assert len(values) == COUNT, len(values)
open(sys.argv[2], "wb").write(struct.pack("<%dd" % COUNT, *values))
