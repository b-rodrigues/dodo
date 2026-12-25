"""Write the poster's QR code as SVG.

Usage:  python tools/make_qr.py [URL] [OUT]
Needs the pure-Python package segno (pip install segno).
"""
import sys

import segno

url = sys.argv[1] if len(sys.argv) > 1 else "https://github.com/ehsanx/svytmle-stata"
out = sys.argv[2] if len(sys.argv) > 2 else "assets/qr-repo.svg"
qr = segno.make(url, error="m")
qr.save(out, kind="svg", scale=10, border=2, dark="#002145", light=None, xmldecl=False,
        svgns=True, omitsize=True, title=url)
print(f"{out}: version {qr.version}, {qr.designator}, {url}")
