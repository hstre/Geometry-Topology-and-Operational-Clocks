"""Run numerical and algebraic checks without touching archived outputs."""
from pathlib import Path
import math
import os
import re
import subprocess
import sys
import tempfile
import numpy as np
import fitz

root = Path(__file__).resolve().parents[1]
def compare(actual, reference):
    # Preserve signs and labels. Allow small variations only in floating numbers.
    pattern = r"([-+]?(?:\d+\.\d*|\d*\.\d+)(?:[eE][+-]?\d+)?|[-+]?\d+[eE][+-]?\d+)"
    a,b = [re.split(pattern,t.strip()) for t in (actual,reference)]
    return a[::2]==b[::2] and all(math.isclose(float(x),float(y),abs_tol=1e-10,rel_tol=1e-9)
                                 for x,y in zip(a[1::2],b[1::2]))

tripod = root/"Entropic-Clocks/tripod-supplement"
part1 = root/"Two-Photons-I"
for folder in [part1/"correction",root/"verification/checks-II",root/"verification/checks-III",tripod]:
    for script in sorted(folder.glob("*.py")):
        ref = folder/"results.txt" if folder==tripod else script.with_suffix(".txt")
        with tempfile.TemporaryDirectory() as work:
            output=subprocess.check_output([sys.executable,"-B",script],cwd=work,text=True)
            if folder==tripod:
                np.testing.assert_allclose(*[np.loadtxt(Path(base)/"curves.csv",delimiter=",",skiprows=1)
                                             for base in (work,folder)],atol=1e-10,rtol=1e-9)
                ok=compare(output,ref.read_text())
            else:
                ok=output.strip()==ref.read_text().strip()
            if not ok:
                raise ValueError(f"Output differs from {ref}")
        print("PASS", script.relative_to(root))
part4 = root/"Part-IV-Casimir"
for name in ("comparison", "holonomy", "spectrum", "pin"):
    script = part4 / (name + ".py")
    ref = script.with_suffix(".txt")
    with tempfile.TemporaryDirectory() as work:
        output = subprocess.check_output(
            [sys.executable, "-B", script], cwd=work, text=True,
            env=dict(os.environ, OPENBLAS_NUM_THREADS="1"))
    expected = ref.read_text()
    if name == "holonomy":
        # NumPy 2 displays scalar type names inside lists.
        def normalize(s):
            return re.sub(r"np[.]float64[(]([-+0-9.eE]+)[)]", r"", s)
        output, expected = normalize(output), normalize(expected)
    if not compare(output, expected):
        raise ValueError(f"Output differs from {ref}")
    print("PASS", script.relative_to(root))

with fitz.open(part1/"original/ssrn-7114138.pdf") as src, fitz.open(part1/"Two-Photons-I-Reading-Edition-v1.1.pdf") as dst:
    if len(src)!=27 or len(dst)!=34 or any(p.get_pixmap().digest != dst[i+1].get_pixmap().digest for i,p in enumerate(src)):
        raise ValueError("Check original pages in Part I")
    print("PASS 27 original pages in the reading edition")

clock = root/"Entropic-Clocks"
with fitz.open(clock/"Entropic-Clocks-v1.1.pdf") as dst:
    if len(dst)!=29 or [item[2] for item in dst.get_toc() if item[0]==1]!=[1,2,25]:
        raise ValueError("Check clock edition pagination or bookmarks")
    if {link.get("page") for link in dst[0].get_links() if link["kind"]==fitz.LINK_GOTO}!={1,24}:
        raise ValueError("Check clock guide links")
    for path,offset,count in [(clock/"original/ssrn-7154998.pdf",1,23),(tripod/"Tripod-Clock.pdf",24,5)]:
        with fitz.open(path) as src:
            if len(src)!=count or any(p.get_pixmap().digest!=dst[offset+i].get_pixmap().digest for i,p in enumerate(src)):
                raise ValueError(f"Page mismatch for {path.name}")
            print(f"PASS {count} pages from {path.name}")
