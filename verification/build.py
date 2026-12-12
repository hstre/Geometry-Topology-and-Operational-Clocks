"""Rebuild PDFs from the repository root or any other directory."""
from pathlib import Path
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]
for src in sorted(root.glob("*/*.tex")) + sorted(root.glob("*/*/*.tex")):
    with tempfile.TemporaryDirectory() as out:
        for _ in range(2):
            run = subprocess.run(["pdflatex","-interaction=nonstopmode","-halt-on-error",
                                  "-output-directory="+out,src.name], cwd=src.parent,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if run.returncode:
                raise RuntimeError(run.stdout.decode(errors="replace")[-1200:])
        log = (Path(out)/src.with_suffix(".log").name).read_text(errors="replace")
        for line in log.splitlines():
            if "Warning" in line or "Overfull" in line:
                print(line)
        pdf = src.with_suffix(".pdf")
        pdf.write_bytes((Path(out)/pdf.name).read_bytes())
        print(pdf.relative_to(root))
subprocess.run([sys.executable, root/"Two-Photons-I/assemble-part-i.py"],check=True)
subprocess.run([sys.executable, root/"Entropic-Clocks/assemble.py"],check=True)
