"""Combine the guide, SSRN original and tripod supplement without reflow."""
from pathlib import Path
import fitz

root = Path(__file__).resolve().parent
parts = [
    ("reading-edition/Guide.pdf", "Reading guide", 1),
    ("original/ssrn-7154998.pdf", "Original paper (July 2026)", 23),
    ("tripod-supplement/Tripod-Clock.pdf", "Supplement — When a tripod loss clock misses a reflection", 5),
]
toc = []
with fitz.open() as out:
    for path, label, count in parts:
        with fitz.open(root/path) as source:
            if len(source) != count:
                raise ValueError(f"Check reading guide before changing page count in {path}")
            offset = len(out)
            toc.append([1, label, offset + 1])
            toc.extend([level+1, title, offset+p] for level,title,p in source.get_toc() if p>0)
            out.insert_pdf(source)
    out.set_toc(toc)
    out.set_metadata(dict(title="Entropic Clocks Bound Non-Abelian Gauge Curvature — Reading edition 1.1",
                          author="Steffen Rentschler", subject="SSRN 7154998 with tripod supplement"))
    cover = out[0]
    for needle, target in [("PDF pages 2–24", 1), ("PDF pages 25–29", 24)]:
        rect = cover.search_for(needle)[0]
        rect.x1 = cover.rect.width - 74
        cover.insert_link({"kind":fitz.LINK_GOTO,"from":rect,"page":target})
    out.save(root/"Entropic-Clocks-v1.1.pdf", garbage=4, deflate=True)
