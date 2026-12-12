"""Assemble the reading guide, original Part I and correction using PyMuPDF."""
from pathlib import Path

import fitz

ROOT = Path(__file__).resolve().parent
sections = [
    (1, "1. Introduction"),
    (4, "2. Klein-bottle geometry and local systems"),
    (5, "3. Vector zero modes"),
    (8, "4. Residual charge conjugation and the gauge group"),
    (9, "5. Electric charge lattices"),
    (10, "6. Exact AOA charge normalization and global structure"),
    (12, "7. Fermionic lift"),
    (14, "8. Charge-conjugation defects"),
    (15, "9. Explicit core for the Spin-compatible completion"),
    (19, "10. String-theory realization and prior work"),
    (20, "11. Limitations and cosmological outlook"),
    (23, "12. Conclusion"),
    (24, "Appendices A–E"),
]
with (
    fitz.open(ROOT / "reading-edition/Part-I-Reading-Guide.pdf") as guide,
    fitz.open(ROOT / "original/ssrn-7114138.pdf") as original,
    fitz.open(ROOT / "correction/Two-Photons-I-Correction.pdf") as correction,
    fitz.open() as edition,
):
    assert len(guide) == 1 and len(original) == 27
    for component in (guide, original, correction):
        edition.insert_pdf(component)
    correction_page = len(guide) + len(original)
    edition.set_metadata({
        "title": "Two Photons from the Klein Bottle I — Reading edition",
        "author": "Steffen Rentschler",
    })
    edition.set_toc([
        [1, "Guide to the three papers", 1],
        [1, "July 2026 manuscript", 2],
        *[[2, title, page + 1] for page, title in sections],
        [1, "Correction and addendum", correction_page + 1],
    ])
    cover = edition[0]
    for phrase, target in [
        ("§§ 1–3", 1),
        ("§§ 4–6", 8),
        ("§§ 7–9", 12),
        ("§§ 10–12", 19),
        ("Appendices A–E", 24),
        ("accompanying correction", correction_page),
    ]:
        for box in cover.search_for(phrase):
            cover.insert_link({"kind": fitz.LINK_GOTO, "from": box, "page": target})
    edition.save(ROOT / "Two-Photons-I-Reading-Edition-v1.1.pdf", garbage=4, deflate=True)

