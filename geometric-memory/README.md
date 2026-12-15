# Geometric memory · research branch

Steffen Rentschler · 15 December 2026 · Three working sketches

The Klein-bottle construction gives a way to ask what survives a change of description, a fault or a measurement. These examples test different parts of that question under explicit assumptions. They do not prove that the compactification is realized in nature or that one Hamiltonian implements all three examples.

| Sketch | Reusable result | Missing physical input |
| --- | --- | --- |
| [I · When does a geometric record survive?](I-Records.pdf) · [TeX](I-Records.tex) | Eight distinguishable preparations, exchange and a sharp conditional repair threshold | A detachable port, reliable reference and costed export of discarded information |
| [II · One surface sign and an exact return](II-Character.pdf) · [TeX](II-Character.tex) | A marked pairing on the space of [Part III](../Two-Photons-III/) and a twelve-orbital interferometer | Coherent transport of the surface sign to link phases. One sign cannot decode eight words |
| [III · When can an echo protect a readout?](III-Echo.pdf) · [TeX](III-Echo.tex) | Forced-oscillator closure, lost probability under projection and a numerical echo comparison | Independent control of the bare hopping and reversible shape distortion |

## How to use this branch

For the closest connection to the original topology start with II, sections 1 and 2. Compare the trivial diagnostic on W1 with the marking on W0. For a counterexample to automatic repair see I, section 4. For a reason to separate sensor return from environmental return see III, section 2.

These are editorial descendants of MemoryPaper.pdf, its archived review and M1 through M60. The inherited draft remains available for comparison. Its model transitions are assumptions. The three sketches supersede its framing for this branch. Their status is provisional. No merge or publication of a new edition of the main series is intended.

## Archive and checks

Run `python3 archive/restore.py` from this directory. The script joins ten binary pieces, verifies SHA-256 and ZIP integrity and leaves the original Speicher-M60.zip beside them. Extract into a fresh directory. See the [note index](NOTES.md) and [full inventory](archive/FILES.tsv). The original labels and dated sources are preserved. The archive includes earlier versions of the main manuscripts. Consult the current main series for corrections.

* The M20 and M21 front pages both say M19. Use Code.pdf and Joint.pdf respectively. The body labels and associated scripts disambiguate them.
* For I compare code20.py and joint21.py with their stored results. For II use mirror43.py. For III start with audit60.txt and compare60.txt. Repeating the dynamics requires run60.sh and pairs60.sh before audit60.py, then check60.sh. Use Python with NumPy, SciPy and Matplotlib. Some earlier simulations also use C. Full runs can be lengthy.
* The original Claude review and its separate check scripts are preserved inside the main ZIP. M59-WeakValue.zip is a separate exploratory calculation. Extract it separately to avoid collisions. Its check.py uses candidate A in a single sector. No general claim about photon propagation follows.
* Each sketch builds independently with pdfLaTeX. The archived results are historical records. No comprehensive rerun or claim of implementation readiness accompanies this consolidation.

Reopen the engineering studies when there is a concrete model for the required couplings or a new observation capable of distinguishing the proposed dynamics from a simpler alternative.
