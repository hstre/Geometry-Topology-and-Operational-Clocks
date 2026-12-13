# Exploratory working notes

This side project grew out of the time-dependent example in Part III, Appendix B.1. The quotient selects an allowed mode, and its evolution supplies one example of a squeezed input. Any source producing the same state gives the same readout predictions. We archive these calculations here as working material accompanying the series.

| Note | Question and scope | Files |
| --- | --- | --- |
| Time-Bin Records of a Phase Kick with Resonant Ancillas · 0.7 | Can two histories with identical final system states leave distinguishable records in released time bins? The reported measurement budgets assume repeated preparations. | [PDF](resonant-readout/resonant-readout-v0.7.pdf) · [LaTeX](resonant-readout/resonant-readout-v0.7.tex) · [Six checks](../verification/exploratory/) |
| An Addressable Hypercube Router for Resonant Quantum Modes · 0.5 | Can a signed transfer-phase estimate predict the Bell overlap recovered by a fixed output correction? Parallel selectable-axis exchange matches the ideal echo time and avoids its mask error. A platform-specific benefit remains open. | [PDF](cube-echo/quantum-router-v0.5.pdf) · [LaTeX and four checks](cube-echo/) |

The shared experiment is a proposed calibration. A coherent probe is tapped before and after routing; the measured phase sets a correction before a separate Bell test. The results are model predictions.

## Checks and review scope

Run individual Python scripts with NumPy and SciPy installed. To regenerate the time-bin figure, also install Matplotlib and run `python verification/exploratory/network_budget.py working-notes/resonant-readout/tap-budget.pdf` from the repository root. Compile each LaTeX source from its own directory.

Claude supplied a separate [check script and reproduced output](reviews/readout-0.5-router-0.4/) for time-bin sketch 0.5 and router sketch 0.4. The recorded run printed 88 OK checks and zero XX checks. For the electric probe and its backaction, the review reproduced the authors’ scripts only. This was an AI-assisted computational review. The archived notes above incorporate subsequent clarifications.
