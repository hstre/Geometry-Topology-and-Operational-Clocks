# Why we tested the spectrum

The original question was whether the geometry could predict an absolute dimensionless gauge coupling. No measured target was used for the calculation. The following counterexample concerns the original Klein bottle times a five-torus, before passing to the mapping tori.

With fixed eleven-dimensional normalization, no background fields, five-torus volume $W$, Klein-bottle area $YZ$ and cover period $2Z$, the diagonal tree-level inverse squared couplings in the stated geometric charge basis are

$$
K_{KK}=\frac{YZW}{2\kappa_{11}^2}(Z/\pi)^2,\qquad
K_C=\frac{YZW}{2\kappa_{11}^2 T_{M2}^2(YZ)^2}.
$$

Scaling $W$ at fixed $Y,Z$ rescales both coefficients. Even a specified ratio leaves a common scale. This does not identify an electromagnetic photon. The $C_{\mu yz}$ vector here differs from the mixed $C_{\mu yh}$ of Part III. The [correction to Part I](../Two-Photons-I/correction/) explains the distinction. No claim about protected masses follows from a zero-mode lattice alone.

For a separate fixed-shape uniform rescaling by $e^x$, a truncated four-dimensional Einstein-frame potential with internal four-form flux and a negative free Casimir term has the form

$$
U=B e^{-15x}-A e^{-18x},\qquad A,B>0.
$$

At stationarity its second derivative is $-54A e^{-18x}$. The truncation has no volume minimum. The ordinary harmonic top form is absent on this connected closed nonorientable product. The volume test does not cover backreaction or flux-dependent quantum corrections. Run `python couplings.py` with SymPy for the rank, parity and scaling checks.

The next question was whether information lost by harmonic reduction could reappear in massive spectra. The [note](README.md) compares matched rectangular geometries. Its result concerns free fields. Shape stability, a complete interacting spectrum and independent external review remain open.

## Literature and provenance

Search on 16 December 2026 covered the terms amphidicosms, B3/B4, coexact one-forms, flat manifold multiplicities, Klein spaces with flips, nonorientable Casimir energy and Pin+ supergravity. See the sources in the note. Existing results already establish scalar spectral distinction and general trace methods. We did not locate an explicit presentation of all the matched field comparisons together. This limited search cannot establish priority.

AI-assisted working material. ChatGPT drafted the synthesis and ran the included checks. Earlier separate coupling analyses from Claude and Gemini informed the question. They have not reviewed this note. The branch does not revise Parts I–IV.

## 2026-12-16 · ST² charge exchange test

**Question.** Could a symmetry cycle three electric charge directions, enforce equal gauge couplings and thereby turn a relation between couplings into a prediction of their common value? We used no measured coupling as input.

**How we got here.** A proposed three-vector reduction gave a radius-independent ratio of kinetic coefficients. In the proposed del Pezzo example, a geometric problem arises before any numerical fit. The degree-two surface obtained by blowing up seven points has exceptional curves of square −1. Its intersection form is odd, so it is non-spin. A spin structure on the proposed free quotient would pull back to one on the product cover and then restrict to the surface with trivial normal bundle. This rules out that ordinary spin background. Also, the flux proposal did not establish three massless vectors. A positive Hessian in five variables cannot settle either issue.

We therefore tested a narrower algebraic question in the standard cubic ST² model. Identifying the three fields of the original proposal with this electric frame remains unproved. In particular we did not transfer its numerical normalization.

**Calculation.** In the axion-free frame take positive s, t and fixed d > 0. For volume V = d s t²/2, the kinetic entries are K₀ = V and Kᵢⱼ = −V ∂ᵢ∂ⱼ log V for the two scalar coordinates. This gives

- K₀ = d s t²/2, K₁ = d t²/(2s), K₂ = d s.
- K₀/(K₁ K₂²) = 1/d² everywhere in this slice.
- K₀ = K₁ requires s² = 1. K₀ = K₂ requires t² = 2. Hence all three entries equal d at (1, √2).

This is a choice of moduli. No dynamical selection has been shown. Independent rescalings of the gauge fields would change the equality test.

**Why the attempted symmetry fails.** In special coordinates the electric part of the central-charge polynomial is proportional to q₀ + q₁ S + q₂ T. Homogenize with S = x₁/x₀ and T = y₁/y₀, multiplying by x₀ y₀². The three pure electric lines are represented by

| Line | Tensor | Quadratic factor |
|---|---|---|
| q₀ | x₀ y₀² | double root |
| q₁ | x₁ y₀² | double root |
| q₂ | x₀ y₀ y₁ | distinct roots |

In the classical (2,3) representation the first SL(2) changes the linear factor and the second changes the quadratic variables. For a decomposable tensor, moving a nonzero scalar between the factors changes the magnitude of the quadratic discriminant but preserves its vanishing. Invertible changes of the quadratic variables preserve this distinction as well. Thus q₂ cannot lie in the same orbit as either of the first two lines. This excludes a three-cycle even allowing signs, and hence excludes it in any arithmetic subgroup of that group. We need no assumption about the precise integral lattice for this exclusion.

**Decision.** Close the cyclic-exchange route in this frame. Equality of kinetic entries at one point does not supply a symmetry of the charge representation. This test leaves other frames, larger theories, fixed-point mechanisms and stabilization open. It gives no prediction of an electromagnetic coupling.

**Checks and sources.** Run `python check_st2.py` in this directory with SymPy. Expected output is `ST2 checks passed`. The script checks the kinetic algebra and discriminant transformation. The representation and frame are inputs. Background reading: [Louis and Micu, Appendix C, Eq. C.7](https://arxiv.org/abs/hep-th/0202168), [dualities, §4.2](https://arxiv.org/abs/1104.4652), [Small Orbits, ST² discussion around Eq. 11](https://arxiv.org/abs/1108.0424). This working entry records an application of known methods. No priority claim or external review.
