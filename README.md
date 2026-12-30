# The quantum mixmaster universe has exactly one evolution with a scalar field as clock

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
The mixmaster universe (Bianchi type IX) is the same at every point, but its three directions expand and contract by different amounts. With a massless scalar field φ as its clock the quantum constraint reads

    −∂²Ψ/∂φ² = ΘΨ,   Θ = p_α² − p₊² − p₋² − e^{4α} W(β),   p = −i∂,

where e^{3α} is the volume, β = (β₊, β₋) measures the anisotropy, and

    W = Σᵢ (e^{−8lᵢ} − 2e^{4lᵢ}),   lᵢ = β·eᵢ,   e₁, e₂, e₃ unit vectors at angles of 120°.

The formula alone fixes the evolution if Θ, defined on smooth functions of compact support, is **essentially self-adjoint**, that is, if exactly one self-adjoint operator agrees with it. Otherwise something has to be added, usually a boundary condition at the big bang or at infinite volume.

## The results
1. **Type IX.** Θ is essentially self-adjoint. No boundary condition at the big bang, at infinite volume or in the three channels of the potential has to be chosen, and none can be chosen.
2. **Negative cosmological constant.** For Λ < 0 the constraint operator is essentially self-adjoint for all diagonal Bianchi models of class A (types I, II, VI₀, VII₀, VIII, IX), also with perfect fluids −1 < w ≤ 1 as additional matter.
3. **Type IX with matter, Λ = 0.** With perfect fluids p = wρ, −1/3 < w ≤ 1, of positive energy as additional matter Θ is essentially self-adjoint. If one of the fluids has −1 ≤ w < −1/3, both deficiency indices are infinite. The case w = −1/3 is **open** for small amounts of the fluid.

Self-adjoint extensions of the constraint operator, scalar clock, no other matter:

| Type | Λ < 0 | Λ = 0 | Λ > 0 |
|---|---|---|---|
| I, II, VI₀, VII₀ | exactly one | exactly one (earlier paper) | infinite indices (earlier paper) |
| VIII | exactly one | infinite indices (earlier paper) | infinite indices (earlier paper) |
| IX | exactly one | **exactly one** | infinite indices (earlier paper) |

The earlier paper is [When does a homogeneous quantum universe have exactly one evolution?](https://github.com/arhancanli/quantavane-unique-quantum-cosmology), version 1.0 of 30 December 2026. It left type IX with Λ = 0 and the column Λ < 0 (except type I) open.

## The idea
A universe of type IX that expands gains momentum at the walls of its potential, but more slowly than the rate e^{2α} at which the potential scales. Then it turns once and collapses, and its momentum falls. This gives a function on phase space that controls the momentum and decreases along the classical motion. Its quantisation shows that the equation Θv = zv with Im z < 0 has no square integrable solution v ≠ 0, and this is essential self-adjointness. In the channels the usual pseudodifferential calculus breaks down; the proof uses a calculus along the orbits of one vector field only. For type VIII one sign in the channels is different, and the argument stops there, as it must.

## What was known
- The model and its quantum theory: **Charles Misner**; the approach to the singularity: **Vladimir Belinskii**, **Isaak Khalatnikov** and **Evgeny Lifshitz**; exact solutions of the type IX equation: **Vincent Moncrief** and **Michael Ryan**.
- For the flat isotropic universe with Λ > 0 and the scalar clock there is more than one extension: **Tomasz Pawłowski** and **Abhay Ashtekar** ([arXiv:1112.0360](https://arxiv.org/abs/1112.0360)).
- Self-adjoint extensions in anisotropic models with a fluid clock: **Sridip Pal** and **Narayan Banerjee** ([arXiv:1601.00460](https://arxiv.org/abs/1601.00460)).
- Classical universes of type IX with suitable matter recollapse: **Xue-Feng Lin** and **Robert Wald**.
- Essential self-adjointness of wave operators with a simple form at infinity: **András Vasy**, **Shu Nakamura** and **Kouichi Taira**, **Qiuye Jia**, **Mikhail Molodyk** and **Ethan Sussman**.

Section 1.4 of the paper has more references and says what was searched. The search was limited, and most papers were read as titles and abstracts only. We make no claim of priority.

## What is not shown
- Nothing is proved about the full theory of quantum gravity. The models are homogeneous, with diagonal metrics, a scalar field as clock and a fixed lapse, measure and ordering.
- Uniqueness of the evolution does not mean that the singularity is absent.
- The fluids in the results are matter, not clocks. With a fluid p = wρ, w < 1, as clock both indices are infinite for all six types and the usual orderings (earlier paper).
- Nothing is said about the spectrum of Θ or about chaos.

## Program
The proofs are by hand and do not use a computer. `programs/checks.py` (Python 3.9 or newer, standard library only, a few seconds) checks the algebra with exact rational arithmetic: the formulas for the potential, the equations of motion, the decompositions used in the proof, and the polynomial inequalities by Bernstein coefficients. It contains controls that it has to reject, among them the potential of type VIII and matter with w < −1/3. The operator part of the proof (Sections 3 and 4) is not checked by a program.

    cd programs
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
