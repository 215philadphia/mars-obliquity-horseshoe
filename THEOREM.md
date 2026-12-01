# MO-01 — Theorem and verification record (updated 1 Dec 2026)

## Theorem
For the model below, the period map P has a compact set Λ with P²⁴(Λ) = Λ on which P²⁴ is semiconjugate to the full shift on two symbols; every periodic symbol sequence is realised by a periodic orbit; and h_top(P) ≥ ln λ* = 0.098576 per period, where λ* = 1.1035978 is the largest root of 1 = x⁻¹ + x⁻²⁴. P is regarded as an area-preserving homeomorphism of S².

Status: covering relations VERIFIED (CAPD interval arithmetic); theorem PROVED from them via Zgliczyński–Gidea (JDE 202, 2004) and Lemma J (a short topological argument, not machine-checked). Not yet reproduced independently by a person.

## Model (exact)
- Spin of Mars in χ = sin ε e^{iψ} = ξ + iη, with w = √(1 − |χ|²):
  - ξ' = A w − η(α w − 2Γ)
  - η' = −B w + ξ(α w − 2Γ)
- Orbit-plane forcing: ζ(t) = q + ip = β₁ e^{i s₁ t} + β₂ e^{i s₂ t}.
- Γ = p q' − q p', A = 2(q' + pΓ)/√(1−p²−q²), B = 2(p' − qΓ)/√(1−p²−q²).
- Parameters (exact binary64, rad/yr; the program uses rad/kyr):
  - α = 4.0593449519301444e-05
  - s₁ = −2.5215732856886984e-05
  - s₂ = −3.18559672277798e-05
  - β₁ = 0.0008473277516062055 + 0.00031087729221316527 i
  - β₂ = 0.0006777280253663592 − 0.0006026020599468268 i
- In u = χ e^{i s₂ t} the system is T-periodic, T = 2π/|s₁ − s₂| = 946.2294486 kyr (interval enclosure in the program).
- P(u) = e^{i s₂ T} Φ_{0→T}(u).

## h-sets (`hsets_v4.txt`: centre c, matrix M row-major; N = c + M[−1,1]²; column 1 of M = exit direction)
Order in the file: N0 (index 0), A (index 1), B (index 2).
| Set | Location |
|---|---|
| N0 | at the hyperbolic fixed point H2 ≈ (ε, σ) = (38.311°, 219.966°), eigen-aligned |
| A | on W^u(H2), at index 1 of a transverse homoclinic orbit |
| B | on W^s(H2), at index 23 of the same orbit |
Pairwise disjoint (exact rational check of eigen-coordinate bounding boxes).

## Covering relations and results
Sufficient conditions (Lemma 5 of the paper): (S) |f_s| < 1 on the whole source set; (E) the two exit edges map beyond opposite sides of the target.

| Relation | Map | Check | (S) margin | (E) margins | Log |
|---|---|---|---|---|---|
| N0 ⇒ N0 | P | 4×4 grid for (S), 4+4 edge pieces for (E), adaptive bisection | 0.649 | 2.113 / 2.114 | single_step.log |
| N0 ⇒ A | P | same | 0.189 | 19525 / 2137 | single_step.log |
| B ⇒ N0 | P | same | 0.176 | 0.463 / 0.447 | single_step.log |
| A ⇒ B | P²² | boundary of A only (Lemma J) | 0.335 | 1.888 / 0.415 | runs/*.log |

Each single-step relation: 26 integrations (16 grid cells, 8 edge pieces, 2 orientation probes), 0 failed enclosures.

A ⇒ B boundary coverage (audit of runs/*.log, 1 Dec):
| Edge | Test | Pieces | Missing | Min margin | Logs |
|---|---|---|---|---|---|
| left (u = −1) | (E) | 400/400 | 0 | 1.888 | left_*.log (overlapping ranges) |
| right (u = +1) | (E) | 400/400 | 0 | 0.415 | right_0_400.log |
| bottom (s = −1) | (S) | 1200/1200 | 0 | 0.335 | bot_*.log |
| top (s = +1) | (S) | 1200/1200 | 0 | 0.341 | top_*.log |
| left (u = −1) | (S) | 400/400 | 0 | 0.740 | lstrip_*.log (added 1 Dec) |
| right (u = +1) | (S) | 400/400 | 0 | 0.732 | rstrip_*.log (added 1 Dec) |
4000 boundary pieces in total (800 for (E), 3200 for (S)). Unique integrations: 4800 (each left-edge (E) piece needed 3 after bisection; every other piece needed 1). Integrations performed: 4911, of which 111 are repeats from 37 left-edge pieces run twice in overlapping ranges. A ⇒ B reverses orientation.

Correction (1 Dec): the 30 Nov runs tested (S) only on the top and bottom edges. Lemma J needs (S) on all of ∂A, so the left/right (S) tests (sides 4/5) were added and run on 1 Dec.

## Lemma J: boundary suffices for (S) in A ⇒ B
Statement. Let S be an open convex set in B-coordinates. If every piece of ∂A was enclosed successfully over [0, kT] and the enclosure of P^k(∂A) lies in S, then P^k is defined on all of A and P^k(A) ⊂ S.

Proof.
- CAPD evaluates w = √(1 − |χ|²) and its Taylor coefficients (which contain 1/w) on a rough enclosure of each step. In this CAPD/FILIB build the interval square root throws on any interval with a negative part, and division throws on any interval containing 0 (both tested 1 Dec, `capd/sqt`). A successful enclosure therefore has w > 0, so Φ_t(∂A) lies in the open upper hemisphere for all t ∈ [0, kT]. (The argument below also works with the closed hemisphere.)
- The spin flow is a homeomorphism of S² preserving the area form dX∧dψ = −w⁻¹ dξ∧dη (X = cos ε). So Φ_t(A) is a closed disc bounded by the Jordan curve Φ_t(∂A), of area area(A) < 2π. The other disc bounded by the curve contains the lower hemisphere and has area ≥ 2π. Hence Φ_t(A) lies in the chart for every t.
- P^k(A) is the bounded region enclosed by P^k(∂A), which lies in the convex hull of P^k(∂A), hence in S. ∎

## Reproduction
- Build: CAPD (FILIB intervals). `cmake -S . -B b -Dcapd_DIR=/path/to/CAPD/build -DCMAKE_BUILD_TYPE=Release && cmake --build b`; run `./b/cover` from this directory.
- Settings: `TOL=1e-20 SET=3` (C0HOTripletonSet), Taylor order 20.
- Single-step relations: `./cover hsets_v4.txt covers_single.txt 4 20`
- A ⇒ B edges: `./cover hsets_v4.txt covers_v4.txt 2 20 edge 1 2 22 SIDE -1 N i0 i1`
  - SIDE 0/1: left/right (E), N = 400; SIDE 2/3: bottom/top (S), N = 1200; SIDE 4/5: left/right (S), N = 400.
- Total CPU time about 3.3 h on one core.
