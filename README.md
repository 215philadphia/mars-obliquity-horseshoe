# MO-01: computer-assisted proof of a horseshoe in a secular obliquity model of Mars

Paper and verification code for:

> J. Clark, *A computer-assisted proof of a horseshoe in a secular obliquity model of Mars* (2026). ORCID 0009-0005-1460-3747.
> Zenodo: [doi:10.5281/zenodo.24728891](https://doi.org/10.5281/zenodo.24728891) (version 1.0; all versions: [10.5281/zenodo.24728890](https://doi.org/10.5281/zenodo.24728890)).

The paper is in `paper/` (PDF and LaTeX source). The rest of this repository has the same contents as the archive `MO01_horseshoe_certificate_v6.tar.gz` cited in the paper (SHA-256 `174d0ac3bccbdb1c13653b7ae45d581d8683b244b0fe1751b393254161592c43`).

**Result.** In the two-mode secular spin model of Mars defined in the paper (and in `THEOREM.md`), the period map P (T ≈ 946.2 kyr) has a compact invariant set on which P²⁴ is semiconjugate to the full shift on two symbols, and h_top(P) ≥ 0.0986 per period. The proof checks four covering relations in interval arithmetic. It holds for one explicit parameter set, not for the real Mars.

**Status.** The computer verification was run by an AI system (Claude, Anthropic) under the author's direction. It has not yet been reproduced independently by a person, and Lemma J (a short topological argument in the paper) has not been reviewed. Reports of problems are welcome.

## What carries the proof
Only the interval computations in `cover.cpp` carry the proof. The Python scripts are the (non-rigorous) design steps that produced the h-sets; the proof takes the h-sets in `hsets_v4.txt` as fixed data.

| File | Role |
|---|---|
| `paper/` | Paper: PDF, LaTeX source and figure (CC BY 4.0) |
| `THEOREM.md` | Verification record: model, h-sets, results, edge coverage, Lemma J, run commands |
| `cover.cpp` | Rigorous checker (CAPD, C0 Lohner, FILIB intervals) |
| `hsets_v4.txt`, `covers_v4.txt`, `covers_single.txt` | h-sets (centre + matrix) and covering relations to check |
| `single_step.log`, `runs/*.log` | Logs of the published verification runs |
| `cover3.cpp` | Failed attempt with α as a state variable (kept for the record; not part of the proof) |
| `ll.py` → `mars_zeta.npy` | Laplace–Lagrange secular inclination theory (8 planets, J2000) |
| `sec.py`, `pmap.py` | Spin model and numerical period map |
| `fp.py` → `fps.npy` | Fixed points of P |
| `hsets.py` → `horb0.npz` | Hyperbolic point H2, eigenvectors and homoclinic orbit |
| `design4.py` → `hsets_v4.txt`, `covers_v4.txt` | h-set construction |
| `eframe.txt`, `params.txt` | H2 eigenframe and model parameters |

## Checking the proof (about 3.3 CPU-hours in total)
Requires CAPD 6.1 (https://github.com/CAPDGroup/CAPD; the run used commit 37057e5), a C++17 compiler (g++ 13.3 was used) and CMake ≥ 3.16.

```
cmake -S . -B b -Dcapd_DIR=/path/to/CAPD/build -DCMAKE_BUILD_TYPE=Release
cmake --build b
export TOL=1e-20 SET=3
./b/cover hsets_v4.txt covers_single.txt 4 20            # N0=>N0, N0=>A, B=>N0 (seconds)
./b/cover hsets_v4.txt covers_v4.txt 2 20 edge 1 2 22 SIDE -1 N i0 i1   # A=>B edge pieces
```
For A ⇒ B, run every SIDE over its full range (pieces i0 ≤ i < i1, split across processes as convenient):
SIDE 0, 1 (left/right edge, exit condition) with N = 400; SIDE 2, 3 (bottom/top edge, strip condition) with N = 1200; SIDE 4, 5 (left/right edge, strip condition) with N = 400. Every range must print `VERIFIED`. Compare with `runs/*.log`.

## Regenerating the h-sets (optional, non-rigorous)
Python 3 with the versions in `requirements.txt`. From this directory:
```
python3 ll.py                                  # mars_zeta.npy  (~1 s)
python3 fp.py                                  # fps.npy        (~4 min)
python3 hsets.py                               # horb0.npz      (~1 min)
python3 design4.py 6.5e-6 4e-9 6e-7 23 1       # hsets_v4.txt, covers_v4.txt
```
On the reference machine this reproduces `mars_zeta.npy`, `fps.npy`, `horb0.npz`, `hsets_v4.txt` and `covers_v4.txt` bit for bit. Other platforms may differ in the last digits; the proof uses the shipped `hsets_v4.txt`.

## Licence
Code (`*.cpp`, `*.py`, `CMakeLists.txt`): MIT. Data, logs and documentation: CC BY 4.0. See `LICENSE`.
