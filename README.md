# An Upper Bound of $1 - 3 \times 10^{-5}$ for Congruent Regular Tetrahedra Packing in $\mathbb{R}^3$ (`Tao 102a`, `v1.0.0`)

**Author:** Anders Houlberg ([ORCID: 0009-0001-5943-3957](https://orcid.org/0009-0001-5943-3957), `anders@ainders.dk`, Ainders Math Lab, Copenhagen)

## Main Result

Every packing of congruent regular tetrahedra $T \subset \mathbb{R}^3$ (with arbitrary translations and independent rotations) has upper packing density at most

$$\phi_{\mathrm{cong}}(T) \le \frac{99997}{100000} = 1 - 3 \times 10^{-5}.$$

More sharply, our zero-float exact rational global verifier (`cert_v1/verify_global_exact.py`) and dual-compiler standalone C++17 `FE_UPWARD` verifiers (`cert_v1/verify_cpp_feup.cpp` + `cert_v1/feup_core.hpp`) certify an empty-space lower bound of

$$1 - \phi_{\mathrm{cong}}(T) \ge 3.0025953993 \times 10^{-5} > \frac{3}{100000},$$

improving:
- `[BG2026-102a]` ($1 - 10^{-5}$) by **$3.002595\times$**;
- `[Cor2026-102a]` ($1 - 2 \times 10^{-6}$) by **$15.013\times$**;
- `[GEK2011]` ($1 - 2.6 \times 10^{-25}$) by **$> 1.15 \times 10^{20}\times$**.

## Three New Mathematical Advances

1. **Tapered edge-ball radius with orientation-dependent vertex charging and optimized joint multiplicity sphere ($Y = 951/1000$):** Exact rational verification across $25{,}421$ vertex-charging boxes and $[10, 17, 35, 40, 29, 13]$ multiplicity boxes for the locked $6$-radius exact integer weight vector `W_30` $= \{(0.12, 12), (0.15, 12), (0.18, 108), (0.36, 47), (0.42, 99), (0.90, 204)\}$, yielding $I_{\mathrm{global}} = 760917913/244140625000 \ge 0.003116719771$, $C_* \le 2766.967269102$ (exact $\mathbb{Q}$) / $\le 2766.967269100$ (C++ `FE_UPWARD`, worst profile `(2, 2, 5, 5, 5, 5, 5, 5, 5, 5)`), $\beta \ge 3.0026855578 \times 10^{-5}$, and $\beta/(1+\beta) \ge 3.0025953993 \times 10^{-5}$.
2. **Full multi-piece ray-transition transportation dual (`E3`, `ctype = 4`) & exact closed-form shell integral $H_p(r, R)$:** Couples radial empty-shell volume $H_{r,R}$ with closed-form crossing masses $M_{\mathrm{in},1}, M_{\mathrm{in},2}, M_{\mathrm{out}}$, exact integration-by-parts identity for $H_p(d,s;r,R)$, $8$-panel exact derivative enclosures, and uncounted-piece-safe potentials $(u_{\mathrm{unc}}, v_{\mathrm{unc}} \le 0)$.
3. **Exact linear pairwise separation dual cuts (`P1`, `P2`, `P2_same`) for arbitrary group multiplicities $n_a, n_b \ge 1$** and exact rational pairwise $x$-lower-bound reduction.

## Repository Layout & Certificate Data

- `README.md`, `AUTHORS.md`, `CITATION.cff`, `LICENSE` — Documentation, attribution, citation metadata, and dual licensing.
- `paper/tetrahedra_102a_v1.tex` and `paper/tetrahedra_102a_v1.pdf` — Self-contained 18-page manuscript (Tectonic `0.17.0`, deterministic `TZ=UTC SOURCE_DATE_EPOCH=1797962400`).
- `cert_v1/` — Frozen RC4 certification directory (`146/146` files hashed in `cert_v1/SHA256SUMS`):
  - `verify_global_exact.py` — Zero-float exact rational (`fractions.Fraction`) global verifier.
  - `feup_core.hpp`, `verify_cpp_feup.cpp` — Standalone zero-Python, zero-`libm`-trigonometric, zero-FMA C++17 `FE_UPWARD` verifier for both global and all $132/132$ local cases.
  - `exact_arb.py`, `verify_arb_full.py`, `audit_arb128_stratified.py` — Independent Python + `python-flint` Arb verifier and deterministic systematic 128-bit audit script.
  - `negative_controls.py` — 29-scenario adversarial negative control and schema-parity test suite.
  - `proof_102a_rc4.md` — Frozen RC4 proof note.
  - `replay_*_rc4.log` (6 logs) — Complete archived cold replay receipts.
  - `SHA256SUMS` — Canonical 146-entry SHA-256 manifest.
  - `nodes/case_{n0}_{n1}_{m}.json` (132 files, `559 MB` uncompressed / `102 MB` compressed) — Shipped inside the release archive `tetrahedra_102a_v1_0_0_verification.zip` attached to GitHub Release `v1.0.0` and Zenodo `v1.0.0` (not committed uncompressed into Git history).
- `scripts/run_arb_122.py` — Companion convenience driver reproducing `cert_v1/replay_arb_122_rc4.log` on all 122 small cases ($\le 1{,}000$ leaves) at both 80-bit and 128-bit Arb precision.

## Independent Cold Verification Instructions

**Prerequisites:**
- Steps 1–4 require only standard POSIX tools (`shasum`), Python 3 (for `verify_global_exact.py`), and a C++17 compiler (`clang++` and/or `g++-15`).
- Steps 5–6 (`negative_controls.py`, `run_arb_122.py`, `audit_arb128_stratified.py`) import `verify_arb_full.py` and therefore require **Python $\ge 3.12$** (f-string quote reuse) and **`python-flint`**; Step 5 (`negative_controls.py`) also requires **both** compiled binaries (`verify_cpp_feup_clang` and `verify_cpp_feup_gcc15`) from Step 3.

Download and unpack `tetrahedra_102a_v1_0_0_verification.zip` from GitHub Release `v1.0.0` (or Zenodo `v1.0.0`), then run:

```bash
# 1. Verify all 146 frozen RC4 files (sources, logs, proof note, and all 132 JSON certificates)
cd cert_v1 && shasum -a 256 -c SHA256SUMS

# 2. Global step in zero-float exact rationals (~15s)
python3 verify_global_exact.py

# 3. Build standalone zero-libm-trig, zero-FMA C++17 FE_UPWARD verifiers (Clang and/or GCC)
clang++ -O2 -std=c++17 -pthread -frounding-math -ffp-contract=off \
  verify_cpp_feup.cpp -o verify_cpp_feup_clang
g++-15 -O2 -std=c++17 -pthread -frounding-math -ffp-contract=off \
  -static-libstdc++ -static-libgcc verify_cpp_feup.cpp -o verify_cpp_feup_gcc15

# Verify 0 imported acos/asin symbols and 0 FMA instructions (ARM64 + x86_64 patterns)
nm -u verify_cpp_feup_clang | grep -E 'acos|asin' || echo "0 libm trig imports"
objdump -d verify_cpp_feup_clang | grep -iE '\b(fn?m(add|sub)|fml[as]|v?fn?m(add|sub))' || echo "0 FMA instructions"

# 4. Run full 132/132 cold replay (~2.4h on 7 threads on Apple Silicon M4 Max)
./verify_cpp_feup_clang nodes --threads 7
./verify_cpp_feup_gcc15 nodes --threads 7

# 5. Run all 29 adversarial negative controls & schema-parity checks
#    (requires Python >= 3.12, python-flint, and both compiled binaries above)
python3 negative_controls.py

# 6. Optional: independent Python/Arb cross-validation (requires Python >= 3.12 and python-flint)
python3 ../scripts/run_arb_122.py 7
python3 -O audit_arb128_stratified.py
```

## Verification Summary & Trust-Boundary Disclosure

| Verification Layer | Scope | Result |
|---|---|---|
| `verify_global_exact.py` | Global step (`25,421` charge boxes, `[10,17,35,40,29,13]` mult boxes) | **PASS** (`empty_frac >= 3.0025953993e-5`, zero floats) |
| `verify_cpp_feup.cpp` (Apple Clang 21) | Global + **132/132** cases (`1,740,929` leaves, `1,830,965` splits) | **PASS** (`8619.20s`, 7 threads, `0` trig imports, `0` FMA) |
| `verify_cpp_feup.cpp` (GCC 15.2.0) | Global + **132/132** cases (`1,740,929` leaves, bit-identical counts) | **PASS** (`8994.41s`, 7 threads, `0` trig imports, `0` FMA) |
| Python + `python-flint` Arb (`122` small cases) | All `122/122` cases $\le 1{,}000$ leaves (`2,354` leaves, `1,214,188` sub-boxes) | **PASS** at both 80-bit (`2934.4s`) and 128-bit (`2794.9s`) |
| `audit_arb128_stratified.py` (`7` large cases) | 100% exact-$\mathbb{Q}$ tree/splits/`E`/`I` (`1,724,642` leaves) + `839` systematic 128-bit Arb leaves | **PASS** (`1371.8s`, fail-closed under `python -O`) |
| `negative_controls.py` | 28 three-way controls (Arb + Clang + GCC) + 1 Python `-O` audit control | **29/29 cleanly rejected** |

**Explicit Scope Disclosure:** Logged Python-Arb leaf checks total `3,193` of `1,740,929` leaves ($\approx 0.18\%$), and the three intermediate-size cases `(3,0,1)` (`7,893` leaves), `(1,1,3)` (`4,155` leaves), and `(2,1,2)` (`1,885` leaves) lie outside both Arb sweeps. Complete `132/132`-case (`1,740,929`-leaf) certification rests on the standalone zero-`libm`-trig C++17 `FE_UPWARD` codebase compiled independently under Apple Clang 21 and Homebrew GCC 15.2.0 (assuming standard IEEE-754 binary64 gradual underflow and `FE_UPWARD` hardware semantics).

## AI-Assistance Disclosure

This work was directed and verified by **Anders Houlberg** (Ainders Math Lab, [ORCID: 0009-0001-5943-3957](https://orcid.org/0009-0001-5943-3957)) with AI assistance from **OpenAI Codex**, **Anthropic Claude**, and **Google Gemini** workflows across mathematical exploration, dual-cut formulation, certificate generation, C++17 `FE_UPWARD` and Python/Arb verifier engineering, blind pre-release auditing, and manuscript preparation. All mathematical claims, verification scope disclosures, and release artifacts were reviewed before deposit; the computational certificate was machine-verified within the scope disclosed above. See `AUTHORS.md` and `CITATION.cff` for full attribution and citation metadata.

## Licensing

- **Code, scripts, logs, and certificate data:** MIT License.
- **Manuscript text and tables (`paper/`, `cert_v1/proof_102a_rc4.md`):** CC BY 4.0.
