# A Certified $\mathrm{SE}(3)$ Harmonic-Analysis Upper Bound for Congruent Packings of Regular Dodecahedra in $\mathbb{R}^3$

Standalone 16-page preprint, exact rational certificates, zero-dependency Python verifiers, hardware `FE_UPWARD` directed-rounding C++ checkers, and certified zero-ULP-gap slab logs for:

> **A Certified $\mathrm{SE}(3)$ Harmonic-Analysis Upper Bound for Congruent Packings of Regular Dodecahedra in $\mathbb{R}^3$**  
> Chucheng Xiang (`xcc2020@mail.ustc.edu.cn`, ORCID: [`0009-0000-3310-5528`](https://orcid.org/0009-0000-3310-5528))

## Abstract & Main Certified Bounds

Both theorems apply unconditionally to **arbitrary** (lattice, periodic, or aperiodic) congruent packings of the regular dodecahedron $D \subset \mathbb{R}^3$, strictly breaking Torquato and Jiao's 17-year inscribed-sphere bound ($\phi_{\mathrm{cong}}(D) \le \frac{\mathrm{vol}(D)}{4\sqrt{2}} \approx 0.981162106$, *Nature* 460 / *Phys. Rev. E* 80, 2009):

| Certificate | Basis & PSD Blocks | Exact Rational `raw` UB | Dilation $\varepsilon$ | **Certified $\phi_{\mathrm{cong}}(D) \le$** | Improvement vs. TJ (`0.981162106`) | Gap Closed to $(5+\sqrt{5})/8$ | 6D B&B Nodes (`maxD`) | Unresolved | FMA Instructions |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | ---: | :---: | :---: |
| **Theorem 1 (`proof_s28_s5/`)** | `S0(9) + S1(13) + S5_rad(6)` (`28` fns, `14` ang groups) | `0.968559138` | `1/500` | **`0.974382123`** | **`-0.006780`** | **`8.84%`** | `282,323,447` (`42`) | **`0`** | **`0`** |
| **Theorem 2 (`proof_s22/`)** | `S0(9) + S1(13)` (`22` fns, `14` ang groups) | `0.973345922` | `3/2000` | **`0.977732552`** | **`-0.003430`** | **`4.47%`** | `185,306,033` (`45`) | **`0`** | **`0`** |

### Key Mathematical Ingredients

1. **Pure-$\mathbb{Q}$ Icosahedral ($I_h = H_3$) Spin-5 Harmonic Kernel (Theorem 5):** From the six antipodal unit dodecahedral face normals $\{m_i\}_{i=0}^5$, the degree-5 polynomial
   $$H_y(w) := \sum_{i=0}^5 (m_i \cdot y)(m_i \cdot w)^5 - \frac{6}{7}\|w\|^4(y \cdot w)$$
   satisfies $\Delta_w H_y \equiv 0$ (zero non-$\ell=5$ leakage), yielding the normalized $I_h$-equivariant spin-5 covariant $g^{(5)}_1(y) = \frac{5\sqrt{7}}{8} H_y \in V_5$ with exact pure-$\mathbb{Q}$ reproducing kernel
   $$\langle g^{(5)}_1(y), \, \pi_5(R)\, g^{(5)}_1(z) \rangle_{V_5} = \frac{175}{64} \sum_{i,j=0}^5 (m_i \cdot y)(m_j \cdot z)(m_i \cdot R m_j)^5 - \frac{75}{16}(y \cdot R z).$$
   Because $(m_i \cdot m_j)^{2r} = 5^{-r} \in \mathbb{Q}$, the entire single-exponent ($\alpha = 49/32$, $s_\alpha = \sqrt{\alpha/2} = 7/8$) Stein-separable contraction lies strictly in $\mathbb{Q}$ and adds **zero** new angular groups ($14$ angular groups total, degree $\le 22$ in $r$).
2. **Exact $\mathbb{Q}(\sqrt{5})$ Geometry:** For unit-inradius $D$, $\mathrm{vol}(D)^2 = 13000 - 5800\sqrt{5} \in \mathbb{Z}[\sqrt{5}]$, rigorously bounded by $V_{\mathrm{hi}} = \frac{13875727571289}{2500000000000} > \mathrm{vol}(D)$ via the pure integer inequality $5 \cdot 5800^2 > (13000 - V_{\mathrm{hi}}^2)^2$.
3. **Exact $7{,}200$-Fold Fundamental Domain:** Under $G = \{(g_1, g_2) \in I_h \times I_h : \det(g_1 g_2) = +1\}$, every $(x, R) \in \mathbb{R}^3 \times \mathrm{SO}(3)$ reduces to $[0, +\infty) \times \mathcal{C}_{I_h} \times V_I$, where $\mathcal{C}_{I_h}$ is the $H_3$ Coxeter chamber and $V_I$ is the $600$-cell quaternion Voronoï dodecahedron.
4. **Zero-Gap, Zero-FMA Hardware `FE_UPWARD` 6D `TM3` Certification:** Every slab is certified under strict `-O2 -frounding-math -ffp-contract=off -fopenmp` compilation (`0` FMA instructions verified via `objdump -d`), per-thread `FE_UPWARD` rounding assertions, sound `TM1` primal overlap witnesses on $K_\varepsilon = (1+\varepsilon)D$, and exact reciprocal tail compactification $\tau = 1/r \in [0, 1/6.5]$ down to $\tau = 0$ ($r = +\infty$).

## Quick Verification (< 1 Minute)

Requires only Python 3 (standard library only), `g++` (with OpenMP), and `objdump` (`binutils`):

```bash
# 1. Verify all SHA-256 checksums
sha256sum -c SHA256SUMS.txt
(cd proof_s28_s5 && sha256sum -c SHA256SUMS.txt)
(cd proof_s22 && sha256sum -c SHA256SUMS.txt)

# 2. Exact rational LDL^T + Q(sqrt(5)) + Stein contraction + header + 7,200x covering + zero-ULP-gap slab chain (< 5s)
python3 -I proof_s28_s5/verify_exact_dod_s28_s5.py
python3 -I proof_s28_s5/verify_shards_dod_s28_s5.py
python3 -I proof_s22/verify_exact_dod_s22.py
python3 -I proof_s22/verify_shards_dod_s22.py

# 3. Compile both C++ certifiers, assert 0 FMA instructions, and replay certified infinite-tail slabs (~45s on 4 cores)
g++ -O2 -frounding-math -ffp-contract=off -fopenmp \
    proof_s28_s5/certify_dod_s28_s5_tm3.cpp -o proof_s28_s5/certify_dod_s28_s5_tm3
objdump -d proof_s28_s5/certify_dod_s28_s5_tm3 | grep -iE 'v?fm(add|sub|nadd|nsub)' || echo "0 FMAs"
./proof_s28_s5/certify_dod_s28_s5_tm3 --tail 6.50

g++ -O2 -frounding-math -ffp-contract=off -fopenmp \
    proof_s22/certify_dod_s26_tm3.cpp -o proof_s22/certify_dod_s22_tm3
objdump -d proof_s22/certify_dod_s22_tm3 | grep -iE 'v?fm(add|sub|nadd|nsub)' || echo "0 FMAs"
./proof_s22/certify_dod_s22_tm3 --tail 6.50 --shard 0 8
```

## Full End-to-End Slab Replay (Optional)

All verbatim slab logs are archived under `proof_s28_s5/logs/` (10 slabs) and `proof_s22/logs/` (9 slabs). To regenerate every slab from scratch on a 4-core CPU:

```bash
# Main Theorem (Theorem 1, 10 slabs, ~129.4 min on 4 cores)
bash proof_s28_s5/run_all_slabs_dod_s28_s5.sh

# Baseline Theorem (Theorem 2, 9 slabs, ~87.0 min on 4 cores)
bash proof_s22/run_all_slabs_dod_s22.sh
```

## Package Layout & Key SHA-256 Digests

| Artifact | SHA-256 Digest | Description |
| :--- | :--- | :--- |
| `paper/main.pdf` | `6e8fc1aaf8a3d89169c79e200505bed10943d07232a8b4e2cf0329584efb75b5` | Compiled 16-page A4 preprint |
| `paper/main.tex` | `a94434d637f87de8fdb50284786ed8cca2b2b78158d6770d9bf2e5831ad73304` | Self-contained LaTeX source |
| `proof_s28_s5/dod_s28_s5_cert.json` | `56965820714582409a59c0998ab0f797e21e5230a8e3f9fcbf16d58ae3302fa6` | Theorem 1 exact rational certificate (`S0+S1+S5_rad`, `28` fns) |
| `proof_s28_s5/dod_s28_s5_cert.h` | `51fe42fa82905f114c5a220ea6518f51b59848ce40e4cdb3506cca6e3335559e` | Theorem 1 outward-rounded C++ interval header |
| `proof_s28_s5/logs/SLAB_SUMMARY.log` | `7b981ca1c66dcfc9da61107306de27f62080232d32f7f597632ee16baa372030` | Theorem 1 10-slab zero-ULP-gap summary (`282,323,447` nodes) |
| `proof_s22/dod_s22_cert.json` | `56f891c9f6e9983464df6fcaade68d9c7fd8021e3233dce43053e76833db6e96` | Theorem 2 exact rational certificate (`S0+S1`, `22` fns) |
| `proof_s22/dod_s22_cert.h` | `ece85b4dedebd7f7fecd61fbe525fa3afc33929795ed329bb2ffcdfb7d56416d` | Theorem 2 outward-rounded C++ interval header* |
| `proof_s22/logs/SLAB_SUMMARY.log` | `5202e7ac7d59a96f4f2cb8fb34d468a70eff030e7c565d3e56200799a73f13c0` | Theorem 2 9-slab zero-ULP-gap summary (`185,306,033` nodes) |

*\*Note: line 3 of `proof_s22/dod_s22_cert.h` prints round-to-nearest digits (`0.973345921` / `0.977732551`), whereas `verify_exact_dod_s22.py` strictly certifies the exact rational outward ceilings `raw <= 0.973345922` and `eff <= 0.977732552`.*

The complete checksum list for every file in the release is stored in `SHA256SUMS.txt`.

## Companion Work & Citation

Companion paper covering regular octahedra ($\phi_{\mathrm{cong}}(O) \le 0.995449115$) and regular tetrahedra ($\phi_{\mathrm{cong}}(T) \le 1 - 8.42091720 \times 10^{-10}$): [`xccElephant/platonic-packing-bounds`](https://github.com/xccElephant/platonic-packing-bounds) (v1.0.0, `aiXiv:2612.03868`, Zenodo DOI [`10.5281/zenodo.25102290`](https://doi.org/10.5281/zenodo.25102290)).

```bibtex
@misc{Xiang2026Dodecahedron,
  author       = {Chucheng Xiang},
  title        = {A Certified {SE}(3) Harmonic-Analysis Upper Bound for Congruent Packings of Regular Dodecahedra in {$\mathbb{R}^3$}},
  year         = {2026},
  month        = dec,
  note         = {Preprint and verified certificates, v1.0.0},
  url          = {https://github.com/xccElephant/dodecahedron-packing-bounds}
}
```
