# lattice-covering-records

Exact rational (`Q`) lattice sphere covering density upper bounds improving the best published lattice covering bounds `Theta_d` in 12 consecutive dimensions `d = 11, 12, ..., 22` (13 exact certificates in total, including a 1-block reference certificate in `d = 13`).

The polyhedral closure proof for every certificate in `certs/` is carried out in exact arbitrary-precision integer and rational arithmetic (`fractions.Fraction` only, zero floating-point arithmetic, zero numerical tolerances) by the standalone Python 3 standard-library verifiers `verify_1block.py` and `verify_2block.py`; only the printed decimal expansion of `Theta_d` (evaluated from exact `det(G)` and exact `R^2`) uses 70-digit `decimal.Decimal`.

## Attribution and prior records

This repository builds directly on two established lines of work:

- **Invariant-subspace deformations for sphere coverings:** introduced by **Dutour Sikiric, Schurmann, and Vallentin (2008, Section 9.2, `arXiv:math/0601084`)** and applied by **Aditya Reddy Pullagurla** (Nov-Dec 2026, `https://decomposition.ai`), who used both the 1-block family `L_{n,m}(c) = Z^n + Z*(1/m)*1_n` with quadratic form `Q(x) = ||x||_2^2 + c * (sum_i x_i)^2` (Coxeter's lattice `A_n^r` with `r | (n + 1)` is isometric to `L_{n,r}(1)`) and 2-block `S_{n1} x S_{n2}`-invariant deformations (`S_8 x S_1` in `d = 9`, `S_9 x S_1` in `d = 10` in Zenodo `10.5281/zenodo.24527166`, and `S_11 x S_4` in `d = 14` in Zenodo `10.5281/zenodo.24561130`). Pullagurla established the prior 2026 records in dimensions `d = 11, 12, 14, 15, 16, 18, 19` (Zenodo `10.5281/zenodo.24534207`, `10.5281/zenodo.24561130`, and `10.5281/zenodo.24866441`).
- **Classical and laminated-dual covering bounds:**
  - **Dutour Sikiric, Schurmann, and Vallentin (2008, Table 2, `arXiv:math/0601084`)**: `d = 13` (`Theta_13 <= 7.762108`).
  - **Dutour Sikiric, Schurmann, and Vallentin (2008, Table 2; 2009, Table 1, `arXiv:0804.0036`)**, compiled in **Garber (2026, `arXiv:2611.28562v2`, Table 1)**: `A_17^6` (`Theta_17 = 12.357468`, note that DSV 2008 Table 2 and Garber Table 1 misprint the label as `A_17^9`, whereas DSV 2009 Table 1 gives `A_17^6 = 12.357468` and `A_17^9 = 17.231927`), `A_20^7` (`Theta_20 = 20.366828`), and `A_21^11` (`Theta_21 = 27.773140`). Printed prior values match the truncated 6-decimal figures in the sources.
  - **W. D. Smith (1988)** (listed in DSV 2008 Table 2 and Garber 2026 Table 1): the published upper estimate `Theta(Lambda_22^*) <= 27.8839` in `d = 22`. Because the exact covering radius of `Lambda_22^*` has never been published, our `d = 22` certificate (`Theta_22 = 27.742465461422`) improves the best published bound `Theta_22 <= 27.8839` (`-0.507%` against that bound) without claiming whether `L_{22,8}(25/27)` is thinner than `Lambda_22^*` itself.

In this repository:

- Dimensions `d = 18, 19, 20, 21, 22` (plus the reference member `d13_1block_L13_5_947_1000.json` in `d = 13`) are new rational parameter choices inside the 1-block `L_{n,m}(c)` family.
- Dimensions `d = 11, 12, 13, 14, 15, 16, 17` use 2-block `S_{n1} x S_{n2}`-invariant deformations of the same glue lattice `Z^d + Z*(1/m)*1_d`.
- Dimensions `d = 12, 18, 20` are approximately `0.1%` local parameter refinements of Pullagurla's `L_{12,5}(79/100)`, Pullagurla's `L_{18,7}(5/4)`, and `A_20^7 = L_{20,7}(1)`, respectively.

## Summary of certified lattices (`d = 11..22`)

Full 60-digit covering densities, exact rational `det(G)`, and exact rational `R^2` are tabulated in [`RESULTS.csv`](RESULTS.csv).

| Dim | Family / Parameters | Exact `det(G)` | Exact `R^2` | Certified `Theta_d` | Prior bound (source) | Delta | Orbits / Edges | Certificate |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 11 | 2-block `S_8 x S_3`, `m=4`, `a2=c11=c12=c22=23/20` | `401511/320000` | `174479/140800` | `5.471468543360` | `5.501484` (Pullagurla 2026) | `-0.546%` | `891` / `10,758` | [`d11_2block_8_3_m4_23_20.json`](certs/d11_2block_8_3_m4_23_20.json) |
| 12 | 2-block `S_11 x S_1`, `m=5`, `a2=102979/100000`, `c=(1989/2500, 79079/100000, 81877/100000)` | `111475806309/250000000000` | `188233571186388968802953/154827508762500000000000` | `6.457139491918` | `6.463795` (Pullagurla 2026) | `-0.103%` | `891` / `11,736` | [`d12_2block_11_1_m5.json`](certs/d12_2block_11_1_m5.json) |
| 13 | 2-block `S_7 x S_6`, `m=5`, `a2=c11=c12=c22=27/25` | `141021057996/152587890625` | `282375629/204750000` | `7.653866203238` | `7.762108` (DSV 2008 Table 2) | `-1.394%` | `9,014` / `127,702` | [`d13_2block_7_6_m5_27_25.json`](certs/d13_2block_7_6_m5_27_25.json) |
| 13 (ref) | 1-block `L_{13,5}(947/1000)` | `13311/25000` | `611585022719/462187500000` | `7.706500644403` | `7.762108` (DSV 2008 Table 2) | `-0.716%` | `257` / `3,598` | [`d13_1block_L13_5_947_1000.json`](certs/d13_1block_L13_5_947_1000.json) |
| 14 | 2-block `S_8 x S_6`, `m=5`, `a2=c11=c12=c22=28/25` | `192274231296/152587890625` | `541141742/363671875` | `8.622382862132` | `8.775014` (Pullagurla 2026) | `-1.739%` | `17,263` / `266,103` | [`d14_2block_8_6_m5_28_25.json`](certs/d14_2block_8_6_m5_28_25.json) |
| 15 | 2-block `S_14 x S_1`, `m=6`, `a2=1`, `c=(63/100, 13/25, 53/100)` | `11239/36000` | `620838739/431577600` | `10.437986433721` | `10.911549` (Pullagurla 2026) | `-4.340%` | `6,375` / `102,405` | [`d15_2block_14_1_m6_63_52_53.json`](certs/d15_2block_14_1_m6_63_52_53.json) |
| 16 | 2-block `S_15 x S_1`, `m=6`, `a2=1`, `c=(87/100, 4/5, 4/5)` | `523/1200` | `36150043259/23535000000` | `11.045240742357` | `11.614026` (Pullagurla 2026) | `-4.897%` | `6,133` / `104,531` | [`d16_2block_15_1_m6_87_80_80.json`](certs/d16_2block_15_1_m6_87_80_80.json) |
| 17 | 2-block `S_15 x S_2`, `m=6`, `a2=c11=c12=c22=13/12` | `13013/20736` | `102499781/62270208` | `12.305435053859` | `12.357468` (DSV 2008/2009 `A_17^6`; Garber 2026) | `-0.421%` | `15,374` / `286,604` | [`d17_2block_15_2_m6_13_12.json`](certs/d17_2block_15_2_m6_13_12.json) |
| 18 | 1-block `L_{18,7}(251/200)` | `337/700` | `15260859057/8930230400` | `14.715219650244` | `14.732716` (Pullagurla 2026 `L_{18,7}(5/4)`) | `-0.119%` | `2,905` / `55,195` | [`d18_1block_L18_7_251_200.json`](certs/d18_1block_L18_7_251_200.json) |
| 19 | 1-block `L_{19,7}(103/100)` | `2057/4900` | `1070626107/600250000` | `17.557870991807` | `18.464914` (Pullagurla 2026 `L_{19,7}(1083/2500)`) | `-4.912%` | `6,418` / `129,082` | [`d19_1block_L19_7_103_100.json`](certs/d19_1block_L19_7_103_100.json) |
| 20 | 1-block `L_{20,7}(16/15)` | `67/147` | `1695075149/904876875` | `20.340032066767` | `20.366828` (DSV 2008/2009 `A_20^7`; Garber 2026) | `-0.132%` | `5,754` / `124,829` | [`d20_1block_L20_7_16_15.json`](certs/d20_1block_L20_7_16_15.json) |
| 21 | 1-block `L_{21,8}(4/5)` | `89/320` | `69637239/36454400` | `23.653174119285` | `27.773140` (DSV 2008/2009 `A_21^11`; Garber 2026) | `-14.834%` | `20,118` / `442,596` | [`d21_1block_L21_8_4_5.json`](certs/d21_1block_L21_8_4_5.json) |
| 22 | 1-block `L_{22,8}(25/27)` | `577/1728` | `9007099/4478976` | `27.742465461422` | `<= 27.8839` (Smith 1988 estimate for `Lambda_22^*`) | `-0.507%` | `25,290` / `604,324` | [`d22_1block_L22_8_25_27.json`](certs/d22_1block_L22_8_25_27.json) |

## Mathematical definitions and proof method

### 1. Lattice families

- **1-block family `L_{n,m}(c)`:** coordinate lattice `Lambda = Z^n + Z*(1/m)*1_n` equipped with the positive-definite quadratic form `Q(y) = ||y||_2^2 + c * (sum_{i=1}^n y_i)^2`, where `1 + n*c > 0`. Its Gram determinant is `det(G) = (1 + n*c) / m^2`. The symmetry group `G = (S_n x {+-1}) ltimes Lambda` preserves `Lambda` and `Q`.
- **2-block family `S_{n1} x S_{n2}`:** for `d = n1 + n2`, glue index `m >= 1`, and a glue subgroup `H <= (Z/mZ)^2`, coordinate lattice `Lambda = { z + ((g1/m)*1_{n1}, (g2/m)*1_{n2}) : z in Z^d, (g1, g2) in H }` equipped with the positive-definite quadratic form
  `Q(y^(1), y^(2)) = ||y^(1)||_2^2 + a2 * ||y^(2)||_2^2 + c11 * S1^2 + 2*c12 * S1*S2 + c22 * S2^2`,
  where `S1 = sum y^(1)_i`, `S2 = sum y^(2)_j`, `a2 > 0`, `d11 = 1 + n1*c11 > 0`, `d22 = a2 + n2*c22 > 0`, and `det_m = d11*d22 - n1*n2*c12^2 > 0`. Since `n1, n2 >= 1`, `[Lambda : Z^d] = |H|`, so `det(G) = a2^(n2 - 1) * det_m / |H|^2`. The symmetry group `G = ((S_{n1} x S_{n2}) x {+-1}) ltimes Lambda` preserves `Lambda` and `Q`. In all seven 2-block certificates here, `H = {(k, k) : k in Z/mZ}`.

The covering thickness (density) is
`Theta(Lambda) = V_d * R(Lambda)^d / sqrt(det(G))`,
where `V_d = pi^(d/2) / Gamma(d/2 + 1)` and `R(Lambda)^2 = sup_{x in R^d} min_{v in Lambda} Q(x - v)`.

### 2. Exact rational polyhedral closure proof

1. **Fundamental tube reduction:** Every point of `R^d` is equivalent under `S_n ltimes Z^n` (1-block) or `(S_{n1} x S_{n2}) ltimes Z^d` (2-block) to a point in the affine Weyl tube `T`:
   - 1-block: `T = { x in R^n : x_0 <= x_1 <= ... <= x_{n-1} <= x_0 + 1 }`.
   - 2-block: `T = T_{n1} x T_{n2}` (where `T_1 = R` when a block has size `1`).
2. **Staircase reduction lemma:** Fix `x in T`, a glue element `k` (or `(g1, g2)`), and integer coordinate sum `T_sum` (or `(T1, T2)`). Since the cross-sum terms depend only on the coordinate sums and `a2 > 0`, sorting the integer part of each block of size `b` in nondecreasing order (by the rearrangement inequality) and applying pairwise spread reductions `(z_0, z_{b-1}) -> (z_0 + 1, z_{b-1} - 1)` whenever `z_{b-1} - z_0 >= 2` never increases `Q(x - v)` because `x_{b-1} - x_0 <= 1`. Consequently, the staircase vector `z*(T_sum)` (with entries in `{q, q+1}` where `T_sum = b*q + rem`, `0 <= rem < b`) minimizes `Q(x - v)` among all lattice vectors with that glue and integer sum. (When `x_{b-1} - x_0 = 1`, non-staircase vectors can tie a minimizer, but none can strictly beat it.) Thus `min_{v in Lambda} Q(x - v)` on `T` equals the minimum over staircase (or double-staircase) vectors alone.
3. **Lifted Voronoi polyhedron and 1-skeleton closure:** Define the lifted epigraph
   `P(Lambda) = { (x, t) in T x R : t >= 2*<v, x>_Q - Q(v) for all v in Lambda }`.
   On each bounded cell of the induced polyhedral subdivision of `T`, `Q(x) - t` is convex in `x`, so `max_{x in T} min_{v in Lambda} Q(x - v)` is attained at a vertex of `P(Lambda)`. Because `P(Lambda)` is a pointed locally finite polyhedron whose recession cone is the single vertical ray `R_{>= 0} * (0, 1)` and whose symmetry quotient under the tube-preserving subgroup `G_T <= G` has finitely many vertex orbits, its bounded faces project to a locally finite polyhedral subdivision of `T` whose 1-skeleton is connected. Hence any nonempty finite set of `G_T`-orbits of vertices of `P(Lambda)` that is closed under all non-vertical extreme rays contains every vertex orbit of `P(Lambda)`.
4. **Finite-bank completeness along every vertex and edge:** Working with a finite (double-)staircase bank `V_bank subset Lambda`, each verifier proves strictly in exact rational arithmetic that `Q(x - v) > R^2(x)` for every (double-)staircase vector `v` outside `V_bank` at EVERY listed vertex `y = (x, t)` AND at EVERY bounded edge endpoint `y_nxt = (x_nxt, t_nxt)` BEFORE canonicalization. Every non-staircase vector `v in Lambda` is dominated on `T` by its (double-)staircase representative `v*` (`Q(x - v) >= Q(x - v*) >= R^2(x)` on `T`, with ties possible on tube boundary walls where `x_{b-1} - x_0 = 1`), so its lifted halfspace is redundant on `T`. Because the lifted slack `h_v(x, t) = t - 2*<v, x>_Q + Q(v) = Q(x - v) - (Q(x) - t)` is affine in `(x, t)`, strict positivity at both endpoints `y` and `y_nxt` for every (double-)staircase vector outside `V_bank` implies `h_v > 0` along the entire closed segment `[y, y_nxt]`. Therefore no lattice vector outside `V_bank` can violate feasibility or tighten the polyhedron at any vertex or along any bounded edge, so the verified tangent cones, edge endpoints, and covering radius `R^2 = max_i (Q(x_i) - t_i)` are exact for the full infinite lattice `Lambda`.
5. **External deepest-hole CVP cross-check:** As an external sanity check (not bundled in this repository), each record lattice was also checked independently at its certified deepest hole `x*` by full-lattice sphere enumeration using an LLL-reduced basis, confirming zero lattice points strictly inside the ball of radius `R` around `x*`. The mathematical proof of every `R^2` and `Theta_d` bound rests strictly on the exact rational polyhedral closure certificates checked by `verify_1block.py` and `verify_2block.py`.

## Certificate format

Each file in `certs/` is a self-contained JSON certificate storing exact rational numbers as strings (`"p/q"` or integers):

- 1-block certificates (`family = "L_{n,m}(c)"`): `n`, `m`, `c`, `det_gram`, `max_r2`, `theta_exact_60digits`, `n_orbits`, `n_edges_verified`, `max_vertex_degree`, `T_range`, `deepest_orbit_id`, `deepest_x`, `deepest_active_staircase_vecs`, `gram_matrix_Q` (the exact `n x n` Gram matrix of the lattice basis `e_0, ..., e_{n-2}, (1/m)*1_n`, with determinant `det_gram`), `orbits_x`, and `orbits_r2`.
- 2-block certificates (`family = "2block_S_{n1}xS_{n2}"`): `d`, `n1`, `n2`, `m`, `glues_int`, `a2`, `c11`, `c12`, `c22`, `r2_bank_bound`, `det_gram`, `max_r2`, `theta_exact_60digits`, `n_orbits`, `n_edges_verified`, `max_vertex_degree`, `bank_size`, `deepest_orbit_id`, `deepest_x`, `gram_matrix_Q` (the exact `d x d` Gram matrix of the Hermite normal form lattice basis of `Z^d + H/m`, with determinant `det_gram`), `orbits_x`, and `orbits_r2`.

## Verification

Both verifiers use only the Python 3 standard library (zero external dependencies; exact integer/`Fraction` arithmetic throughout the proof, with 70-digit `decimal.Decimal` used only to evaluate the printed decimal digits of `Theta(L)`).

Verify all 6 one-block certificates:

```sh
python3 verify_1block.py certs/
```

Verify all 7 two-block certificates:

```sh
python3 verify_2block.py certs/
```

To verify a single certificate with `W` worker processes:

```sh
python3 verify_1block.py -w 4 certs/d22_1block_L22_8_25_27.json
python3 verify_2block.py -w 4 certs/d14_2block_8_6_m5_28_25.json
```

For each certificate, the verifiers independently check:

1. Positive-definiteness of `Q`, glue subgroup closure (2-block), exact `det(G)`, and exact entrywise agreement with `gram_matrix_Q`.
2. Exact canonicality `canon(rep) == rep` and uniqueness of every listed orbit representative, plus exact `Fraction` agreement with `orbits_r2`.
3. Exact feasibility, full rank `d + 1`, exact extreme-ray enumeration (Bareiss fraction-free inversion with direct `A*r_c = -alpha_c*e_c` certification for simple vertices; exact integer Motzkin-Burger double description for non-simple vertices), and zero escaped bounded edges.
4. Exact `Fraction` identity `endpoint_R2 == listed_orbit_R2` at every bounded edge endpoint mapped to its canonical orbit.
5. Explicit exact-`Q` finite-bank completeness at every vertex and every bounded edge endpoint before canonicalization (`Q(x - v) > R^2(x)` strictly for every (double-)staircase vector outside `V_bank`, with all non-staircase lattice vectors dominated on `T` by their staircase representatives).
6. Exact `max_r2`, deepest-hole consistency, active staircase vectors (1-block), and 60-digit agreement with independent 70-digit Chudnovsky-Decimal computation of `Theta(L)`.

Verify file checksums:

```sh
sha256sum -c SHA256SUMS
```

## License

MIT License. See [`LICENSE`](LICENSE).
