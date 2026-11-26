# data/ — exact input data of the lower-bound certificates

These `.npz` files are the exact inputs of the verifier (`code/certify/`). Each one holds a tetrahedral mesh with integer vertex
coordinates (`vert_int`, denominator `2^vert_q`), the multiplier `m` on the vertices (integers `m_int`, denominator `2^m_q`),
the balls (rational centres, radii `R`, `r`, weights `beta`, Taylor degree `p`), the harmonic basis (integer coefficients), and the
domain label (`domain`; missing = cube). The verifier reads only these exact fields and checks them exactly
(tiling, multiplier boundary and symmetry conditions, ball containment, harmonic basis). The files also contain floating-point
design metadata (`config_json`, `description`, `class_lambda_table`, ...). These fields are informational and are not used by the proof.

| file | domain | design | paper result | bytes | sha256 |
|---|---|---|---|---|---|
| `cube_n16_12balls.npz` | cube | n = 16 sectors, 12 balls | Table 3 rows n = 16 (39/50, 77/100, 769/1000, 1537/2000, 7681/10000) | 6,242,137 | `102a1ae10feeaa9515062369d0e489bc11beb826bdd795bcbb24caa8d93f563d` |
| `cube_n32_22balls.npz` | cube | n = 32 sectors, 22 balls | Theorem 6.1 (96/125); Table 3 rows n = 32 (1537/2000, 96/125) | 12,249,217 | `f1ff217aae1403f903e30456de7e16935c8a3f2d994e3d8f0420ff64e0a66d0d` |
| `box_B20.npz` | box | design B20 | Theorem 9.17, Table 6 | 4,435,831 | `7b37e68b1a93106e7ca75b637c4ddadad1aeea453ba4b739376a5aafcf6c5ba2` |
| `lprism_L7.npz` | lprism | design L7 | Theorem 9.18, Table 6 (all rows) | 7,149,044 | `d5e75392f88f925fb22926d006e90714f24f89cbcbd7a0f99fdceedc97919126` |
| `fichera_G2.npz` | fichera | design G2 | Theorem 9.19, Table 6; `docs/validation.md` (weaker certificates) (17/20) | 2,367,084 | `fa851496b59c104c4075010068ae8f78c815486c9a74a5dce332a4b84a9c59b4` |
| `fichera_V4.npz` | fichera | design V4 | `docs/validation.md` (weaker certificates) (87/100 and 9/10) | 594,722 | `0a7ce2e49b4274359934196bc0ad2c67e809cbe8cfebbeec415ed207baff54cf` |

Original names (provenance):
- `cube_n16_12balls.npz`: artifact `lbb3d_cert_data_n16_12balls.npz` (= `lbb3d_cert_data_v2_recommended_n16_12balls.npz`; called `rec.npz` in the run records).
- `cube_n32_22balls.npz`: artifact `lbb3d_cert_data_v2_tight_n32_22balls.npz`, which was also stored under the misleading name `lbb3d_cert_data_F3_class110.npz`; called `tight.npz` in the run records. Renamed here, content unchanged.
- `box_B20.npz`: artifact `lbb3d_cert_data_box_B20.npz`; called `box_B20.npz` in the run records.
- `lprism_L7.npz`: artifact `lbb3d_poly_lprism_L7.npz`; called `lprism_L7.npz` in the run records.
- `fichera_G2.npz`: artifact `lbb3d_fichera_design_G2.npz`; called `fichera_G2.npz` in the run records.
- `fichera_V4.npz`: artifact `lbb3d_fichera_design_V4.npz`; called `fichera_V4.npz` in the run records.

How to check: `sha256sum -c SHA256SUMS` (in this directory). Every sha256 above equals the `data_sha256` field of the
certificate JSONs in `records/` that use this file (checked by `tests/test_certify_smoke.py::test_data_hashes_match_certificates`).
The first 16 hex digits are those printed in Section 10.5 (`docs/records.md`) of the paper (cube n = 32 `f1ff217aae1403f9`, n = 16 `102a1ae10feeaa95`,
box `7b37e68b1a93106e`, L-prism `d5e75392f88f925f`, Fichera G2 `fa851496b59c104c`).

The design code that produced these files (floating-point SDP) is in `code/design/` (separate part of this repository) and, for the
Fichera domain, also frozen in `records/fichera/common/code/design/`. It is not on the proof path.
