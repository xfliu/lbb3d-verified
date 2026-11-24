# Large files of the L-shaped prism certificates (not in this repository)

The correctors (floating-point corrector fields, input of the verifier) and the Gram matrices (Gm, Gr, Gd written by the verifier)
are too large for the repository. They are identified by sha256.
**Available from the author on request; to be deposited on Zenodo.**

Corrector hashes: the `corrector_sha256` fields of the certificate JSONs (column *hash recorded in*), and the same
hashes appear in the sha256 lists of the records. Gram-matrix hashes: recorded in the sha256 lists where indicated; otherwise computed for this release with
`sha256sum` on the stored files (2026-11-24). Corrector hashes were not recomputed for this release. Sizes are the sizes of the stored files.
A corrector does not have to be trusted. Any corrector gives a valid bound; the verifier recomputes everything else exactly or with interval enclosures.
To re-run a certificate you need its corrector files, or new ones computed with `certify.py oracle`; new correctors give a valid but slightly different bound.

| certificate | kind | file | bytes | sha256 | hash recorded in |
|---|---|---|---|---|---|
| 37/40 (v5), Theorem 9.14 | corrector | `corr_c925_0000.npz` | 2,777,390,226 | `c13b4f15af1aa49f1e5cc409edd1e738129f43ac29988b8eb234c8cc7a5ac5de` | records/lprism/k37_40_v5/lbb3d_cert_lprism_k925.json (classes.0000.corrector_sha256) |
| 37/40 (v5), Theorem 9.14 | Gram matrices (Gm, Gr, Gd) | `cert_k925_G0000.npz` | 665,438 | `32c738a6a513bb9af0f02cd229bd269acef4645576b5048a36ace209b1cadbfe` | computed for this release |
| 37/40 (v5), Theorem 9.14 | corrector | `corr_c925_0001.npz` | 2,850,676,248 | `a2cf017fa487d9ce38b5c75acbd089b7a5d8a6c6ab37f4c82424e64d60bee817` | records/lprism/k37_40_v5/lbb3d_cert_lprism_k925.json (classes.0001.corrector_sha256) |
| 37/40 (v5), Theorem 9.14 | Gram matrices (Gm, Gr, Gd) | `cert_k925_G0001.npz` | 691,171 | `400c41449fab79bee6ea4b45397fbc6c3d5280f5649edd5fbbad6e22c01ad265` | computed for this release |
| 37/40 (v5), Theorem 9.14 | corrector | `corr_c925_0010.npz` | 3,428,864,156 | `4b5cfa0aa603156db98726306a658632fe5379c3bb242854162d7685e7447fdf` | records/lprism/k37_40_v5/lbb3d_cert_lprism_k925.json (classes.0010.corrector_sha256) |
| 37/40 (v5), Theorem 9.14 | Gram matrices (Gm, Gr, Gd) | `cert_k925_G0010.npz` | 983,752 | `11f5230f06e2921b47dbd15de9800097ffd4403954d8a1b6d24ca406b7eede61` | computed for this release |
| 37/40 (v5), Theorem 9.14 | corrector | `corr_c925_0011.npz` | 3,451,407,403 | `9c4d2479a7966460b852afd2854817979fcfb09e64c47362bb99d447f5537b02` | records/lprism/k37_40_v5/lbb3d_cert_lprism_k925.json (classes.0011.corrector_sha256) |
| 37/40 (v5), Theorem 9.14 | Gram matrices (Gm, Gr, Gd) | `cert_k925_G0011.npz` | 1,017,418 | `567f0e5f5791e6c52101e1163e35fe4369afe3f68ea59291ac9042df5b1f4038` | computed for this release |
| 93/100 (v4) | corrector | `corr_c93_0000.npz` | 2,777,655,879 | `3910367509b698d879115a26e114a2ce935bd523e24d4e59cec47c8f7c431130` | records/lprism/k93_100_v4/lbb3d_cert_lprism_k93.json (classes.0000.corrector_sha256) |
| 93/100 (v4) | Gram matrices (Gm, Gr, Gd) | `cert_k93_G0000.npz` | 665,508 | `e892796bd6a30ae8aebd9d250350a503258606d128386397051d6d3812b57edb` | computed for this release |
| 93/100 (v4) | corrector | `corr_c93_0001.npz` | 2,851,134,713 | `452bb935aa526b260e018e7d641dc317a1a1b5acc8edf545aecb9a747c64a907` | records/lprism/k93_100_v4/lbb3d_cert_lprism_k93.json (classes.0001.corrector_sha256) |
| 93/100 (v4) | Gram matrices (Gm, Gr, Gd) | `cert_k93_G0001.npz` | 691,198 | `95370416c37ff75dd67468502b418ec1f0bc2840288614769ed3326b5fe6ecf0` | computed for this release |
| 93/100 (v4) | corrector | `corr_c93_0010.npz` | 3,428,233,208 | `746aeb06ab4cdc8ed9c4e3911a42fbb144db0b6464410df37a37a2388cdf05e5` | records/lprism/k93_100_v4/lbb3d_cert_lprism_k93.json (classes.0010.corrector_sha256) |
| 93/100 (v4) | Gram matrices (Gm, Gr, Gd) | `cert_k93_G0010.npz` | 983,761 | `c803c788b0ac67e82021a0f203f92bd3c16ff1cbc6f8fc6371dc00632faa2ebe` | computed for this release |
| 93/100 (v4) | corrector | `corr_c93_0011.npz` | 3,449,904,107 | `0573efc4a0d01f8a553d697d4f89e28136b04c965402c5eb2cca16a16c932a83` | records/lprism/k93_100_v4/lbb3d_cert_lprism_k93.json (classes.0011.corrector_sha256) |
| 93/100 (v4) | Gram matrices (Gm, Gr, Gd) | `cert_k93_G0011.npz` | 1,017,212 | `b450b6b6a32c65f9972790b3b921c28ef4c8b7acd204e9a02a1e8ca8b426a412` | computed for this release |
| 47/50 (v4) | corrector | `corr_d1c0_0000_k94.npz` | 341,598,128 | `ad49289f19e28d028b4621f3d543f2a7f884eef53eb51d599186be7ec81a59c1` | records/lprism/k47_50_v4/lbb3d_cert_lprism_k94.json (classes.0000.corrector_sha256) |
| 47/50 (v4) | Gram matrices (Gm, Gr, Gd) | `cert_k94_G0000.npz` | 666,983 | `73e0136778189cc7b9ed3802ae2fa91234dbfd4306e63cb1722946f6bf5f29ba` | computed for this release |
| 47/50 (v4) | corrector | `corr_d1c0_0001_k94.npz` | 350,090,504 | `fbe0d8d920cc48b9f90e82fa87b4887af5d49265f0d8d1c740298b35a1478386` | records/lprism/k47_50_v4/lbb3d_cert_lprism_k94.json (classes.0001.corrector_sha256) |
| 47/50 (v4) | Gram matrices (Gm, Gr, Gd) | `cert_k94_G0001.npz` | 692,772 | `0c8bc3e4ed35d029fad14aa045429f97eb5d49d5d5a592bf4fe89e0b1c18a934` | computed for this release |
| 47/50 (v4) | corrector | `corr_d1c0_0010_k94.npz` | 421,842,038 | `2704eec7bad9b2b61ce1d6e139b113eeedacb736b08906ada438d2a1842d471d` | records/lprism/k47_50_v4/lbb3d_cert_lprism_k94.json (classes.0010.corrector_sha256) |
| 47/50 (v4) | Gram matrices (Gm, Gr, Gd) | `cert_k94_G0010.npz` | 985,679 | `168f1638ae197659ac3cabce6653241751d3400e39fb379fa3bf5a6b32b5c0cb` | computed for this release |
| 47/50 (v4) | corrector | `corr_d1c0_0011_k94.npz` | 423,044,238 | `e5131adb24dd267a7027a5fe72b3e9b84c17a4353629fb259e190ac03182ac2b` | records/lprism/k47_50_v4/lbb3d_cert_lprism_k94.json (classes.0011.corrector_sha256) |
| 47/50 (v4) | Gram matrices (Gm, Gr, Gd) | `cert_k94_G0011.npz` | 1,019,128 | `7930cbcfff1a673cbcd8b946f89c65119bf4ba35fbe2c7adb0d50583517916ca` | computed for this release |

Total: 24 files, 26.6 GB.
