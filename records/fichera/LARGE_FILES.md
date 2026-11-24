# Large files of the Fichera domain certificates (not in this repository)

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
| 169/200, Theorem 9.21 | corrector | `corr_c845_Q0.npz` | 3,333,669,346 | `f7710e1e01c0d03faed95c977e8972a0f15075a62a628e7d9e134d0215628256` | records/fichera/k169_200/lbb3d_cert_fichera_k845.json (classes.Q0.corrector_sha256) |
| 169/200, Theorem 9.21 | Gram matrices (Gm, Gr, Gd) | `cert_k845_GQ0.npz` | 3,781,907 | `0582d51ccebaf8c59f25e18fe749c70c78f73c526c3260cb55f12d43b4b21633` | records sha256 list (`lbb3d_fichera_G2_all.sha256`) and this release |
| 169/200, Theorem 9.21 | corrector | `corr_c845_S1.npz` | 458,944,206 | `57e035e10529089cd343f4c7655b693d71f5e08ced905ac830ebc6ca7f300483` | records/fichera/k169_200/lbb3d_cert_fichera_k845.json (classes.S1.corrector_sha256) |
| 169/200, Theorem 9.21 | Gram matrices (Gm, Gr, Gd) | `cert_k845_GS1.npz` | 627,065 | `bca0db3d3b7025051723b909dc796f268b0549aa4407d2268881ae378443ec3c` | records sha256 list (`lbb3d_fichera_G2_all.sha256`) and this release |
| 17/20, Remark B.8(f) | corrector | `corr_c85_S1.npz` | 458,865,053 | `95c166359a62863f97dd64b2a489d11d520da13d86cd3de0e128a2b4f490386f` | records/fichera/k17_20/lbb3d_cert_fichera_k85.json (classes.S1.corrector_sha256) |
| 17/20, Remark B.8(f) | Gram matrices (Gm, Gr, Gd) | `cert_k85_GS1.npz` | 627,133 | `e03f8a4adfb51e31524560d0bc44cdd5d024561ca79ccbb699e582d8156e0266` | records sha256 list (`lbb3d_fichera_G2_all.sha256`) and this release |
| 17/20, Remark B.8(f) | corrector | `corr_c85_Q0.npz` | 3,333,286,866 | `57413eb0cfd235ba9532ba1eaf145de36191bcc9e3c21f33eb4dccf7b792b855` | records/fichera/k17_20/lbb3d_cert_fichera_k85.json (classes.Q0.corrector_sha256) |
| 17/20, Remark B.8(f) | Gram matrices (Gm, Gr, Gd) | `cert_k85_GQ0.npz` | 3,782,289 | `de661614d31e567daf891a4258fe145fc69878fa95d8d6cd201e1b29c7bb5f96` | records sha256 list (`lbb3d_fichera_G2_all.sha256`) and this release |
| 87/100, Remark B.8(f) | corrector | `corr_c87_S1.npz` | 123,795,706 | `e9bf64e271b2eff8c44e445648f247877802193aca19013223144f7182eaa2f1` | records/fichera/k87_100/lbb3d_cert_fichera_k87.json (classes.S1.corrector_sha256) |
| 87/100, Remark B.8(f) | Gram matrices (Gm, Gr, Gd) | `cert_k87_GS1.npz` | 717,850 | `ed1653994ba0dc2d5fd7529d0511802cfda2170811d5b506f5f498fef2419e5b` | computed for this release |
| 87/100, Remark B.8(f) | corrector | `corr_c87_Q0.npz` | 885,885,633 | `affc5625725581fb1ae12fe29a29bab8d4ed19816eef1104821f6d46a2328e18` | records/fichera/k87_100/lbb3d_cert_fichera_k87.json (classes.Q0.corrector_sha256) |
| 87/100, Remark B.8(f) | Gram matrices (Gm, Gr, Gd) | `cert_k87_GQ0.npz` | 4,231,062 | `78bb92022f4166089901370edecb0dd74fce081c2703a762f3211c81defe0665` | computed for this release |
| 9/10, Remark B.8(f) | corrector | `corr_c90_S1.npz` | 123,689,655 | `2ad83bf5142884a6686c30129e95b984cd4fc3817f179d24936f3953a4615a5b` | records/fichera/k9_10/lbb3d_cert_fichera_k90.json (classes.S1.corrector_sha256) |
| 9/10, Remark B.8(f) | Gram matrices (Gm, Gr, Gd) | `cert_k90_GS1.npz` | 718,095 | `d7514895bfb911ff6fac0313d9408cead14a209fc8a6ab51e787732d5bae796b` | computed for this release |
| 9/10, Remark B.8(f) | corrector | `corr_c90_Q0.npz` | 885,913,828 | `094ef4faf9c8b9a5f557323c555bb0d0456c95f46fa44287c300e54337352b2f` | records/fichera/k9_10/lbb3d_cert_fichera_k90.json (classes.Q0.corrector_sha256) |
| 9/10, Remark B.8(f) | Gram matrices (Gm, Gr, Gd) | `cert_k90_GQ0.npz` | 4,230,400 | `a726813be35b686f24cf1593c2462929a190c7b0ee24308bd553ee3245f8126a` | computed for this release |
| corrupted-corrector self-check at 17/20 (Remark B.8(b)) | corrector (unperturbed input of the --corrupt test) | `corr_G2_Q0_k85_c3.npz` | 3,333,957,839 | `824d7e2e32edec8bef4620a9327729a6d5e72221a3441a5e9bb40ed5f4aff625` | records/fichera/common/lbb3d_fichera_G2_all.sha256 |
| corrupted-corrector self-check at 17/20 (Remark B.8(b)) | corrector (unperturbed input of the --corrupt test) | `corr_G2_S1_k85_c3.npz` | 458,867,760 | `258c689800a8c3a38084742d427a05bdc1630123862561a42aef412c445f64b1` | records/fichera/common/lbb3d_fichera_G2_all.sha256 |

Total: 18 files, 13.4 GB.
