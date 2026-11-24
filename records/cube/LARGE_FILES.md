# Large files of the cube certificates (not in this repository)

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
| 39/50 (n=16) | corrector | `corrM2_000.npz` | 237,794,660 | `e21a01d48a7fe2b58e4c80a62f441783ad533ca65867946779cc9397bb2e241e` | records/cube/r5_k39_50/logs/cert_k78.json (classes.000.corrector_sha256) |
| 39/50 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k78_G000.npz` | 144,378 | `7c2731c0684cfbd171cfdfbf65e5e0e5f9f1f4044078bc88e5ebbc00d304c08c` | computed for this release |
| 39/50 (n=16) | corrector | `corrM2_100.npz` | 253,661,607 | `9c272e8a41f6f2650662b85cb684f47991ca40776cc91fdbd254c962469c4aa9` | records/cube/r5_k39_50/logs/cert_k78.json (classes.100.corrector_sha256) |
| 39/50 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k78_G100.npz` | 210,864 | `7676ecc876473fb2b32f235ec3479d0fc6569e7fc02ca454a0cdc08773114ba1` | computed for this release |
| 39/50 (n=16) | corrector | `corrM2_110.npz` | 263,346,632 | `0450b58634056d155fd8d7b06ce20575cb44a3c7018b99a24c971d2524de5b75` | records/cube/r5_k39_50/logs/cert_k78.json (classes.110.corrector_sha256) |
| 39/50 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k78_G110.npz` | 220,129 | `3ddc534955b0b4c53f6c5e6527b8c0b2406c9b74a02d5c62f3858950b84da795` | computed for this release |
| 39/50 (n=16) | corrector | `corrM2_111.npz` | 280,031,661 | `57f78f8bbaef8e10a48e37a8af7d469bbc5b36e9699ab38962cd173d14338591` | records/cube/r5_k39_50/logs/cert_k78.json (classes.111.corrector_sha256) |
| 39/50 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k78_G111.npz` | 234,354 | `69d752b07411dcf4ae7a9ac0c5308815278560fccb366c990989f58be2367120` | computed for this release |
| 77/100 (n=16) | corrector | `corr770_000.npz` | 235,679,827 | `d120965351f9735f49b7be2df17832f7e799fb399e6f9709e852e94c9012a2b1` | records/cube/r6/logs/cert_k770.json (classes.000.corrector_sha256) |
| 77/100 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k770_G000.npz` | 147,739 | `be2c90879810c71e6fd421f6d2ae70a3d038838eed283c8795efc96f8f2b0a56` | computed for this release |
| 77/100 (n=16) | corrector | `corr770_100.npz` | 250,791,263 | `b2eee595b1579241d2c83622c78a92d8cdcb6d61f48a130074bf62d22fb0f9c3` | records/cube/r6/logs/cert_k770.json (classes.100.corrector_sha256) |
| 77/100 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k770_G100.npz` | 211,876 | `c2137121f9a24e3f2fc36e11acfc2f03d2fa5ad618e3c9bf3d26a93e9232212d` | computed for this release |
| 77/100 (n=16) | corrector | `corr770_110.npz` | 259,961,481 | `e74b87badb6f744d575f82f25c4b1fab92f574de9a2f1a94efa498e6460d67cc` | records/cube/r6/logs/cert_k770.json (classes.110.corrector_sha256) |
| 77/100 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k770_G110.npz` | 222,946 | `5b2509aee8f374b83f0862800c55ebfe229d4c1d170b64356fbfda12bf0625fc` | computed for this release |
| 77/100 (n=16) | corrector | `corr770_111.npz` | 280,377,992 | `4eeb94b0df5d2128c1b1eed2446378a7c0c15f54874fd3d8ac38f5f94d4530d1` | records/cube/r6/logs/cert_k770.json (classes.111.corrector_sha256) |
| 77/100 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k770_G111.npz` | 237,956 | `b52263cce29879db400d5abb4dbde73d4c3909b104fb2d9f0a920beee71045e4` | computed for this release |
| 1537/2000 (n=16) classes 000,100 | corrector | `corr7685_000.npz` | 234,810,108 | `7e4d2c3c17efa04302a002e094ad6c30ffbc2b26906ed3e42c623e2b57ec649d` | records/cube/r6/logs/cert_k7685.json (classes.000.corrector_sha256) |
| 1537/2000 (n=16) classes 000,100 | Gram matrices (Gm, Gr, Gd) | `cert_k7685_G000.npz` | 150,664 | `99485a528597bf874804f294e8065ee621f6cdf39d669b071b992439015bd87e` | computed for this release |
| 1537/2000 (n=16) classes 000,100 | corrector | `corr7685_100.npz` | 249,482,790 | `cb8804b0079e15ebf25788e3ae6fe6b23382e15ac805c4de91eb541f31f993bc` | records/cube/r6/logs/cert_k7685.json (classes.100.corrector_sha256) |
| 1537/2000 (n=16) classes 000,100 | Gram matrices (Gm, Gr, Gd) | `cert_k7685_G100.npz` | 213,101 | `8d62ac6c579b344652dd3b313f0ee4b04021d14437b0e37eff87980b96625d70` | computed for this release |
| 1537/2000 (n=16) | corrector | `corr7685_110.npz` | 258,421,504 | `239e17a472d9a4f15b5e7810995ea6003ba683147be2f986078450c2f4abb842` | records/cube/r6/logs/cert_k7685_c110.json (classes.110.corrector_sha256) |
| 1537/2000 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k7685_c110_G110.npz` | 226,152 | `b65aef4cc5736ac5342426bbfc87cf2a9ac4fdf717b498fe3591741c8ae21bfe` | computed for this release |
| 1537/2000 (n=16) | corrector | `corr7685_111.npz` | 280,507,692 | `4eca9bbe4fa8f17bfa0aa37fc4971dd972b0c0dee64c21c9089d819c10b20d93` | records/cube/r6/logs/cert_k7685_c111.json (classes.111.corrector_sha256) |
| 1537/2000 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k7685_c111_G111.npz` | 242,288 | `0d12caf583fd7daf7d9eafcff7cc19614b26e3fc8db3497b96551a4b6b754ffb` | computed for this release |
| 769/1000 (n=16) | corrector | `corr769_000.npz` | 235,144,201 | `7df400f2f99bc7bd266b31a3d3c44c9796bb1f0a1c9b1375c600f3835a545f2c` | records/cube/r6/logs/cert_k769_c000.json (classes.000.corrector_sha256) |
| 769/1000 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k769_c000_G000.npz` | 148,592 | `6ec7592e19babdea08c695151dd78785d8aebe966ab31ed29ddb79844b362ac4` | computed for this release |
| 1537/2000 (n=32) | corrector | `corrN32_7685_000.npz` | 1,129,166,809 | `153e4a4f68d436906fa9aa77dc6c8d9298e9c08e940e3f1b9e3fafbab8da722d` | records/cube/r6/logs/cert_n32_k7685_c000.json (classes.000.corrector_sha256) |
| 1537/2000 (n=32) | Gram matrices (Gm, Gr, Gd) | `cert_n32_k7685_c000_G000.npz` | 1,009,619 | `a13e5a8cba9441f1ccf820302163376bfdba579136ac9ed8f6b7b82ee86747b8` | computed for this release |
| 96/125 (n=32), Theorem 6.1 | corrector | `corrN32_768_000.npz` | 1,127,829,593 | `4e6c92108de0950c4a26146c86b74d8bacd62a71e2377198afd2b7e98c64e123` | records/cube/r6/logs/cert_n32_k768_c000.json (classes.000.corrector_sha256) |
| 96/125 (n=32), Theorem 6.1 | Gram matrices (Gm, Gr, Gd) | `cert_n32_k768_c000_G000.npz` | 1,014,480 | `4f1ea12ae38f6705759640e9c8fb7b808e50e794fea258a8a3f0028ba86e4ea8` | computed for this release |
| 7681/10000 (n=16); uses the 1537/2000 correctors | Gram matrices (Gm, Gr, Gd) | `sc3_nearfloor_k7681_c000_G000.npz` | 155,113 | `cae1d116497d96fb9103d65c91cc30a5baaaf9d72b456243dc0891b63652cc80` | computed for this release |
| 769/1000 (n=16) | corrector | `corr769_100.npz` | 249,992,861 | `feb9c5c38e4582d6cf76cd135ec088245ea08c2a6ef106deaeac22613e004c63` | records/cube/r6/logs/cert_k769_c100.json (classes.100.corrector_sha256) |
| 769/1000 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k769_c100_G100.npz` | 212,273 | `fe9696a02a2f00693f7fa3e16899ecfe956eaa6e50782a9eb2c3915bb922fd76` | computed for this release |
| 1537/2000 (n=32) | corrector | `corrN32_7685_100.npz` | 1,144,501,036 | `2b8c3cdbb1c96804823f988773af550803170238e52d6d86cd1c63bcfec9f8eb` | records/cube/r6/logs/cert_n32_k7685_c100.json (classes.100.corrector_sha256) |
| 1537/2000 (n=32) | Gram matrices (Gm, Gr, Gd) | `cert_n32_k7685_c100_G100.npz` | 1,218,353 | `5e22b1ff822fe47825d80f998cb689b52fedf661699dced4f39f698970f9e193` | computed for this release |
| 96/125 (n=32), Theorem 6.1 | corrector | `corrN32_768_100.npz` | 1,142,902,018 | `dcbf17a012e4a1d627fcefb17fecf080a471e78e534821fd2b868eaa62a15766` | records/cube/r6/logs/cert_n32_k768_c100.json (classes.100.corrector_sha256) |
| 96/125 (n=32), Theorem 6.1 | Gram matrices (Gm, Gr, Gd) | `cert_n32_k768_c100_G100.npz` | 1,219,578 | `1757226b67254ee5e89cde7d707d80e53dbbd073d6e28df4e1256d298ade2e7d` | computed for this release |
| 7681/10000 (n=16); uses the 1537/2000 correctors | Gram matrices (Gm, Gr, Gd) | `sc3_nearfloor_k7681_c100_G100.npz` | 215,229 | `a255d7bae276cfad49f94385a9c9381ba1276338d291c241614d1c7da2b7b0c3` | computed for this release |
| 769/1000 (n=16) | corrector | `corr769_110.npz` | 259,023,768 | `fe26ad38b83256d65ea87e358b38546f809f93ec523c51c69b3afaedf21f1e53` | records/cube/r6/logs/cert_k769_c110.json (classes.110.corrector_sha256) |
| 769/1000 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k769_c110_G110.npz` | 223,947 | `9fe2d34fcb2b22902f5135e64ba2ae35280c43d6a007c2db56c1e0d4f8b4a829` | computed for this release |
| 1537/2000 (n=32) | corrector | `corrN32_7685_110.npz` | 1,133,449,318 | `3a92d73c7581130f692058924a2b2f1447eddfe7c9aaa7fc21213c5cbdccd69f` | records/cube/r6/logs/cert_n32_k7685_c110.json (classes.110.corrector_sha256) |
| 1537/2000 (n=32) | Gram matrices (Gm, Gr, Gd) | `cert_n32_k7685_c110_G110.npz` | 1,236,493 | `39b540ae96d6ffd5afd5f921a5f75422474cbec3ad81e3ef34a62d78a27a2dbc` | computed for this release |
| 96/125 (n=32), Theorem 6.1 | corrector | `corrN32_768_110.npz` | 1,131,728,623 | `df589601784f0bc61b281ca57e2a289033304debb08187982a718aa6f1287b63` | records/cube/r6/logs/cert_n32_k768_c110.json (classes.110.corrector_sha256) |
| 96/125 (n=32), Theorem 6.1 | Gram matrices (Gm, Gr, Gd) | `cert_n32_k768_c110_G110.npz` | 1,241,500 | `045b71b255204d190b4d9099dd2c3e82d45a0162be785e816b408ca9620e7aa6` | computed for this release |
| 7681/10000 (n=16); uses the 1537/2000 correctors | Gram matrices (Gm, Gr, Gd) | `sc3_nearfloor_k7681_c110_G110.npz` | 230,961 | `2ea8c3689de9ac164a9c3a920e4cf9e181bad8767eff6afb3cfcd716b509b05f` | computed for this release |
| 769/1000 (n=16) | corrector | `corr769_111.npz` | 280,441,153 | `01360c203705a4550383b7def7361af06c9ab29df19ce95e71b9f169d14d92c6` | records/cube/r6/logs/cert_k769_c111.json (classes.111.corrector_sha256) |
| 769/1000 (n=16) | Gram matrices (Gm, Gr, Gd) | `cert_k769_c111_G111.npz` | 239,689 | `830a9f541d224f8330455cde85c35cc0e978cbe837b25377294cc81fc8afbbd4` | computed for this release |
| 1537/2000 (n=32) | corrector | `corrN32_7685_111.npz` | 1,182,618,876 | `159fa9cadccc1b80638cc32f159ea8a6928c926c454a95e66575cae63db90b95` | records/cube/r6/logs/cert_n32_k7685_c111.json (classes.111.corrector_sha256) |
| 1537/2000 (n=32) | Gram matrices (Gm, Gr, Gd) | `cert_n32_k7685_c111_G111.npz` | 1,245,804 | `4b021905340d370a4b08e2d0c015b42e5548f30c69198507a605bbc8060fea9b` | computed for this release |
| 96/125 (n=32), Theorem 6.1 | corrector | `corrN32_768_111.npz` | 1,182,574,161 | `c9e73f5e008b45c7c14fe9231eba66a7881f82c80785cad7fbbbd4932a1ea74e` | records/cube/r6/logs/cert_n32_k768_c111.json (classes.111.corrector_sha256) |
| 96/125 (n=32), Theorem 6.1 | Gram matrices (Gm, Gr, Gd) | `cert_n32_k768_c111_G111.npz` | 1,252,101 | `4396a605d9438ecd223b76ceb97785eafdb61457d4f7fdfe60fe646beb3e314f` | computed for this release |
| 7681/10000 (n=16); uses the 1537/2000 correctors | Gram matrices (Gm, Gr, Gd) | `sc3_nearfloor_k7681_c111_G111.npz` | 248,459 | `31a516bd4f1be6de7c52e920d86853eecc37bff5083abc534dcdc83209348933` | computed for this release |

Total: 52 files, 13.3 GB.
