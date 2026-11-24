# Large files of the box (0,2)x(0,1)^2 certificates (not in this repository)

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
| 87/100 (r3), Theorem 9.8 | corrector | `corr_B20_000.npz` | 575,360,085 | `e68a4639ac7f6bd5310a5efe516c17d71ce9b124616c84e2928966f17167aef7` | records/box/r3_k87_100/lbb3d_cert_box_B20_k87_r3.json (classes.000.corrector_sha256) |
| 87/100 (r3), Theorem 9.8 | Gram matrices (Gm, Gr, Gd) | `cert_r3_B20_all_87_100_G000.npz` | 922,118 | `861b4c2b64038b8378260de1de565d34924c51d554663090587bea0181b8d74c` | computed for this release |
| 87/100 (r3), Theorem 9.8 | corrector | `corr_B20_100.npz` | 581,033,947 | `ce1173c204b8ac01cffba5936e4d83f6528a93c365dda15d8621d021b3a02f23` | records/box/r3_k87_100/lbb3d_cert_box_B20_k87_r3.json (classes.100.corrector_sha256) |
| 87/100 (r3), Theorem 9.8 | Gram matrices (Gm, Gr, Gd) | `cert_r3_B20_all_87_100_G100.npz` | 937,142 | `b344cb0a6d192599ca04f0a1372d7dc446c39c2fb84c438a71767dee1391a4f1` | computed for this release |
| 87/100 (r3), Theorem 9.8 | corrector | `corr_B20_010.npz` | 622,775,136 | `20ab24115c4e4363f7cddfe03a82e474f4f53c42e09af9024d2226896efbce0b` | records/box/r3_k87_100/lbb3d_cert_box_B20_k87_r3.json (classes.010.corrector_sha256) |
| 87/100 (r3), Theorem 9.8 | Gram matrices (Gm, Gr, Gd) | `cert_r3_B20_all_87_100_G010.npz` | 1,100,223 | `3196145c60026fcef547dc860d7dfa8720c9efe8fd31565fe2c7a92fffa91591` | computed for this release |
| 87/100 (r3), Theorem 9.8 | corrector | `corr_B20_110.npz` | 623,440,512 | `811b380dd33da7117d45157a2e5ce56a970eb378242c15d01fd2a718173f6cbe` | records/box/r3_k87_100/lbb3d_cert_box_B20_k87_r3.json (classes.110.corrector_sha256) |
| 87/100 (r3), Theorem 9.8 | Gram matrices (Gm, Gr, Gd) | `cert_r3_B20_all_87_100_G110.npz` | 1,100,257 | `e51e26c426ae976cfd8c1896663c904a145fd0f70cc711949cd1271332ec9310` | computed for this release |
| 87/100 (r3), Theorem 9.8 | corrector | `corr_B20_011.npz` | 647,245,432 | `75c88e7d5d891a17e96c0c74429ec6018b37f86bde3cb5603fabb5acc4823ab5` | records/box/r3_k87_100/lbb3d_cert_box_B20_k87_r3.json (classes.011.corrector_sha256) |
| 87/100 (r3), Theorem 9.8 | Gram matrices (Gm, Gr, Gd) | `cert_r3_B20_all_87_100_G011.npz` | 1,273,849 | `236bda1c8c3a3c344d6484148ab6edc2589cd6901d5303e1fa9056f75d644b42` | computed for this release |
| 87/100 (r3), Theorem 9.8 | corrector | `corr_B20_111.npz` | 655,438,511 | `3054acbdb7fbdf483e2edb9b9696e9fdd24968738880a01e9e54b8a9fc0159e9` | records/box/r3_k87_100/lbb3d_cert_box_B20_k87_r3.json (classes.111.corrector_sha256) |
| 87/100 (r3), Theorem 9.8 | Gram matrices (Gm, Gr, Gd) | `cert_r3_B20_all_87_100_G111.npz` | 1,300,511 | `b0db0adf160acfbdbd553e33a3198277c8319deac40a1e4acd0f34b7235f5cea` | computed for this release |

Total: 12 files, 3.7 GB.
