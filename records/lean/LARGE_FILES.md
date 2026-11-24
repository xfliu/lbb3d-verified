# Lean: files not in the repository

Verifier exports, untrusted proposals and their gzip copies used by the Level-B checks (planar certificates of the
companion paper) and two duplicated export copies. They are identified by sha256; the Lean statements refer to these
files by name (see lean/lbbcheck/Lbbcheck/Cert*.lean and lean/lbbfull/data/SHA256SUMS). The proposal files
`prop_sqf64*`/`prop_sqf256*` are below 20 MB but are useless without the exports and were left out with them.
The source tarball lbbreliab_src.tgz is a redundant archive of the lean/lbbreliab sources.

| file | size (bytes) | sha256 | availability |
|---|---|---|---|
| lean/lbbcheck/data/lbbx_sqf256_n2_k3979_6250.txt | 66002353 | a5628fb71051cd5c09fdd799826b2ae0a306feed65fc03c6f1641908e1cdf3b5 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/data/lbbx_sqf64_n1_k15919_25000.txt | 64418708 | ab9816f87fe7da58fdcde17e203bb1dca6ec33e28201960c5e54905e831af330 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/data/prop_lsh_n2_k1019_1250.txt | 162945666 | 8a700dcaaa1619e7f10becb6122c69a397d6587711fc1c74bb46286e931771b9 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/data/prop_rect_n2_k3501_5000.txt | 76196390 | 139135d3fc0694ac7262366b809a56416239f13aab12552cd3112a526400c823 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/data/prop_sqf256_n2_k3979_6250.txt | 5963198 | 275ee15de1f7110da8fc1326a63c21710ffb7fe9857b9e58d95b790dcf838390 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/data/prop_sqf64_n1_k15919_25000.txt | 5986294 | 9f1af4667bb5409b044f20b4f70d4b7d3a4210b8a7334e7c8873e008ff936567 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/data/prop_sqh3_n2_k4761_5000.txt | 116422887 | 217195b05806daceaf65f4e46e67cdc841d34e980dbd5ab722f71930a86c8f92 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run/lbbx_sqf64_n1_k15919_25000.txt | 64418708 | ab9816f87fe7da58fdcde17e203bb1dca6ec33e28201960c5e54905e831af330 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run/prop_sqf64.txt | 5986294 | 9f1af4667bb5409b044f20b4f70d4b7d3a4210b8a7334e7c8873e008ff936567 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run256/lbbx_sqf256_n2_k3979_6250.txt | 66002353 | a5628fb71051cd5c09fdd799826b2ae0a306feed65fc03c6f1641908e1cdf3b5 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run_lsh_n2/lbbx_lsh_n2_k1019_1250.txt | 1903604036 | abaf172616a1feb87f50c62db4b35706d2f9f343c8e43ad43a572f12f03ec43e | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run_lsh_n2/lbbx_lsh_n2_k1019_1250.txt.gz | 878897185 | d16e498d3060adcff779c306572528ff43b759c751ee36e8fa8eaf676fa9adb5 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run_lsh_n2/prop_lsh_n2_k1019_1250.txt.gz | 69482789 | c905f34c7c221d71b6e42a769119ce2a6b6827ab13e5003552b18138b45353a3 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run_rect_n2/lbbx_rect_n2_k3501_5000.txt | 871125685 | 73f01b4a48e33a5bbc6ec4314284727e33c26a10b7c55cf7dd3cb3189eafabaf | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run_rect_n2/lbbx_rect_n2_k3501_5000.txt.gz | 401972382 | 7f492c8fefc0e5c5cc2fd5ab04e7f33e8cd237751c16e43fca24d9fcb431aa78 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run_rect_n2/prop_rect_n2_k3501_5000.txt.gz | 32535732 | 739b2ee490c78add432e13daf4c04ea580f54863a0b83235773cece38130b9bd | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run_sqh3_n2/lbbx_sqh3_n2_k4761_5000.txt | 1430550795 | 1a00481fd5d620e0f684f2f784608ea2cf2b828a3b8f6665d9c047928df4f2f2 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run_sqh3_n2/lbbx_sqh3_n2_k4761_5000.txt.gz | 660737148 | cf7efd3aff458d252e5c74450407c53a8bcbb9bc26500c00578409a1c776f5fb | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/run_sqh3_n2/prop_sqh3_n2_k4761_5000.txt.gz | 49390939 | 7e73bf5e8d7b6a22925948d4b0b89ea495fc1119420e1acaf785abcb052cda04 | available from the author on request; to be deposited on Zenodo |
| lean/lbbcheck/runreg64/lbbx_reg_k15919_25000.txt | 64418708 | ab9816f87fe7da58fdcde17e203bb1dca6ec33e28201960c5e54905e831af330 | available from the author on request; to be deposited on Zenodo |
| lean/lbbfull/data/lbbx_sqf256_n2_k3979_6250.txt | 66002353 | a5628fb71051cd5c09fdd799826b2ae0a306feed65fc03c6f1641908e1cdf3b5 | available from the author on request; to be deposited on Zenodo |
| lean/lbbfull/data/lbbx_sqf64_n1_k15919_25000.txt | 64418708 | ab9816f87fe7da58fdcde17e203bb1dca6ec33e28201960c5e54905e831af330 | available from the author on request; to be deposited on Zenodo |
| lean/lbbreliab/lbbreliab_src.tgz | 133071 | 2980a718814b7be9dd5dc0a610d04c810965d99768b1c8469523a4cded7bc5e5 | available from the author on request; to be deposited on Zenodo |
| lean/lbbreliab/build.log | 594316 | 152e79effa81eace8c1cc14177e6ab67f01c63812004b015d034793368f56660 | withheld from the tree: contains a third-party e-mail address in a dependency message; available from the author on request; to be deposited on Zenodo |
