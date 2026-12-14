# Change Log
All notable changes to this project will be documented in this file.
This project adheres to [Semantic Versioning](http://semver.org/).

## [8.13.1](https://github.com/varlociraptor/varlociraptor/compare/v8.13.0...v8.13.1) (2026-12-04)


### Bug Fixes

* allow events given to --as-artifact to be missing ([c50d8c5](https://github.com/varlociraptor/varlociraptor/commit/c50d8c53b1cdbce65499e5a6e31d82cb9d690c5b))

## [8.13.0](https://github.com/varlociraptor/varlociraptor/compare/v8.12.1...v8.13.0) (2026-11-24)


### Features

* --subsets argument for fdr-control, allowing to specify adjacent subsets of events that shall pass the FDR threshold together ([#584](https://github.com/varlociraptor/varlociraptor/issues/584)) ([50936cf](https://github.com/varlociraptor/varlociraptor/commit/50936cfb328fc40f0d36c5c573e543e8c4443dbb))
* allow specification of --artifact-as in FDR control, enabling to consider the artifact event as part of another event; allow specification of --as-artifact, enabling to consider any other event as part of the artifact event during FDR control ([#585](https://github.com/varlociraptor/varlociraptor/issues/585)) ([b2bdb5a](https://github.com/varlociraptor/varlociraptor/commit/b2bdb5a4600c1a3ccfa15382b698f018655d7653))

## [8.12.1](https://github.com/varlociraptor/varlociraptor/compare/v8.12.0...v8.12.1) (2026-11-19)


### Bug Fixes

* fix recursive formula expression expansion; add 3 ffpe FN testcases from seqc2 pm4onco benchmark and fix them ([#586](https://github.com/varlociraptor/varlociraptor/issues/586)) ([e71355d](https://github.com/varlociraptor/varlociraptor/commit/e71355dc54f9f965f0d338bda18071d5a1552689))

## [8.12.0](https://github.com/varlociraptor/varlociraptor/compare/v8.11.0...v8.12.0) (2026-10-17)


### Features

* support fragment end bias setting per sample in scenario ([#581](https://github.com/varlociraptor/varlociraptor/issues/581)) ([5b5d41c](https://github.com/varlociraptor/varlociraptor/commit/5b5d41cc8ab99b31bee23eeb1f32134b4cb90c3e))


### Bug Fixes

* handle skipped cytosines in methylation MM tag according to skip flag ([#578](https://github.com/varlociraptor/varlociraptor/issues/578)) ([25d6b21](https://github.com/varlociraptor/varlociraptor/commit/25d6b214152f58cc1d17575171a57a5c32845690))

## [8.11.0](https://github.com/varlociraptor/varlociraptor/compare/v8.10.0...v8.11.0) (2026-10-16)


### Features

* Add testcase from pm4onco seqc2 ffpe  benchmark for 1:154466505 ([#575](https://github.com/varlociraptor/varlociraptor/issues/575)) ([ad0e263](https://github.com/varlociraptor/varlociraptor/commit/ad0e263b6743ef71b518fa957bd0ec95211fabd6))
* Add testcase from pm4onco seqc2 ffpe  benchmark for 19:54638714 ([#573](https://github.com/varlociraptor/varlociraptor/issues/573)) ([c8c54ef](https://github.com/varlociraptor/varlociraptor/commit/c8c54ef9fda00c055f58170a9ab162166f797fa6))
* Add testcase from pm4onco seqc2 ffpe  benchmark for 8:11324507 ([#571](https://github.com/varlociraptor/varlociraptor/issues/571)) ([4348b1f](https://github.com/varlociraptor/varlociraptor/commit/4348b1fe807b861a1a61f8008281dc36aacc4b78))
* report fragment end bias in output BCF; obtain major fragment end independently for left and right side of fragments; add testcase from pm4onco seqc2 ffpe benchmark for 3:195784926 ([#572](https://github.com/varlociraptor/varlociraptor/issues/572)) ([f576840](https://github.com/varlociraptor/varlociraptor/commit/f57684017bc10b6420e255fd459a1993b3f5ce29))
* support for optional fragment end bias detection (identifies likely FFPE artifacts) ([#580](https://github.com/varlociraptor/varlociraptor/issues/580)) ([f167749](https://github.com/varlociraptor/varlociraptor/commit/f167749a22a05588ec91dd547c10ab20f2fda0ab))


### Bug Fixes

* fixed expected error rate calculation; added ability to test all records in a testcase; confirmed that atomized variants are correctly not called as somatic in testcase test_seqc2_ffpe_1_3900324 ([#574](https://github.com/varlociraptor/varlociraptor/issues/574)) ([42d85a1](https://github.com/varlociraptor/varlociraptor/commit/42d85a1a1c990dc1d9bb1ca66ff06fcedff92dec))

## [8.10.0](https://github.com/varlociraptor/varlociraptor/compare/v8.9.5...v8.10.0) (2026-10-07)


### Features

* **grammar:** verify pairwise event disjointness at scenario compilation ([#558](https://github.com/varlociraptor/varlociraptor/issues/558)) ([7fae288](https://github.com/varlociraptor/varlociraptor/commit/7fae288288ae284cf35e945ec277218e2b6e5fb5))


### Bug Fixes

* correct borders for vaf splitting ([#545](https://github.com/varlociraptor/varlociraptor/issues/545)) ([6126679](https://github.com/varlociraptor/varlociraptor/commit/6126679abc9463b90922c6d8ea9450632f99bfff))
* properly respect left exclusiveness of VAF ranges when shortcutting on integration over such intervals in case of clear reference allele evidence ([#576](https://github.com/varlociraptor/varlociraptor/issues/576)) ([5ebc6c7](https://github.com/varlociraptor/varlociraptor/commit/5ebc6c7cfe441c606f5a3fd80e2169189651241b))


### Performance Improvements

* avoid logging every non-coding variant when estimating mutational burden ([#546](https://github.com/varlociraptor/varlociraptor/issues/546)) ([f9810d2](https://github.com/varlociraptor/varlociraptor/commit/f9810d2455976fd13850afa292e0326a416b1a55))
* bump to rust-bio 4.2.0 ([#569](https://github.com/varlociraptor/varlociraptor/issues/569)) ([35a7fba](https://github.com/varlociraptor/varlociraptor/commit/35a7fba3ba044a1964c27d653446fa8e7b407c55))
* bump to rust-bio 4.2.1 ([#577](https://github.com/varlociraptor/varlociraptor/issues/577)) ([8338070](https://github.com/varlociraptor/varlociraptor/commit/83380707dcd8309fa51fad49e460772e7b7b7bc9))
* **preprocess:** read through gaps of up to 10 kb instead of refetching ([#563](https://github.com/varlociraptor/varlociraptor/issues/563)) ([2f46a80](https://github.com/varlociraptor/varlociraptor/commit/2f46a801fe84889dfaa42b80014d0b78008a6ed8))
* update rust-bio dependency to version 4.1.0 ([#567](https://github.com/varlociraptor/varlociraptor/issues/567)) ([b0f22ec](https://github.com/varlociraptor/varlociraptor/commit/b0f22eccbd428becb3fcde84c0a23e6ca887a5da))

## [8.9.5](https://github.com/varlociraptor/varlociraptor/compare/v8.9.4...v8.9.5) (2026-02-10)


### Bug Fixes

* ensure that dummy third alleles also work in repetitive regions; stop estimating artifact gap extensions via looking at true extensions in the data, instead estimate them from gap openings, which is more robust since we have more data for that ([#543](https://github.com/varlociraptor/varlociraptor/issues/543)) ([a68a10e](https://github.com/varlociraptor/varlociraptor/commit/a68a10e8595ffcf7bebb8ff3625932714f3f7e5e))

## [8.9.4](https://github.com/varlociraptor/varlociraptor/compare/v8.9.3...v8.9.4) (2026-02-06)


### Bug Fixes

* always report non-zero edit dist against alt allele if it exceeds the edit dist against the ref allele ([#537](https://github.com/varlociraptor/varlociraptor/issues/537)) ([bea854b](https://github.com/varlociraptor/varlociraptor/commit/bea854bf2843443eb0ab41eee49efe44b2ea85fb))
* ensure that discrete VAFs are reported in the AFD field even if they are not part of the maximum likelihood AF estimate ([#540](https://github.com/varlociraptor/varlociraptor/issues/540)) ([d35bc5b](https://github.com/varlociraptor/varlociraptor/commit/d35bc5b5dc387efd8fef1ddbea820783a2013425))
* only output alt edit dist if the observation supports the ALT allele ([#539](https://github.com/varlociraptor/varlociraptor/issues/539)) ([013eb5d](https://github.com/varlociraptor/varlociraptor/commit/013eb5d43cae9fd809dd94bdf729afb8c100f8c2))

## [8.9.3](https://github.com/varlociraptor/varlociraptor/compare/v8.9.2...v8.9.3) (2026-01-14)


### Bug Fixes

* in case no alt mappings are provided by the aligner, still detect systematic association of bad MAPQ with the ALT allele ([#534](https://github.com/varlociraptor/varlociraptor/issues/534)) ([3e3a829](https://github.com/varlociraptor/varlociraptor/commit/3e3a829954611983624bfd06a58e05303ab952a7))

## [8.9.2](https://github.com/varlociraptor/varlociraptor/compare/v8.9.1...v8.9.2) (2026-01-12)


### Bug Fixes

* ensure that log2fc constraints come first in any conjunction or disjunction ([#532](https://github.com/varlociraptor/varlociraptor/issues/532)) ([6b0bfb0](https://github.com/varlociraptor/varlociraptor/commit/6b0bfb09d179feb5fbcaf59f4bff37e70a5e6763))

## [8.9.1](https://github.com/varlociraptor/varlociraptor/compare/v8.9.0...v8.9.1) (2025-11-26)


### Bug Fixes

* index out of bounds for supplementary annotated alignments ([#528](https://github.com/varlociraptor/varlociraptor/issues/528)) ([08e844a](https://github.com/varlociraptor/varlociraptor/commit/08e844a31ec677b1449946cbaf7f7719f638ed8a))

## [8.9.0](https://github.com/varlociraptor/varlociraptor/compare/v8.8.2...v8.9.0) (2025-11-13)


### Features

* add support for methylation calling ([#493](https://github.com/varlociraptor/varlociraptor/issues/493)) ([b4f3b28](https://github.com/varlociraptor/varlociraptor/commit/b4f3b280ddc39371b9bee4d8ac2c04708be8eb9b))
* Allow methylation candidates motif search ([#522](https://github.com/varlociraptor/varlociraptor/issues/522)) ([56f2281](https://github.com/varlociraptor/varlociraptor/commit/56f22817595f8cd0775d380de623267c79c6bf8e))

## [8.8.2](https://github.com/varlociraptor/varlociraptor/compare/v8.8.1...v8.8.2) (2025-11-07)


### Bug Fixes

* ** #519 :** add color setting to subcommands that were missing. ([#520](https://github.com/varlociraptor/varlociraptor/issues/520)) ([b47752d](https://github.com/varlociraptor/varlociraptor/commit/b47752d1fd2f3231695e4ad471a474efe761e60b))
* fix invalid mate in testcase generation ([#524](https://github.com/varlociraptor/varlociraptor/issues/524)) ([835cb6c](https://github.com/varlociraptor/varlociraptor/commit/835cb6c09df9f03e0556d0e490da415d578a6aeb))

## [8.8.1](https://github.com/varlociraptor/varlociraptor/compare/v8.8.0...v8.8.1) (2025-10-01)


### Bug Fixes

* output DP=0 in case of missing data ([#516](https://github.com/varlociraptor/varlociraptor/issues/516)) ([99f88e9](https://github.com/varlociraptor/varlociraptor/commit/99f88e9a64c6344c8b8f3d6fdaf786aa5e9cc747))

## [8.8.0](https://github.com/varlociraptor/varlociraptor/compare/v8.7.4...v8.8.0) (2025-09-30)


### Features

* allow outputting mutational burden as TSV table ([#514](https://github.com/varlociraptor/varlociraptor/issues/514)) ([83e79b9](https://github.com/varlociraptor/varlociraptor/commit/83e79b9b616aaf2f3f4f1112cd0d4f194e6352a4))

## [8.7.4](https://github.com/varlociraptor/varlociraptor/compare/v8.7.3...v8.7.4) (2025-09-02)


### Bug Fixes

* improved CLI help messages ([fb9a608](https://github.com/varlociraptor/varlociraptor/commit/fb9a60858d6d4abfc41462f213e30ad39a59c042))


### Performance Improvements

* restrict formula evaluation recursion by allowed values according to log2fc operands ([#513](https://github.com/varlociraptor/varlociraptor/issues/513)) ([3dc3074](https://github.com/varlociraptor/varlociraptor/commit/3dc3074b5146aaf8d866cd33a678e26d156a329e))

## [8.7.3](https://github.com/varlociraptor/varlociraptor/compare/v8.7.2...v8.7.3) (2025-05-23)


### Bug Fixes

* consider leading hardclips when calculating read position ([#510](https://github.com/varlociraptor/varlociraptor/issues/510)) ([0185daf](https://github.com/varlociraptor/varlociraptor/commit/0185daf9d7feb9e83686e8bfd36d8188f3edc0ca))
* fix bug in read position bias estimation leading to erroneous zero probabilities in case of reads of length 1 (leading to a FloatIsNaN error during calling) ([#508](https://github.com/varlociraptor/varlociraptor/issues/508)) ([aa1471a](https://github.com/varlociraptor/varlociraptor/commit/aa1471ae07654d55146d029e12792d784eb47a4b))

## [8.7.2](https://github.com/varlociraptor/varlociraptor/compare/v8.7.1...v8.7.2) (2025-05-15)


### Bug Fixes

* fixed handling of read position information when merging read pairs ([#505](https://github.com/varlociraptor/varlociraptor/issues/505)) ([44aefa9](https://github.com/varlociraptor/varlociraptor/commit/44aefa90c4798fdd26609de7884bbfe5e4408b19))

## [8.7.1](https://github.com/varlociraptor/varlociraptor/compare/v8.7.0...v8.7.1) (2025-03-05)


### Bug Fixes

* properly handle non-informative reads when dealing with strand bias (they don't prefer any option in that case). ([#498](https://github.com/varlociraptor/varlociraptor/issues/498)) ([87e9012](https://github.com/varlociraptor/varlociraptor/commit/87e90123b6bb0b89bebe9a0913155a7df63182fb))

## [8.7.0](https://github.com/varlociraptor/varlociraptor/compare/v8.6.1...v8.7.0) (2025-02-26)


### Features

* add option --smart-retain-artifacts, allowing to retain artifacts instead of treating them like absent calls in smart fdr control mode ([#496](https://github.com/varlociraptor/varlociraptor/issues/496)) ([b018630](https://github.com/varlociraptor/varlociraptor/commit/b0186306a7691258bcd9aa56d3af536afdd46df7))

## [8.6.1](https://github.com/varlociraptor/varlociraptor/compare/v8.6.0...v8.6.1) (2025-02-14)


### Bug Fixes

* read position bias causing biased allele frequency estimates ([#490](https://github.com/varlociraptor/varlociraptor/issues/490)) ([d1dc6e5](https://github.com/varlociraptor/varlociraptor/commit/d1dc6e5c561e462e1eb634d58c3bbf21a6d4a753))
* require symmetry homopolymer indels around variant site for considering it a potential homopolymer error ([#489](https://github.com/varlociraptor/varlociraptor/issues/489)) ([14fd0ff](https://github.com/varlociraptor/varlociraptor/commit/14fd0ff5869858abfeea750d9852f54a63c3d457))

## [8.6.0](https://github.com/varlociraptor/varlociraptor/compare/v8.5.1...v8.6.0) (2025-01-14)


### Features

* support for per variant prior heterozygosity or somatic mutation rates ([#448](https://github.com/varlociraptor/varlociraptor/issues/448)) ([9054032](https://github.com/varlociraptor/varlociraptor/commit/9054032cebd5fad935b2b50643a855f18560fedd))

## [8.5.1](https://github.com/varlociraptor/varlociraptor/compare/v8.5.0...v8.5.1) (2024-12-09)


### Bug Fixes

* remove Cargo.lock for more convenient source code management ([9bccee2](https://github.com/varlociraptor/varlociraptor/commit/9bccee2f17ec779279753e15e12816c2c7c93448))

## [8.5.0](https://github.com/varlociraptor/varlociraptor/compare/v8.4.14...v8.5.0) (2024-12-09)


### Features

* allow multiple input bams for estimating alignment properties ([#477](https://github.com/varlociraptor/varlociraptor/issues/477)) ([8259df3](https://github.com/varlociraptor/varlociraptor/commit/8259df393b293fa74ddd5adf8e278e408726944e))


### Bug Fixes

* heuristically adjust likelihoods of singleton evidence for a variant (across all samples only one read supporting the variant) that can equally likely be some artifact like a PCR error ([#472](https://github.com/varlociraptor/varlociraptor/issues/472)) ([143fe67](https://github.com/varlociraptor/varlociraptor/commit/143fe673150429da454e29b38d200630753a48d8))

## [8.4.14](https://github.com/varlociraptor/varlociraptor/compare/v8.4.13...v8.4.14) (2024-12-04)


### Miscellaneous Chores

* Release 8.4.13 ([c0f41bd](https://github.com/varlociraptor/varlociraptor/commit/c0f41bd15edaf7c820b39753336feb3d9bcf12ee))

## [8.4.13](https://github.com/varlociraptor/varlociraptor/compare/v8.4.12...v8.4.13) (2024-12-02)


### Bug Fixes

* update to rust-htslib 0.49.0 ([#466](https://github.com/varlociraptor/varlociraptor/issues/466)) ([d976145](https://github.com/varlociraptor/varlociraptor/commit/d97614512507ce7d0674ebabdddba94950a7f559))

## [8.4.12](https://github.com/varlociraptor/varlociraptor/compare/v8.4.11...v8.4.12) (2024-11-12)


### Bug Fixes

* update to rust-htslib 0.48, thereby allowing for leading deletions in CIGAR strings ([#461](https://github.com/varlociraptor/varlociraptor/issues/461)) ([04e550e](https://github.com/varlociraptor/varlociraptor/commit/04e550eaa52d1dee7f89b63668ebf5415dc96536))

## [8.4.11](https://github.com/varlociraptor/varlociraptor/compare/v8.4.10...v8.4.11) (2024-09-23)


### Bug Fixes

* improve code quality using cargo fix ([#449](https://github.com/varlociraptor/varlociraptor/issues/449)) ([c702009](https://github.com/varlociraptor/varlociraptor/commit/c7020095d2ba1c37d5b48a59aac664228e9120e9))
* testcase subcommand - breakend support ([#453](https://github.com/varlociraptor/varlociraptor/issues/453)) ([4c550fe](https://github.com/varlociraptor/varlociraptor/commit/4c550fef0e744c9e1371d86943f0319d868b0a66))

## [8.4.10](https://github.com/varlociraptor/varlociraptor/compare/v8.4.9...v8.4.10) (2024-08-12)


### Bug Fixes

* fix handling of N-bases in reads (so far, they could have yielded wrong likelihoods) ([#444](https://github.com/varlociraptor/varlociraptor/issues/444)) ([deb3d66](https://github.com/varlociraptor/varlociraptor/commit/deb3d664cb6a4b117fec22cd3cb6b6df36b4df31))

## [8.4.9](https://github.com/varlociraptor/varlociraptor/compare/v8.4.8...v8.4.9) (2024-07-01)


### Bug Fixes

* complete overhaul of homopolymer error model (to be more specific) and fix for strand bias model (to be more sensitive) ([b615a7f](https://github.com/varlociraptor/varlociraptor/commit/b615a7fc42c97c5dae1d67c8811f7665803d8161))

## [8.4.8](https://github.com/varlociraptor/varlociraptor/compare/v8.4.7...v8.4.8) (2024-05-27)


### Performance Improvements

* update to rust-htslib 0.47 ([#427](https://github.com/varlociraptor/varlociraptor/issues/427)) ([180acd5](https://github.com/varlociraptor/varlociraptor/commit/180acd5268be4e5d2c98d8f65e7b39b6541ff8be))

## [8.4.7](https://github.com/varlociraptor/varlociraptor/compare/v8.4.6...v8.4.7) (2024-05-11)


### Bug Fixes

* improved specificity of read position bias model by estimating the rate of the predominant read position from the ref supporting observations ([#425](https://github.com/varlociraptor/varlociraptor/issues/425)) ([eea6727](https://github.com/varlociraptor/varlociraptor/commit/eea6727ab0762e5abb752b779be6841cbb3874b7))

## [8.4.6](https://github.com/varlociraptor/varlociraptor/compare/v8.4.5...v8.4.6) (2024-03-27)


### Bug Fixes

* fix bug during calculation of read position bias ([#422](https://github.com/varlociraptor/varlociraptor/issues/422)) ([33d98b6](https://github.com/varlociraptor/varlociraptor/commit/33d98b6f26e56fc8cfbc40db718805200674d196))
* fix decompression of CRAM files that rely on an external reference FASTA. Varlociraptor now uses the given reference FASTA for this decompression ([#420](https://github.com/varlociraptor/varlociraptor/issues/420)) ([75810c6](https://github.com/varlociraptor/varlociraptor/commit/75810c603b7fd3d0fc7b9926c75c28686b7f80c8))

## [8.4.5](https://github.com/varlociraptor/varlociraptor/compare/v8.4.4...v8.4.5) (2024-02-21)


### Bug Fixes

* fail if insert size standard deviation is zero, because that is unrealistic and causes numeric issues ([#410](https://github.com/varlociraptor/varlociraptor/issues/410)) ([cf6eead](https://github.com/varlociraptor/varlociraptor/commit/cf6eead3601819089a3c8172fce84ff06c2d4fca))

## [8.4.4](https://github.com/varlociraptor/varlociraptor/compare/v8.4.3...v8.4.4) (2024-01-30)


### Bug Fixes

* fix homopolymer identification ([#407](https://github.com/varlociraptor/varlociraptor/issues/407)) ([e99bf23](https://github.com/varlociraptor/varlociraptor/commit/e99bf2338d65a4fe4940e6248ce6337eb23224c6))

## [8.4.3](https://github.com/varlociraptor/varlociraptor/compare/v8.4.2...v8.4.3) (2024-01-22)


### Bug Fixes

* fix invalid identification of homopolymer error ([#405](https://github.com/varlociraptor/varlociraptor/issues/405)) ([e1b66cc](https://github.com/varlociraptor/varlociraptor/commit/e1b66ccb0f7ddd5d1ab72676940fcd4715e5993c))

## [8.4.2](https://github.com/varlociraptor/varlociraptor/compare/v8.4.1...v8.4.2) (2023-11-09)


### Bug Fixes

* out of bounds error in estimation of third allele probability ([#403](https://github.com/varlociraptor/varlociraptor/issues/403)) ([37eafa4](https://github.com/varlociraptor/varlociraptor/commit/37eafa402865a9aa84d818233dc24dfeb301270a))

## [8.4.1](https://github.com/varlociraptor/varlociraptor/compare/v8.4.0...v8.4.1) (2023-10-07)


### Bug Fixes

* add flag for stating that candidate variants are atomic (in such cases, no realignment against SNVs and MNVs should happen because nearby indels can induce false positives if they are not considered in the realignment) ([#400](https://github.com/varlociraptor/varlociraptor/issues/400)) ([2e22c50](https://github.com/varlociraptor/varlociraptor/commit/2e22c50ff899468170525bc9ffaa1675912b2e7d))

## [8.4.0](https://github.com/varlociraptor/varlociraptor/compare/v8.3.0...v8.4.0) (2023-09-19)


### Features

* methylation candidates ([#394](https://github.com/varlociraptor/varlociraptor/issues/394)) ([d977058](https://github.com/varlociraptor/varlociraptor/commit/d977058805426c54801c8945719f32a935356546))


### Bug Fixes

* fixed handling of allele frequency boundaries (avoiding NaN probabilities in some rare cases); fixed handling of upper reference bound when estimating probability of third allele ([#398](https://github.com/varlociraptor/varlociraptor/issues/398)) ([e255ff9](https://github.com/varlociraptor/varlociraptor/commit/e255ff925017670732db8c6e7814cd66d8b3b0c8))


### Miscellaneous Chores

* trigger release 8.3.1 ([2db869f](https://github.com/varlociraptor/varlociraptor/commit/2db869fd18365c574c05ad72eec2a6b1b5509032))
* trigger release 8.4.0 ([668cc49](https://github.com/varlociraptor/varlociraptor/commit/668cc4935d631b0117f832a5dcc1d6bc7dcc94bb))

## [8.3.0](https://www.github.com/varlociraptor/varlociraptor/compare/v8.2.0...v8.3.0) (2023-06-28)


### Features

* implement "true" formula terminal ([#384](https://www.github.com/varlociraptor/varlociraptor/issues/384)) ([fc45604](https://www.github.com/varlociraptor/varlociraptor/commit/fc456048e1f88c47119cd8ffdd6279ac85dbc743))

## [8.3.0](https://www.github.com/varlociraptor/varlociraptor/compare/v8.2.0...v8.3.0) (2023-06-28)


### Features

* implement "true" formula terminal ([#384](https://www.github.com/varlociraptor/varlociraptor/issues/384)) ([fc45604](https://www.github.com/varlociraptor/varlociraptor/commit/fc456048e1f88c47119cd8ffdd6279ac85dbc743))

## [8.2.0](https://www.github.com/varlociraptor/varlociraptor/compare/v8.1.1...v8.2.0) (2023-06-12)


### Features

* warn on missing ANN records in mutational burden estimation ([#376](https://www.github.com/varlociraptor/varlociraptor/issues/376)) ([32006fb](https://www.github.com/varlociraptor/varlociraptor/commit/32006fb62450ad0b1f9786dca9c20759588792a2))


### Bug Fixes

* Improved parameter estimation for (H)PHMM ([#371](https://www.github.com/varlociraptor/varlociraptor/issues/371)) ([508333e](https://www.github.com/varlociraptor/varlociraptor/commit/508333e4471550ad7c14cb0b66ceeea8ff29996d))

### [8.1.1](https://www.github.com/varlociraptor/varlociraptor/compare/v8.1.0...v8.1.1) (2023-05-10)


### Bug Fixes

* fix bug in homopolymer error detection that has led to wrong homopolymer error calls. This fix should increase the recall of varlociraptor. ([e83b41a](https://www.github.com/varlociraptor/varlociraptor/commit/e83b41a9ca41502bff9818360691d79712afdb29))

## [8.1.0](https://www.github.com/varlociraptor/varlociraptor/compare/v8.0.0...v8.1.0) (2023-04-26)


### Features

* in FDR control, skip events that do not occur in the BCF header. Error if no event matches, warn otherwise. ([#367](https://www.github.com/varlociraptor/varlociraptor/issues/367)) ([f40184e](https://www.github.com/varlociraptor/varlociraptor/commit/f40184e0829f4dde2e0482186dc317c82dd3ab6f))

## [8.0.0](https://www.github.com/varlociraptor/varlociraptor/compare/v7.0.0...v8.0.0) (2023-04-14)


### ⚠ BREAKING CHANGES

* consider edit distance to alt allele, and infer additional third allele from read if that edit distance exceeds the expectation from sequencing error rates; in addition this introduces a breaking change to the observation output (OBS, SAOBS, and SROBS, see output documentation in online docs and header information) (#363)

### Features

* consider edit distance to alt allele, and infer additional third allele from read if that edit distance exceeds the expectation from sequencing error rates; in addition this introduces a breaking change to the observation output (OBS, SAOBS, and SROBS, see output documentation in online docs and header information) ([#363](https://www.github.com/varlociraptor/varlociraptor/issues/363)) ([b940ac8](https://www.github.com/varlociraptor/varlociraptor/commit/b940ac80f048557f7539fb7cff81f7a5738c7b0d))


### Bug Fixes

* improved debug and observation output ([#361](https://www.github.com/varlociraptor/varlociraptor/issues/361)) ([ae76607](https://www.github.com/varlociraptor/varlociraptor/commit/ae766078594e054039bcc3388b35b5d22d818c3e))

## [7.0.0](https://www.github.com/varlociraptor/varlociraptor/compare/v6.0.0...v7.0.0) (2023-03-09)


### ⚠ BREAKING CHANGES

* when reporting observations, provide ref and alt support as kass raftery scores (RV=very strong ref support, AV=very strong alt support, RP=positive ref support, AP=positive alt support). This is a breaking change, as any parsing of SOBS and OBS will have to be adapted to these new two letter scores. (#355)

### Features

* when reporting observations, provide ref and alt support as kass raftery scores (RV=very strong ref support, AV=very strong alt support, RP=positive ref support, AP=positive alt support). This is a breaking change, as any parsing of SOBS and OBS will have to be adapted to these new two letter scores. ([#355](https://www.github.com/varlociraptor/varlociraptor/issues/355)) ([d57d497](https://www.github.com/varlociraptor/varlociraptor/commit/d57d49750b1089b35c6d5f63dd343419aa7bd8f7))

## [6.0.0](https://www.github.com/varlociraptor/varlociraptor/compare/v5.10.0...v6.0.0) (2023-02-28)


### ⚠ BREAKING CHANGES

* new FDR control modes. The recommended local-smart ensures more intuitive results. The fdr-control subcommand now requires --mode to be specified. (#353)

### Features

* new FDR control modes. The recommended local-smart ensures more intuitive results. The fdr-control subcommand now requires --mode to be specified. ([#353](https://www.github.com/varlociraptor/varlociraptor/issues/353)) ([dcb0ef0](https://www.github.com/varlociraptor/varlociraptor/commit/dcb0ef0ffd05bb1b49e3e9c15ff31dde555f027f))

## [5.10.0](https://www.github.com/varlociraptor/varlociraptor/compare/v5.9.1...v5.10.0) (2023-02-16)


### Features

* by default, use prior to guard absence or presence of variant but weight all decisions about other events just by the observations ([#349](https://www.github.com/varlociraptor/varlociraptor/issues/349)) ([b45728a](https://www.github.com/varlociraptor/varlociraptor/commit/b45728a0180aed2137f45555dd32d8692474f6ef))


### Bug Fixes

* smarter handling of ties when calculating alternative locus bias ([1247a11](https://www.github.com/varlociraptor/varlociraptor/commit/1247a11fa492ce069dcd4e170504f0f4b203e4c5))
* smarter window size for fetching reads over variants, thereby improving consistency ([efe9bbc](https://www.github.com/varlociraptor/varlociraptor/commit/efe9bbc248ed5b3c2fbeb0d5776a89831a65b207))
* tie handling for smarter determination of read position bias ([f7c76d0](https://www.github.com/varlociraptor/varlociraptor/commit/f7c76d066353ef7b09f5a7ae14af66f6f5de13e6))

### [5.9.1](https://www.github.com/varlociraptor/varlociraptor/compare/v5.9.0...v5.9.1) (2023-02-12)


### Performance Improvements

* update strum to stay in sync with rust-bio ([#344](https://www.github.com/varlociraptor/varlociraptor/issues/344)) ([fa55360](https://www.github.com/varlociraptor/varlociraptor/commit/fa55360fd3db5ede95c60d4b0d76e54f4d2e4727))

## [5.9.0](https://www.github.com/varlociraptor/varlociraptor/compare/v5.8.0...v5.9.0) (2023-02-06)


### Features

* added ability to omit MAPQ adjustment for known variants (varlociraptor preprocess variants --omit-mapq-adjustment) ([#338](https://www.github.com/varlociraptor/varlociraptor/issues/338)) ([3bb637e](https://www.github.com/varlociraptor/varlociraptor/commit/3bb637e9d07962d0b161dfb268d47312d733cb90))
* support for imprecise breakend pairs ([#318](https://www.github.com/varlociraptor/varlociraptor/issues/318)) ([c036729](https://www.github.com/varlociraptor/varlociraptor/commit/c0367291a7601b656a7dc23bb5116189b6f46796))


### Bug Fixes

* improved plotting for contamination estimation ([#339](https://www.github.com/varlociraptor/varlociraptor/issues/339)) ([f2b7a2c](https://www.github.com/varlociraptor/varlociraptor/commit/f2b7a2c007befd48c4f5fc8eaed75537fe492883))

## [5.8.0](https://www.github.com/varlociraptor/varlociraptor/compare/v5.7.0...v5.8.0) (2023-02-01)


### Features

* if present, parse EF tag and consider single end reads marked to entirely cover the originating fragment for insert size statistics. ([#336](https://www.github.com/varlociraptor/varlociraptor/issues/336)) ([76a0912](https://www.github.com/varlociraptor/varlociraptor/commit/76a0912b4e4e7b095df94bea715ff52a9daedead))
* report number of omitted observations ([#331](https://www.github.com/varlociraptor/varlociraptor/issues/331)) ([fe0a4b7](https://www.github.com/varlociraptor/varlociraptor/commit/fe0a4b7eac75a644e197110ccff10a3481b6b1b6))


### Bug Fixes

* add default value for propagate_info_fields in order to fix deserialization during testcase generation ([7669f92](https://www.github.com/varlociraptor/varlociraptor/commit/7669f92a6b03c8b37d6c43022c78ead27f9702b5))
* match EF-tag ([#337](https://www.github.com/varlociraptor/varlociraptor/issues/337)) ([6d006a3](https://www.github.com/varlociraptor/varlociraptor/commit/6d006a36afee8f75f008e9ab7c79714c858390fc))

## [5.7.0](https://www.github.com/varlociraptor/varlociraptor/compare/v5.6.2...v5.7.0) (2023-01-24)


### Features

* ability to propagate any INFO fields that are present on candidate records (--propagate-info-fields) ([#329](https://www.github.com/varlociraptor/varlociraptor/issues/329)) ([70dcfba](https://www.github.com/varlociraptor/varlociraptor/commit/70dcfbad97740afbfad7ee788cc8f7f54e82c1fe))

### [5.6.2](https://www.github.com/varlociraptor/varlociraptor/compare/v5.6.1...v5.6.2) (2023-01-21)


### Bug Fixes

* temporarily disable performance optimization in realignment because it can lead to underestimated likelihoods for alleles with a distance of zero to the read, thereby destroying the proper ratio between the likelihoods ([#324](https://www.github.com/varlociraptor/varlociraptor/issues/324)) ([07f69c1](https://www.github.com/varlociraptor/varlociraptor/commit/07f69c19bfc52e82430b24e14f9275616e76da1e))

### [5.6.1](https://www.github.com/varlociraptor/varlociraptor/compare/v5.6.0...v5.6.1) (2023-01-10)


### Bug Fixes

* fix handling of mateids for detection of breakend groups ([#322](https://www.github.com/varlociraptor/varlociraptor/issues/322)) ([e7e0a86](https://www.github.com/varlociraptor/varlociraptor/commit/e7e0a86622dd16f6fc04fc65bd831fa191235c46))

## [5.6.0](https://www.github.com/varlociraptor/varlociraptor/compare/v5.5.0...v5.6.0) (2022-12-29)


### Features

* add experimental support for the estimation of contaminations ([#319](https://www.github.com/varlociraptor/varlociraptor/issues/319)) ([c8c607c](https://www.github.com/varlociraptor/varlociraptor/commit/c8c607c3171138aa3470c861ffaa65186fd2fad6))

## [5.5.0](https://www.github.com/varlociraptor/varlociraptor/compare/v5.4.1...v5.5.0) (2022-12-15)


### Features

* add MATEID based recognition of connected breakends ([#313](https://www.github.com/varlociraptor/varlociraptor/issues/313)) ([d3b881c](https://www.github.com/varlociraptor/varlociraptor/commit/d3b881cac51ac0555a446307af2bf5c881a5d160))

### [5.4.1](https://www.github.com/varlociraptor/varlociraptor/compare/v5.4.0...v5.4.1) (2022-12-08)


### Bug Fixes

* constrain MAP estimates of AF to the most probable event ([#311](https://www.github.com/varlociraptor/varlociraptor/issues/311)) ([f52860b](https://www.github.com/varlociraptor/varlociraptor/commit/f52860b29b1ae1a8a3138da011d9ab0ca8c5de30))

## [5.4.0](https://www.github.com/varlociraptor/varlociraptor/compare/v5.3.3...v5.4.0) (2022-11-23)


### Features

* allow definition of sexes other than female or male ([#307](https://www.github.com/varlociraptor/varlociraptor/issues/307)) ([817e1d7](https://www.github.com/varlociraptor/varlociraptor/commit/817e1d7af60ad83dcc2700877c27e6072f7ff660))
* expose testcase API in library ([#308](https://www.github.com/varlociraptor/varlociraptor/issues/308)) ([4a2e122](https://www.github.com/varlociraptor/varlociraptor/commit/4a2e12295a288e48b427693bf094b7733bc6552f))

### [5.3.3](https://www.github.com/varlociraptor/varlociraptor/compare/v5.3.2...v5.3.3) (2022-10-13)


### Performance Improvements

* use rust-htslib 0.40.2 ([#297](https://www.github.com/varlociraptor/varlociraptor/issues/297)) ([6424cd4](https://www.github.com/varlociraptor/varlociraptor/commit/6424cd4fec63a697ece3341d8365ecc6500a5b72))

### [5.3.2](https://www.github.com/varlociraptor/varlociraptor/compare/v5.3.1...v5.3.2) (2022-10-12)


### Bug Fixes

* do not skip haplotype determination if SVTYPE tag is not present in VCF ([#295](https://www.github.com/varlociraptor/varlociraptor/issues/295)) ([1c22f70](https://www.github.com/varlociraptor/varlociraptor/commit/1c22f7015c1ed2311c6961235b83c6824cd64834))

## [5.3.1](https://www.github.com/varlociraptor/varlociraptor/compare/v5.3.0...v5.3.1) (2022-09-27)

### Fixes
* Use number specifications from VCF 4.3 spec for SVTYPE, SVLEN, END, EVENT, and MATEID (#293).

## [5.3.0](https://www.github.com/varlociraptor/varlociraptor/compare/v5.2.0...v5.3.0) (2022-07-19)


### Features

* allow to omit alt-locus-bias ([#289](https://www.github.com/varlociraptor/varlociraptor/issues/289)) ([e7299d6](https://www.github.com/varlociraptor/varlociraptor/commit/e7299d67e803d3d37ae5add125be29deee7b6307))

## [5.2.0](https://www.github.com/varlociraptor/varlociraptor/compare/v5.1.0...v5.2.0) (2022-06-08)


### Features

* support for haplotype blocks as candidate variants ([#285](https://www.github.com/varlociraptor/varlociraptor/issues/285)) ([0d2eef7](https://www.github.com/varlociraptor/varlociraptor/commit/0d2eef7117792d715379d03b142257fb20b5ee2f))

## [5.1.0](https://www.github.com/varlociraptor/varlociraptor/compare/v5.0.3...v5.1.0) (2022-05-31)


### Features

* optionally report fragment id for each observation (--report-fragment-ids); this information can be used by phasing algorithms to combine evidence from multiple variants covered by the same read ([#282](https://www.github.com/varlociraptor/varlociraptor/issues/282)) ([ab93645](https://www.github.com/varlociraptor/varlociraptor/commit/ab9364574d78a111ddebea4c456346f10c43928f))


### Bug Fixes

* update CLI description ([bb0ac95](https://www.github.com/varlociraptor/varlociraptor/commit/bb0ac95e4a55551fc9400dec49def3a0330b0f32))

### [5.0.3](https://www.github.com/varlociraptor/varlociraptor/compare/v5.0.2...v5.0.3) (2022-05-05)


### Bug Fixes

* fix insufficient data leading to probabilities of 0 leading to nulls in alignment properties ([#279](https://www.github.com/varlociraptor/varlociraptor/issues/279)) ([3995118](https://www.github.com/varlociraptor/varlociraptor/commit/3995118763e90cd77e59a54d2f24e0a323e53033))

### [5.0.2](https://www.github.com/varlociraptor/varlociraptor/compare/v5.0.1...v5.0.2) (2022-05-04)


### Bug Fixes

* do not count an inherited somatic mutation twice if the VAF changes between samples, as this is unplausible to be an independent mutation. Rather we consider this a growth effect or a side effect of an overlapping mutation. ([894c579](https://www.github.com/varlociraptor/varlociraptor/commit/894c579fefa698c3ceccedf60086da9c7da686c6))
* improved display of VAF sets in unnormalized formulas ([#276](https://www.github.com/varlociraptor/varlociraptor/issues/276)) ([c1159f3](https://www.github.com/varlociraptor/varlociraptor/commit/c1159f3fe0b3aa3c551e076cfa12ef4c77985977))

### [5.0.1](https://www.github.com/varlociraptor/varlociraptor/compare/v5.0.0...v5.0.1) (2022-05-03)


### Bug Fixes

* convert empty VAF spectrum to false and ensure that an empty spectrum evaluates as zero probability ([#274](https://www.github.com/varlociraptor/varlociraptor/issues/274)) ([1f3d041](https://www.github.com/varlociraptor/varlociraptor/commit/1f3d04163fe2296d74216b1b89fe6f7f7128b3aa))

## [5.0.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.12.0...v5.0.0) (2022-04-28)


### ⚠ BREAKING CHANGES

* Introduce homopolymer aware pair HMM (#227)

### Features

* Introduce homopolymer aware pair HMM ([#227](https://www.github.com/varlociraptor/varlociraptor/issues/227)) ([1edfc09](https://www.github.com/varlociraptor/varlociraptor/commit/1edfc0967946058dc46447b525e7c70925debf2f))

## [4.12.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.11.4...v4.12.0) (2022-04-27)


### Features

* improved formula simplification for negations which can provide major speedups and fixes a bug where part of the VAF spectrum is not missed in evalution. Further, it is now possible to define VAF sets as mysample:{0.5,1.0} in formulas and {0.0,0.5,1.0} in universe definitions. ([#271](https://www.github.com/varlociraptor/varlociraptor/issues/271)) ([9658c7d](https://www.github.com/varlociraptor/varlociraptor/commit/9658c7d48f4b155f35ad38a6ec4b7116cd9f5b76))

### [4.11.4](https://www.github.com/varlociraptor/varlociraptor/compare/v4.11.3...v4.11.4) (2022-03-31)


### Bug Fixes

* only check for homopolymer errors if the indel operation is alone in the variant ([#267](https://www.github.com/varlociraptor/varlociraptor/issues/267)) ([61aa7ba](https://www.github.com/varlociraptor/varlociraptor/commit/61aa7ba5a60cd80c5ac21af7cea1e94b91c79406))

### [4.11.3](https://www.github.com/varlociraptor/varlociraptor/compare/v4.11.2...v4.11.3) (2022-02-24)


### Bug Fixes

* check if cfg has_u128 or not ([#264](https://www.github.com/varlociraptor/varlociraptor/issues/264)) ([6cbe399](https://www.github.com/varlociraptor/varlociraptor/commit/6cbe3993f041971a284937c2a0cde96af59481df))
* remove conflicting From<&str> implementation ([#265](https://www.github.com/varlociraptor/varlociraptor/issues/265)) ([b724485](https://www.github.com/varlociraptor/varlociraptor/commit/b724485764d142ce5558a152cb2f4ac6087992f8))

### [4.11.2](https://www.github.com/varlociraptor/varlociraptor/compare/v4.11.1...v4.11.2) (2022-02-09)


### Bug Fixes

* remove spurious homopolymer error calls ([#258](https://www.github.com/varlociraptor/varlociraptor/issues/258)) ([235dba6](https://www.github.com/varlociraptor/varlociraptor/commit/235dba692cd30b2063163260856cdfe07905e4a7))

### [4.11.1](https://www.github.com/varlociraptor/varlociraptor/compare/v4.11.0...v4.11.1) (2022-01-11)


### Bug Fixes

* remove debug messages ([350c747](https://www.github.com/varlociraptor/varlociraptor/commit/350c7473c3bbaf2b9680b09cace84426870558fc))

## [4.11.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.10.1...v4.11.0) (2022-01-10)


### Features

* enable "false" in event expressions, in order to explicitly specify that an event is always false. ([#254](https://www.github.com/varlociraptor/varlociraptor/issues/254)) ([69b4eec](https://www.github.com/varlociraptor/varlociraptor/commit/69b4eece1bc8f42b11cb4a840f4ed1801541e4d4))

### [4.10.1](https://www.github.com/varlociraptor/varlociraptor/compare/v4.10.0...v4.10.1) (2021-12-21)


### Bug Fixes

* update to latest dependency versions ([#250](https://www.github.com/varlociraptor/varlociraptor/issues/250)) ([410a331](https://www.github.com/varlociraptor/varlociraptor/commit/410a331cb4e96ad7a5d97fd774eb70220df04966))

## [4.10.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.9.0...v4.10.0) (2021-12-20)


### Features

* support subclonal inheritance ([#248](https://www.github.com/varlociraptor/varlociraptor/issues/248)) ([1d55f23](https://www.github.com/varlociraptor/varlociraptor/commit/1d55f2314de7f0465bc0eae08edb6b7d62a1c113))

## [4.9.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.8.1...v4.9.0) (2021-12-15)


### Features

* refinement of homopolymer error model (for increased specificity) ([#246](https://www.github.com/varlociraptor/varlociraptor/issues/246)) ([380245d](https://www.github.com/varlociraptor/varlociraptor/commit/380245d5dea2aef29bba2915fd53e07b5df2f0b9))


### Bug Fixes

* adjust mapqs by prevalence of non-unique reads at locus. ([#242](https://www.github.com/varlociraptor/varlociraptor/issues/242)) ([a63f8bd](https://www.github.com/varlociraptor/varlociraptor/commit/a63f8bd7f7a19b9a3f3bc6f425669667f6043af9))
* various model improvements and corresponding test cases ([#245](https://www.github.com/varlociraptor/varlociraptor/issues/245)) ([d3a5997](https://www.github.com/varlociraptor/varlociraptor/commit/d3a5997bad1f348580139bf287c589172b0d051c))

### [4.8.1](https://www.github.com/varlociraptor/varlociraptor/compare/v4.8.0...v4.8.1) (2021-12-08)


### Bug Fixes

* fixed bug causing NaN likelihoods when dealing with samples that do not contain any homopolyer indels. ([795b02d](https://www.github.com/varlociraptor/varlociraptor/commit/795b02d6c0093eceda7ad297da24a8c9fe4b83dc))

## [4.8.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.7.0...v4.8.0) (2021-12-07)


### Features

* accurate consideration of multiallelic variants ([#239](https://www.github.com/varlociraptor/varlociraptor/issues/239)) ([d8e646e](https://www.github.com/varlociraptor/varlociraptor/commit/d8e646e567317bf02bf665c173ec6d58d3f06a0e))
* ability to display each processed record in the logging output of `varlociraptor call` via --log-mode each-record.
* sort events by prob for more consistent info field order ([#237](https://www.github.com/varlociraptor/varlociraptor/issues/237))
* accept extended strand information from `rbt call-consensus-reads`([#238](https://www.github.com/varlociraptor/varlociraptor/issues/238))

## [4.7.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.6.0...v4.7.0) (2021-11-17)


### Features

* do not anymore require genome size definition in scenarios ([#231](https://www.github.com/varlociraptor/varlociraptor/issues/231)) ([a707d02](https://www.github.com/varlociraptor/varlociraptor/commit/a707d02fb90e5f75182579f6c2bfc5ac06820e56))
* output sampled VAF densities (in the AFD format tag) ([#234](https://www.github.com/varlociraptor/varlociraptor/issues/234)) ([35ced8f](https://www.github.com/varlociraptor/varlociraptor/commit/35ced8f3066bc00367aafc8d2e76b8a0630d061d))


### Bug Fixes

* always keep replacements as they are, even if they are just simple insertions or deletions ([4a8e6ed](https://www.github.com/varlociraptor/varlociraptor/commit/4a8e6edda70e2e132853fcdbea100cc4d621428c))
* fixed determination of homopolymer indels from replacements ([#233](https://www.github.com/varlociraptor/varlociraptor/issues/233)) ([4318e5f](https://www.github.com/varlociraptor/varlociraptor/commit/4318e5fc2ce3231264772a708a365aa854aea010))
* fixed update of possible events when switching between variant types. ([f9037f7](https://www.github.com/varlociraptor/varlociraptor/commit/f9037f764ad9c8af9bc5fb2c9812ee50bcff30e6))
* simplified but more accurate homopolymer error model ([#230](https://www.github.com/varlociraptor/varlociraptor/issues/230)) ([7f8cbd8](https://www.github.com/varlociraptor/varlociraptor/commit/7f8cbd885b5d397799d23fcc7362be7afbda4342))
* understandable error message if BCF record contains invalid positions ([#228](https://www.github.com/varlociraptor/varlociraptor/issues/228)) ([6533a70](https://www.github.com/varlociraptor/varlociraptor/commit/6533a70b881282adc8a7e857f91b506e6dc548e1))

## [4.6.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.5.0...v4.6.0) (2021-11-02)


### Features

* better homopolymer error detection ([#226](https://www.github.com/varlociraptor/varlociraptor/issues/226)) ([b95d03d](https://www.github.com/varlociraptor/varlociraptor/commit/b95d03d99519cb00c0a59aa61ab834a56e5f3777))
* eliminate false positives and false negatives: MAPQ adjustment (adjust MAPQ by mean pileup MAPQ; this gets rid of stochastically inflated MAPQs), do not estimate strand bias if all reads come from the same strand, infer wildtype forward strand rate from non-alt reads if possible ([#222](https://www.github.com/varlociraptor/varlociraptor/issues/222)) ([d54ccb0](https://www.github.com/varlociraptor/varlociraptor/commit/d54ccb07b02788d026ee1defe540a84587d63998))


### Bug Fixes

* properly handle reads with both allele probs -inf ([6b04fd6](https://www.github.com/varlociraptor/varlociraptor/commit/6b04fd6a118524eb27ba469309c620771e4a7760))

## [4.5.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.4.3...v4.5.0) (2021-10-07)


### Features

* added inference of classical genotypes from Varlociraptor's AF field (see varlociraptor genotype --help) ([b12c0f5](https://www.github.com/varlociraptor/varlociraptor/commit/b12c0f5eec405dd48089b98c202fb16ad25d8d7c))


### Bug Fixes

* Add check for order of records in bcf (before, coordinate sorting was implicitly assumed but not checked, leading to overflow errors upon violation) ([#218](https://www.github.com/varlociraptor/varlociraptor/issues/218)) ([c3d20a9](https://www.github.com/varlociraptor/varlociraptor/commit/c3d20a95b0616901978cdec81c1d80b8e87786b6))

### [4.4.3](https://www.github.com/varlociraptor/varlociraptor/compare/v4.4.2...v4.4.3) (2021-09-30)


### Bug Fixes

* fix out of bounds error when evaluating replacement records ([#216](https://www.github.com/varlociraptor/varlociraptor/issues/216)) ([7d5fde1](https://www.github.com/varlociraptor/varlociraptor/commit/7d5fde1e47b8ff7e1a514d16a830890112976449))

### [4.4.2](https://www.github.com/varlociraptor/varlociraptor/compare/v4.4.1...v4.4.2) (2021-09-14)


### Performance Improvements

* do not consider empty pileups for bias preprocessing ([#214](https://www.github.com/varlociraptor/varlociraptor/issues/214)) ([e9beec3](https://www.github.com/varlociraptor/varlociraptor/commit/e9beec3db1ed7cceb6a302f2fc1ecc0e7e612ad0))

### [4.4.1](https://www.github.com/varlociraptor/varlociraptor/compare/v4.4.0...v4.4.1) (2021-09-10)


### Performance Improvements

* various speed improvements for scenario evaluations ([#212](https://www.github.com/varlociraptor/varlociraptor/issues/212)) ([f865e1b](https://www.github.com/varlociraptor/varlociraptor/commit/f865e1bc5ae7e4369d4c9a4ece104fc6f33d6447))

## [4.4.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.3.0...v4.4.0) (2021-09-06)


### Features

* overhauled somatic prior ([#209](https://www.github.com/varlociraptor/varlociraptor/issues/209)) ([7530469](https://www.github.com/varlociraptor/varlociraptor/commit/7530469d2eb838baac897f27be2b7755c393ef54))

## [4.3.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.2.0...v4.3.0) (2021-09-02)


### Features

* adaptive integration (speeding up the evaluation of complex scenarios) ([#199](https://www.github.com/varlociraptor/varlociraptor/issues/199)) ([8043f94](https://www.github.com/varlociraptor/varlociraptor/commit/8043f94702402c20c69ede78fb3bed981fb9915b))


### Bug Fixes

* fixed record count in preprocess progress logging; fixed alt allele allocation error with certain longer replacements ([#207](https://www.github.com/varlociraptor/varlociraptor/issues/207)) ([ba66c36](https://www.github.com/varlociraptor/varlociraptor/commit/ba66c363b4d549c92227b85b30080b01c9a9b7b4))

## [4.2.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.1.3...v4.2.0) (2021-08-30)


### Features

* added VAF log fold change and comparison operators to the scenario event grammar ([#202](https://www.github.com/varlociraptor/varlociraptor/issues/202)) ([0f6da9e](https://www.github.com/varlociraptor/varlociraptor/commit/0f6da9e0b7cd337b39035ed3d7f5803a3ec51416))

### [4.1.3](https://www.github.com/varlociraptor/varlociraptor/compare/v4.1.2...v4.1.3) (2021-08-13)


### Bug Fixes

* erroneous integral boundary adjustment when having small VAF intervals and only very few observations. ([97f0124](https://www.github.com/varlociraptor/varlociraptor/commit/97f01244d97d24cd1eb22f89f1317da33b278a23))

### [4.1.2](https://www.github.com/varlociraptor/varlociraptor/compare/v4.1.1...v4.1.2) (2021-08-10)


### Bug Fixes

* improved divindel bias estimation precision (getting rid of false negatives due to erroneous divindel bias estimates) ([#196](https://www.github.com/varlociraptor/varlociraptor/issues/196)) ([6a0ac5d](https://www.github.com/varlociraptor/varlociraptor/commit/6a0ac5d2716c309cc88e1906412253e26bd4e5a2))

### [4.1.1](https://www.github.com/varlociraptor/varlociraptor/compare/v4.1.0...v4.1.1) (2021-07-22)


### Bug Fixes

* display 3 digits in normalized formulae ([f5e5261](https://www.github.com/varlociraptor/varlociraptor/commit/f5e5261b82499beb14ec6f5df7f3d8d63992643e))
* Removed check for coding variants ([#193](https://www.github.com/varlociraptor/varlociraptor/issues/193)) ([2f0f653](https://www.github.com/varlociraptor/varlociraptor/commit/2f0f653cc07479384f62e4f28ab75b347a40df6a))

## [4.1.0](https://www.github.com/varlociraptor/varlociraptor/compare/v4.0.1...v4.1.0) (2021-07-09)


### Features

* add divindel bias for detecting artifacts caused by diverging indels associated with the alt allele ([#189](https://www.github.com/varlociraptor/varlociraptor/issues/189)) ([5ab2620](https://www.github.com/varlociraptor/varlociraptor/commit/5ab2620fe2e0702a4ff57f54b7c5ce0251739e04))

### [4.0.1](https://www.github.com/varlociraptor/varlociraptor/compare/v4.0.0...v4.0.1) (2021-07-07)


### Bug Fixes

* testcase 71 sometimes fails because formula normalization via BDD is not deterministic ([#187](https://www.github.com/varlociraptor/varlociraptor/issues/187)) ([bdeddcc](https://www.github.com/varlociraptor/varlociraptor/commit/bdeddcc7594e49ebea4812e13303686fbec6ef69))

## [4.0.0](https://www.github.com/varlociraptor/varlociraptor/compare/v3.5.0...v4.0.0) (2021-07-07)


### ⚠ BREAKING CHANGES

* Rename estimate tmb subcommand into estimate mutational-burden (#182)

### Features

* release automation ([b6cc00f](https://www.github.com/varlociraptor/varlociraptor/commit/b6cc00ff5cc77c2760e12891540f36c326ca0c1b))
* improved formula simplification, detection of overlapping events ([#177](https://www.github.com/varlociraptor/varlociraptor/issues/177)) ([7e875a5](https://www.github.com/varlociraptor/varlociraptor/commit/7e875a5ff4a4afee9b690dd5ea05d6bee762ac47))

### Code Refactoring

* Rename estimate tmb subcommand into estimate mutational-burden ([#182](https://www.github.com/varlociraptor/varlociraptor/issues/182)) ([9fa5a1f](https://www.github.com/varlociraptor/varlociraptor/commit/9fa5a1f6cb58d37c9fdf5c235ae035cf096b10a0))

## [3.5.0] - 2021-07-02
- Improvements to SNV and MNV calling: in case of reads with indels, perform a realignment to properly assess evidences (@johanneskoester).
- Improved error messages (@johanneskoester).
- Add subcommand for scatterplotting VAFs between multiple samples (@jafors).

## [3.4.0] - 2021-05-25
- Allow to control local instead of global FDR (`varlociraptor filter-calls control-fdr --local`).
- Allow to configure mutation rate reduction factors for MNVs, Indels, and SVs.


## [3.3.2] - 2021-05-22
- Stop decode-phred subcommand from removing quoting from description field in header lines of decoded fields.

## [3.3.1] - 2021-05-22
- Fix debug output accidentally printing to STDOUT, thereby invalidating BCF.

## [3.3.0] - 2021-05-20
- Add softclip bias for detecting SNV or MNV artifacts induced by alignment issues (@johanneskoester).
- Generalize mendelian inheritance towards arbitrary ploidies (@johanneskoester).
- Add option for anonymizing testcases (`--testcase-anonymous`) (@johanneskoester)

## [3.2.0] - 2021-05-18
- Added SOBS field, showing simplified observations that omit all information but the alt allele evidence (@johanneskoester).
- Enable to use any event as an expression via $eventname in other events. This can be used to e.g. formulate "otherwise" events, via defining a negated disjuction of all other events (e.g. `otherwise: !($denovo | $absent)`).
- Add BDD based automatic simplification of all event formulas (@johanneskoester).
- Automatically omit unlikely biases: for a bias to be evaluated, it needs to be supported by at least two third of the observations which are strongly (by their Kass-Raftery-Score) supporting the alt allele. This is safe, because bias likelihoods will otherwise be astronomically small. Since the three biases (strand, read position, read orientation) add 2 + 1 + 2 = 5 additional formula tree evaluations, this should make `varlociraptor call` 6 times faster on loci without a bias and three times faster on loci with a bias (@johanneskoester).
- Several fixes for corner cases in the implementation of the prior (@johanneskoester).

## [3.1.0] - 2021-05-04
- Generalized TMB plots to mutational burden plots (not tumor specific). Added a multi-sample variant using barplots (@jafors).
- Added testcase for and handling of missing CIGAR operation lenghts observations (@nh13, @dlaehnemann, @johanneskoester).
- Use hash map instead of BTree for managing event space. This should result in some speed-up (@johanneskoester).
- Fixed bugs with sex chromosome handling and prior distribution (@christopher-schroeder, @dawidkrzeciesa, @johanneskoester).

## [3.0.1] - 2021-04-22
- Fixed a bug in the new prior implementation that led to almost infinite filling of a result cache, leading to a memory leak.

## [3.0.0] - 2021-04-12
- Added a prior distribution that is fully configurable via the variant calling grammar, covering population genetics (heterozygosity), mendelian inheritance, and tumor evolution (Williams et al.).

## [2.6.5] - 2021-03-19
- Fix posterior probabilities when having zero observations and no bias estimation

## [2.6.4] - 2021-03-19
- Fix strum dependency version

## [2.6.3] - 2021-03-19
- Fix probabilities when all biases are omitted.

## [2.6.1] - 2021-02-10
- Fix out of bounds error when replacement ends at the end of a contig.

## [2.6.0] - 2021-01-20
- Added read position bias into model.
- Performance improvements for exploration of bias events.
- Fixed accidental reporting of only the last variant in multi-allelic records.
- Fixed node-selector evaluation (e.g. G>A in scenario) for non SNV alleles.
- Fixed bug in replacement evaluation that could lead to artificially small probabilities due to incorrectly assembled alt alleles.

## [2.5.4] - 2021-01-04
- Added support for aux per base strand information as provided by rust-bio-tools.
- Fixed read orientation detection for overlapping reads.
- Better error messages for formulas.
- Fixed parsing of expression usage in formulas.

## [2.5.3] - 2020-11-23
- Update to latest hts-sys, containing a fix for macOS.

## [2.5.2] - 2020-11-20
- Fixed handling of missing insert size information. This is now detected automatically.
- CLI fixes.
- Adapt to htslib 0.35, thereby fixing some potential memory issues previously caused by unsafe reuse of buffers.

## [2.5.1] - 2020-11-17
- Various performance improvements (using jemalloc, avoiding bound checks that cannot fail, enabling more compiler optimizations, avoid fetching irrelevant reads).

## [2.5.0] - 2020-11-11
- Allow definition of re-usable expressions in scenarions (via a new key "expressions:", see https://varlociraptor.github.io).
- Remove ability to parallelize Varlociraptor via --threads. This never properly saturated the given cores and caused some overhead. Instead, we recommend to parallelize in scatter/gather style via `rbt vcf-split`, see https://varlociraptor.github.io).
- `resolution:` can now be skipped in scenarios. For continuous universes, this will then assume a resolution of 100, for discrete universes resolution isn't used anyway.

## [2.4.0] - 2020-11-05
- Allow scenarios to contain samples for which no BAM files are available. This allows to e.g. model tumor/normal from just the tumor sample with known contamination. Resulting probabilities will properly reflect the uncertainty about whether a variant is somatic or germline.
- Speed up SNV and MNV computations by precomputed call and miscall likelihoods.
- Add a flag --pairhmm-mode [exact|fast], that allows to instruct varlociraptor to only compute the optimal path in the pairHMM. This should be much faster in practice, but can come with some wrong likelihoods in rare extreme cases. Advice: only use on large cohorts or where exact allele frequencies do not matter.
- Fix insert size handling on single end samples (@dlaehnemann).

## [2.3.0] - 2020-09-09
- Include read orientation bias into the model.
- Exlcude softclipped and non-standard orientation reads from SNV and MNV calling as they are indicative of SVs and often cause artifact substitutions while sometimes not being reflected via a higher uncertainty in the MAPQ. Not considering them is the conservative choice.

## [2.2.1] - 2020-08-24
- Allow to set reference buffer size (--reference-buffer-size), for improved parallelization when calling SVs.
- Fix breakend handling getting confused between events when calling BCF with multiple breakends and more than a single thread.

## [2.2.0] - 2020-08-24
- Allow parallelization via setting the number of threads.
- BCF output is now unsorted, and must be sorted afterwards with bcftools.
- Imprecise variants are skipped for now, until proper support is implemented.

## [2.1.0] - 2020-08-11
- Infer missing antisense breakends (sometimes callers only report one direction although the other is necessary as well).
- Support for single breakends.
- Support for arbitrary replacements.
- Fixed a bug with posterior odds filtration leading to underestimation of the odds.

## [2.0.1] - 2020-08-06
- Fixed allele frequency biases that occurred due to missed evidence when investigating breakends.
- Fixed pattern-too-long error that occurred in some corner cases.
- Fixed error occurring when investigation breakends without event tag. These are skipped for now. Special handling will be added later.

## [2.0.0] - 2020-07-09
- Add support for inversions, deletions and breakends.
- Slightly modified CLI options.

## [1.7.3] - 2020-06-17
- Polished TMB plots.
- Allow to omit insert size evidence. This is important for amplicon data, where indels do not impact insert size.

## [1.7.2] - 2020-06-03
- Fixed possible values in CLI.

## [1.7.1] - 2020-06-02
- Fixed compiler issue when building varlociraptor with certain rust versions.
- Use latest rust-bio release.

## [1.7.0] - 2020-05-27
- Improved TMB estimation plots, now offering three modes (hist, curve, and stratified), as well as being able to better see multiple scales.

## [1.6.4] - 2020-03-18
- Report negative SVLEN for deletions again. The htslib bug is actually fixed already. However, it is mandatory to rerun varlociraptor preprocess to avoid it downstream.

## [1.6.3] - 2020-03-17
- Cleanup of debug messages.

## [1.6.2] - 2020-03-17
- Fix odds filtering arguments.
- Improved error messages.
- Improved insert size estimation.
- Use htslib 1.10.
- Work around htslib bug that misinterprets negative SVLENs: SVLEN is now always positive.

## [1.5.0] - 2019-12-04
- Introduce SNV selectors in the event formula language.
- Work around a segmentation fault in Htslib when estimating tmb.

## [1.4.4] - 2019-12-03
- Modify observation format such that encoding cannot lead to corner cases where BCF interprets a value as a vector end marker.
- Fix test case generation

## [1.4.3] - 2019-12-02
- Make observation reading and writing more robust by controlling the length of INFO field vectors. This fixes a bug when reading leads to invalid strand information.

## [1.4.2] - 2019-12-01
- Avoid unsafe memory operations when writing and reading preprocessed observations.

## [1.4.1] - 2019-11-29
- Work around a segmentation fault caused by Htslib.
- Update command line usage instructions.

## [1.4.0] - 2019-11-28
- Separate calling and preprocessing of observations. This allows to easily reuse large parts of the computation when changing the scenario. Further, it allows to parallelize across samples.

## [1.3.0] - 2019-11-13
- Enable setting of the strandedness of the sequencing protocol at the command line (same or opposite).
- Allow contig-specific definition of the allele frequency universe in the grammar.

## [1.2.2] - 2019-10-04
- Explicitly annotate unit (PHRED, or linear) of probabilities in BCF output.

## [1.2.1] - 2019-09-27
- Fixed a bug in usage of htslib that could lead to a segmentation fault when estimating TMB.

## [1.2.0] - 2019-09-27
- Estimation of tumor mutational burden as a curve of expectations over minimum allele frequencies.
- Various small bug fixes.

## [1.1.0] - 2019-07-03
- Numerical improvements to strand bias model.

## [1.0.1] - 2019-05-15
- Fix numerical issue with indel variant calling.
- Fix indel window length issues with reads >100bp.

## [1.0.0] - 2019-05-09
- Rewrite of statistical model, using rust-bios new trait machinery.
- Generalization of the model, allowing arbitrary allele frequency events and sample numbers.
- Inclusion of strand bias in the model.
- Better VCF output.
- Various bug fixes.
- New test framework.
- CLI overhaul.
- Experimental tumor-normal CNV calling.
- Various improvements to calling accuracy and fixed corner cases.

## [0.7.0] - 2018-11-06
### Changed
- overhaul of FDR machinery to make it only one tool that outputs a BCF filtered at a provided FDR threshold
- a number of performance optimizations leading to more than an order of magnitude speedup of ProSolo, a tool using this library, [with details described in its repo](https://github.com/ProSolo/prosolo/issues/2); most importantly these changes are:
  - [caching the CIGAR string of reads](https://github.com/varlociraptor/varlociraptor/pull/34)
  - caching likelihood point estimates for reuse in different (two-dimensional) Events (see PRs [36](https://github.com/varlociraptor/varlociraptor/pull/36) and [40](https://github.com/varlociraptor/varlociraptor/pull/40))
  - [caching of `prob_rho()` function in the SingleCellBulkModel](https://github.com/varlociraptor/varlociraptor/pull/46)
  - [minimize the number of `ln` operations performed, caching some values per program run, per pileup or per observation](https://github.com/varlociraptor/varlociraptor/pull/48)
- remove use of flamegraphing crates in favor of [perf flamegraphing](https://gist.github.com/dlaehnemann/df31787c41bd50c0fe223df07cf6eb89)
- [minor bugfix for `ContinuousAlleleFreqs` ranges depicting points](https://github.com/varlociraptor/varlociraptor/pull/47)
- introduced `cargo fmt` use, including in continuous integration tests
- [insert size estimation from data and handling as `alignment_properties`, removing the necessity to provide them for each run via command-line arguments](https://github.com/varlociraptor/varlociraptor/pull/41)
- [binarise MAPQ to 0 vs. maximum observed MAPQ at a site, to remove reference mapping bias](https://github.com/varlociraptor/varlociraptor/pull/38) -- using the given instead of the binarised MAPQ could be selected via a command line option in the downstream tool that sets `use_mapq`
- overhaul of observation extraction mechanism and sampling probability calculation for indels, looking at full fragments (e.g. read pairs) jointly instead of looking at reads separately( see PRs [28](https://github.com/varlociraptor/varlociraptor/pull/28), [29](https://github.com/varlociraptor/varlociraptor/pull/29) and [30](https://github.com/varlociraptor/varlociraptor/pull/30))
- [added functionality to calculate likelihoods and calls for candidate sites without a candidate alternative allele, i.e. homozygous reference candidates](https://github.com/varlociraptor/varlociraptor/pull/24)
- dependency updates (`rust-htslib` to `0.22`, `rust-bio` to `0.23`)

## [0.6.0] - 2018-01-12
### Changed

- added functionality to filter by FDR thresholds based on sets of `Events` and improved code for summing up Event likelihoods (incl. fixing numerical overshoot issues)
- dependency updates (`rust-htslib` to `0.16`, `rust-bio` to `0.16` from `rustc-serialize` to `csv` and `serde`)
- some test fixes


## [0.5.0] - 2017-11-17
### Changed
- FDR control now works for sets of events.
- The pair HMM implementation has been finetuned and improved.
- Artifacts from weird mapper decisions are now better detected.


## [0.4.0] - 2017-07-06
### Changed
- Refactored and fixed the false discovery rate estimation code.
- Improved indel likelihood calculation (pairHMM based indel likelihoods; do not normalize indel likelihoods for ref and alt, only consider a small window around the indel)
- New SingleCellBulkModel for calling variants in single cell data against a bulk background sample.
- Update rust-bio dependency to 0.14.* or newer.
- Marginalization only over specified Events, not the full allele frequency ranges.
- Full-blown Cigar string parsing with CigarErrors and full single nucleotide variant (SNV) support, externalized via rust-htslib dependency.
- New Ranges with inclusive/exclusive end points.
- Added commitizen.


## [0.3.0] - 2017-05-04
### Changed
- Ensure fair sampling of reads supporting ALT and REF allele.


## [0.2.0] - 2017-03-28
### Changed
- calculate ALT and REF likelihood by realigning against pseudo-haplotypes

## [0.1.0] - 2016-11-02
### Added
- initial release
