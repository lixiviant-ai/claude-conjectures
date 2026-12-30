# Data Provenance: Conjecture #40 (Green-Algal Endosymbiont Extensive mRNA Editing)

All primary sequencing archives and planetary-scale assemblies audited for [Claude Conjecture #40](https://conjectures.claude.com/genome-gazing/40) are open-access public INSDC records deposited in ENA and NCBI SRA under the [INSDC Data Policy](https://www.insdc.org/submitting-standards/insdc-status-document/) and Logan v1 S3 assemblies ([Chikhi et al., *bioRxiv* 2024](https://doi.org/10.1101/2024.07.30.605881)). Heavy raw paired-end FASTQ and SRA archives are never committed to this repository. Only the 52 pure-LF manifest-tracked frozen files (2,462,186 bytes / 2.35 MiB) locked in `sha256_manifest.json`, the standalone verifier (`verify_conjecture_40.py`), and `sha256_manifest.json` itself (54-file verification subset totaling 2,569,332 bytes / 2.45 MiB), plus `README.md`, `DATA_PROVENANCE.md`, and 4 dark-plate figure assets (60 total files in the complete case folder) live here. Because Anthropic released zero row-level pairing tables, contig IDs, spot IDs, or scripts (`page.json` contains only 6 SVG and PNG files), every reconstructed `CC40R_*` locus carries an explicit `reconstructed` provenance label.

## 1. Audited Sequencing Runs Across Three BioProjects (40 Unique ENA Runs)

All 40 unique public Illumina runs span three ENA BioProjects ([Alberti et al., *Scientific Data* 2017](https://doi.org/10.1038/sdata.2017.93); [Alberti et al., PANGAEA 2017](https://doi.pangaea.de/10.1594/PANGAEA.875581)). These cover Tara Oceans metatranscriptomes [`PRJEB6609`](https://www.ebi.ac.uk/ena/browser/view/PRJEB6609) (9 raw RNA runs), Tara Oceans metagenomes [`PRJEB4352`](https://www.ebi.ac.uk/ena/browser/view/PRJEB4352) (7 raw DNA runs and 23 Logan DNA runs), and marine plankton metagenomes [`PRJEB64422`](https://www.ebi.ac.uk/ena/browser/view/PRJEB64422) (1 raw DNA run and 7 Logan DNA runs).

Four shared BioSamples (`SAMEA2622106`, `SAMEA2622128`, `SAMEA2622391`, and `SAMEA2622417`) directly link 6 streamed WGS DNA runs (745,302,243 pairs) to 7 streamed RNA runs (723,495,096 pairs). Two RNA runs (`ERR1711937` in `SAMEA2622389` and `ERR1740118` in `SAMEA2622130`) have no same-BioSample DNA among the 8 streamed DNA runs, and two DNA runs (`ERR1740328` WGA and `ERR11733641` OTHER) are unmatched controls.

### 1A. Full-Archive Streamed RNA Runs and Flowcell Inventory (`PRJEB6609`, 9 Runs, 1,050,011,372 Pairs, 195.54 Gb)

Every RNA run was streamed end-to-end from AWS Open Data SRA objects (`results/phase1b_rna_stream_manifest.tsv`), matching ENA spot and base counts exactly (9/9 runs; 180/180 head-spot parity) and totaling 1,050,011,372 read pairs and 195,539,997,203 bp (195.54 decimal Gb). Illumina read headers match ENA `experiment_alias` metadata 100% across all 9 runs (`results/rev2_rna_flowcell_lane_inventory.tsv`): TruSeq `ERR1719161` (lane 3, `IND6`) and SMARTer `ERR1739848` (lane 7, `IND7`) share instrument `H7` and flowcell `D2C5KACXX`, whereas TruSeq `ERR1740118` (`H4:C2FHFACXX:5`, `IND3`) shares flowcell `C2FHFACXX` with none of the 46 ENA manifest runs:

| Run Accession | Batch & Protocol | Library / BioSample | Instrument : Flowcell : Lane (Index) | Read Pairs (Spots) | Exact Bases (Gb) | AWS SRA MD5 Prefix |
| :--- | :--- | :--- | :--- | ---: | ---: | :--- |
| `ERR1711886` | Repeat (`SMARTER_REP`) | `ARC_AEVAOSW_r1` / `SAMEA2622391` | `G3:662YWAAXX:3` (`IND5`) | 8,181,906 | 1,501,937,850 (1.502) | `1badaf0b...` |
| `ERR1712124` | Repeat (`SMARTER_REP`) | `ARC_AFDAOSW_r1` / `SAMEA2622417` | `H4:C2420ACXX:1` (`IND4`) | 37,642,873 | 6,724,522,626 (6.725) | `fbff2546...` |
| `ERR1739847` | Repeat (`SMARTER_REP`) | `ARC_ANGAOSW_r1` / `SAMEA2622128` | `PHOSPHORE:189:D11KBACXX:4` (`IND7`) | 45,865,458 | 8,201,222,320 (8.201) | `b7c6adb7...` |
| `ERR1712224` | Focal (`SMARTER`) | `ARC_AFDAOSW_r1` / `SAMEA2622417` | `H3:C2MHYACXX:1` (`IND4`) | 134,400,278 | 23,793,756,754 (23.794) | `5ee867b3...` |
| `ERR1739848` | Focal (`SMARTER`) | `ARC_ANGAOSW_r1` / `SAMEA2622128` | `H7:D2C5KACXX:7` (`IND7`, shared FC with `ERR1719161`) | 137,602,413 | 24,845,478,800 (24.845) | `e2b1afc8...` |
| `ERR1711937` | Focal (`SMARTER`) | `ARC_AFCAOSW_r1` / `SAMEA2622389` | `H3:C3FBYACXX:3` (`IND13`; no matched DNA) | 134,605,866 | 25,026,497,732 (25.026) | `14407aca...` |
| `ERR1712078` | Focal (`SMARTER`) | `ARC_AEVAOSW_r1` / `SAMEA2622391` | `H3:C2MNYACXX:1` (`IND5`) | 158,040,772 | 28,897,117,142 (28.897) | `d32c9c2f...` |
| `ERR1719161` | TruSeq (`TRUSEQ`) | `ARD_ANKAOSW_r1` / `SAMEA2622106` | `H7:D2C5KACXX:3` (`IND6`, shared FC with `ERR1739848`) | 201,761,396 | 39,615,467,501 (39.615) | `c6e66677...` |
| `ERR1740118` | TruSeq (`TRUSEQ`) | `ARD_ANCAOSW_r1` / `SAMEA2622130` | `H4:C2FHFACXX:5` (`IND3`, unshared FC; no matched DNA) | 191,910,410 | 36,933,996,478 (36.934) | `c9f1493a...` |

### 1B. Full-Archive Streamed Raw DNA Runs (`PRJEB4352` and `PRJEB64422`, 8 Runs, 908,516,852 Pairs, 189.12 Gb)

Every raw DNA run was streamed end-to-end with 8/8 NCBI SDL MD5 verification and bit-exact 10-of-10 spot parity against ENA (`results/phase1b_dna_stream_manifest.tsv`), totaling 908,516,852 paired spots and 189,122,472,474 bp (189.12 decimal Gb). Run `ERR868364` is absent from Logan S3 (HTTP 404), and `ERR11733641` ENA `read_count` (213,872,776) reports individual mates corresponding to 106,936,388 paired spots:

| Run Accession | Batch & Strategy (Study) | Library & BioSample | Shared-BioSample RNA | Streamed Pairs | Exact Bases (Gb) | NCBI SDL MD5 Prefix |
| :--- | :--- | :--- | :--- | ---: | ---: | :--- |
| `ERR868438` | Shared WGS (`PRJEB4352`) | `AHX_BDCIOSF_r1` / `SAMEA2622417` | `ERR1712224`, `ERR1712124` | 41,250,230 | 7,966,733,820 (7.967) | `a52b1e16...` |
| `ERR868364` | Shared WGS (`PRJEB4352`, Logan 404) | `AHX_BDCIOSF_r1` / `SAMEA2622417` | `ERR1712224`, `ERR1712124` | 151,205,195 | 29,429,107,368 (29.429) | `b9cd1f3f...` |
| `ERR1726527` | Shared WGS (`PRJEB4352`) | `AHX_AQPIOSF_r1` / `SAMEA2622128` | `ERR1739848`, `ERR1739847` | 41,144,591 | 8,032,094,069 (8.032) | `c2eed845...` |
| `ERR1726609` | Shared WGS (`PRJEB4352`) | `AHX_AQPIOSF_r1` / `SAMEA2622128` | `ERR1739848`, `ERR1739847` | 140,701,326 | 27,533,223,099 (27.533) | `db748bb1...` |
| `ERR868442` | Shared WGS (`PRJEB4352`) | `AHX_BCTIOSF_r1` / `SAMEA2622391` | `ERR1712078`, `ERR1711886` | 166,255,865 | 32,394,264,605 (32.394) | `6313b630...` |
| `ERR868493` | Shared WGS (`PRJEB4352`) | `AHX_AQDIOSF_r1` / `SAMEA2622106` | `ERR1719161` | 204,745,036 | 41,358,497,272 (41.358) | `15f0f810...` |
| `ERR1740328` | Unmatched WGA control (`PRJEB4352`) | `AHX_ALHAOSF_r1` / `SAMEA2620870` | None | 56,278,221 | 11,218,443,523 (11.218) | `a7b1ce24...` |
| `ERR11733641` | Unmatched OTHER control (`PRJEB64422`) | `BUF_AAHK_DA` / `SAMEA6009744` | None | 106,936,388 | 31,190,108,718 (31.190) | `0e6ee158...` |

### 1C. 30-Run Logan DNA Assembly Sweep (`results/phase1b_logan_dna30_summary.tsv`)

Thirty public Logan v1 DNA contig assemblies (`s3://logan-pub/c/<run>/<run>.contigs.fa.zst`) were screened across three study-strategy groups, yielding 8,106 unique winning contigs upstream and 14,448 exported contig-to-pair hits. All 17 contrary strict leads (15 unique contigs) are exported and adjudicated in `inputs/rev2_logan_dna30_contrary_leads.tsv` and `inputs/rev2_logan_dna30_contrary_contigs.fa` (paired-read verification covers the 8 streamed raw DNA runs; absence across the remaining 22 runs is scoped strictly to assembled contigs):

- **`PRJEB4352` WGS (21 runs):** `ERR1726527`, `ERR1726584`, `ERR1726609`, `ERR1726760`, `ERR1726771`, `ERR1726884`, `ERR4691821`, `ERR868347`, `ERR868371`, `ERR868422`, `ERR868438`, `ERR868441`, `ERR868442`, `ERR868476`, `ERR868477`, `ERR868489`, `ERR868492`, `ERR868493`, `ERR868502`, `ERR868505`, `ERR868513`.
- **`PRJEB4352` WGA (2 runs):** `ERR1740328`, `ERR599210`.
- **`PRJEB64422` OTHER (7 runs):** `ERR11733623`, `ERR11733634`, `ERR11733636`, `ERR11733641`, `ERR12071039`, `ERR12071040`, `ERR12071049`.

## 2. Three-Tier Verification Provenance Ledger and Exact Frozen Scope

Running `python -B -I -O verify_conjecture_40.py` (~2.0 to 3.6 seconds, Python 3.9+ standard library only, zero bare `assert` statements) executes 10 verification blocks across all 52 manifest-tracked files (2,462,186 bytes / 2.35 MiB) and catches 28/28 negative mutations under `--self-test` (25 refreshed-manifest semantic corruptions). Companion regenerator `python -B -I -O baselines/regenerate_rev2_tables.py` independently rebuilds the complete-case and closer three-run Figure-4 `LHC_II` linkage audit, 1,276-to-630 switch transition ledger with explicit 288 tie splits, all-24 `Hsp90` translations, and disjoint DNA `D01`..`D10` and switch-eligibility summaries.

Frozen decisive-specimen scope is disclosed explicitly. File `inputs/decisive_targets_panel.tsv` holds 11 frozen target windows covering 34 of 51 frozen RNA rows in `inputs/decisive_rna_reads.tsv` and 21 of 56 frozen DNA rows in `inputs/decisive_dna_reads.tsv`. Across the four panel groups, 6/54 `PsbO`, 7/34 TruSeq, 4/25 sibling, and 39/39 DNA panel spots appear in those decisive read files. Complete molecule-level paralog costs and pair-only switch transitions are exported separately in `inputs/rev2_paralog_panel_spots.tsv` (all 216 panel rows, 1,483 normalized atom costs) and `inputs/rev2_strict_rc_gain5_event_ledger.tsv` (all 1,276 pair-only calls). Within each verification block, local arithmetic, literal sequence checks, and optimization are separated explicitly from consistency checks over exported upstream summaries:

| Provenance Tier | Meaning | Covered Findings in Conjecture #40 |
| :--- | :--- | :--- |
| `locally_recomputed` | Arithmetic, literal sequence comparisons, and optimization executed directly from frozen sequences, read pairs, switch ledgers, and paralog panels using Python 3.9+ standard library only. | Enforces 52-file manifest membership, byte sizes, SHA-256 digests, pure-LF endings, zero AST `assert`s, and 13/13 `reconstructed` input tables. Recomputes decisive RNA/DNA switch DP, BioSample-matched `ERR868493.20276130`, literal replay of the 6 legacy `dna_direct_h_hits.tsv` alignments, exact Fisher and binomial tests, and complete-case plus closer three-run Figure-4 `LHC_II` linkage (Fréchet bounds, M-fixed sensitivity, attrition, exact gain-3 tails). Also recomputes the 1,276-to-630 switch ledger and 288 tie conventions, all-24 `Hsp90` Table 1/6 translations, atomic DNA `D01`..`D10` sums and switch-eligibility flag aggregations (`in_strict_std0_m_563`, 813 within-run / 809 pooled), borrowed mu = 77 cutoffs and zero-event upper bounds, 216-row (1,483-atom) / 45-budget paralog DP, 128543156 R1 two-stage vs. exhaustive placement rules, the 5-level `panel3b` same-library counterfactual, and the literal `obs_Q_sub = full_oriented_ERR1711937_205814[78:346]` coordinate crosswalk. |
| `derived_from_exported_records` | Verified arithmetically, structurally, and for internal consistency from frozen exported summary tables without possessing the complete upstream target sets or captured read pools needed to repeat the underlying searches. | Verifies `CC40R_00324` holdout sums (`rev2_cc40r_00324_holdout_summary.tsv`), single-series numeric-vs-note parity across all 30 strict rows of `rev2_g_rate_clean_cohort.tsv` and the 23-fragment difference ledger (`rev3_g_rate_replay_reconciliation.tsv`), the 32-query direct `H` ledger (`rev2_direct_h_32queries_ledger.tsv`), 17 Logan DNA30 contrary lead records and FASTA lengths plus 30-run Logan totals (`phase1b_logan_dna30_summary.tsv`), DNA reversal summaries, microhomology and flowcell inventories, Station 110 5m/50m depth-swap and lineage-split summaries, 201-contig 5'-completeness counts, 12/12 live-verified citations (`results/citations_verified.json`), and structural parity across `tier2_workflow_bounds.json` and `tier2_workflow_summary.tsv`. |
| `upstream_full_archive_or_external_tool` | Depends on full raw ENA/SRA streaming across 17 runs, Logan v1 assemblies, captured-read/assembly searches, genomic simulation, or commercial Tier 2 workflows. | Streams 1,050,011,372 RNA pairs (9 runs) and 908,516,852 DNA pairs (8 runs) end-to-end. Runs de novo k = 26 R/Y discovery across 6 RNA and 5 DNA assemblies, whole-library holdout searches across 33,451,636 RNA contigs / 1,620,615 RNA pairs / 635,936 DNA pairs / `ERR868438`, 32-query direct-H searches over 635,936 DNA pairs, 30-run Logan DNA screening (8,106 unique winning contigs), and exon-length sensitivity simulations. Executes 124 primary plus 2 exploratory = 126 completed verified Tier 2 calls across 4 Lixiviant `sequence.*` workflows returning 85 summary rows (plus 25 incomplete `sequence.mapping-candidates.v1` requests paired with independent affine scores). |

## 3. Frozen Sanitized Artifacts Manifest (52 Pure-LF Files)

Exact membership, byte sizes, pure Unix LF endings, and SHA-256 digests for all 52 manifest-tracked files (2,462,186 bytes / 2.35 MiB) are locked in [`sha256_manifest.json`](sha256_manifest.json) (8,424 bytes, SHA-256 `c9a9fa8a3e14d75bf6b46883138c1a703d0e3f867e37b21398530794f47489c0`). The standalone verifier [`verify_conjecture_40.py`](verify_conjecture_40.py) is 98,722 bytes (SHA-256 `e7e460e3063af6ef0ee0cb09ccc636bae845055bdd2f124751b2aa438d0c0c5c`), giving a 54-file verification subset totaling 2,569,332 bytes (2.45 MiB) inside the 60-file complete case folder (adding `README.md`, `DATA_PROVENANCE.md`, and the 4 `figures/*` PNG/JSON assets):

| Relative Path | Bytes | SHA-256 | Role |
| :--- | ---: | :--- | :--- |
| `baselines/conditional_fusion_exact.py` | 3,263 | `8afb03f6de08035627deb8f87d809363af58d1c6fe49c0a8378770c88ac28f96` | Exact conditional permutation and empirical parental-frequency baseline helper |
| `baselines/regenerate_rev2_tables.py` | 20,993 | `7071a76ee073f38b425df0f4c3fb7f35bc88b09e044885961257c2a5373ed64f` | Standalone stdlib regenerator for complete-case and closer Figure-4 linkage, 1,276-to-630 switch ledger with 288 tie splits, all-24 Hsp90, and disjoint DNA tables |
| `baselines/score_switches_and_q.py` | 6,306 | `f6f8bb24887e3f41534c9edd21e07885b673472a4b73b7ef4cd9f56bc472b57c` | Oriented read placement, switch competition DP, and exact Fisher/binomial calculators |
| `baselines/verify_dna_reversal_and_bounds.py` | 3,355 | `cf0a93ab3b616710e9c94803f23023dd44c2da040251b8f9049a9c75aeb18633` | Exact Poisson/NB host cutoffs, zero-event upper bounds, direct H alignment, and paralog DP |
| `inputs/decisive_competitors.tsv` | 4,543 | `144a61493ad85ce9e1ba50dff73211d12d684f5fe5e0aa6f41e28a0a9c04a7a2` | Frozen competing Q and sibling paralog contigs (`reconstructed` track) |
| `inputs/decisive_dna_reads.tsv` | 42,764 | `e5b8c93bcac620253e3dbbd9c26f260ffa59138c66f9c1a117556b13a0f9ef83` | 56 frozen raw DNA read pairs (21 covered by the 11 frozen targets) |
| `inputs/decisive_rna_reads.tsv` | 41,434 | `f9b05f0f576fd1b629e2a53937551bf484577e798afd9504f55f5df8ad4128e1` | 51 frozen raw RNA read pairs (34 covered by the 11 frozen targets) |
| `inputs/decisive_targets_panel.tsv` | 26,030 | `fab8b11d493f357844211d1bfbf9b0357edb7a9fc12bb7f51053d1857eec0f0e` | 11 frozen S/M target windows for decisive `CC40R_*` loci (`reconstructed` track) |
| `inputs/dna_direct_h_hits.tsv` | 1,560 | `40bfa4f4c681e15e3afd27a4be0b42f73bc666da072eca76bedeeb6af1d5389c` | Six raw-DNA near-hits to the initial 29 RNA H queries (0 qualifying >= 95%, >= 60 bp) |
| `inputs/lhc_nonswitch_parental_baseline.tsv` | 29,325 | `6406f5158da6abe2b641e5d0221c6636fa5c23233460c2e3c14707ad694c7717` | Within-locus non-switch parental allele frequencies for `LHC_II` linkage audit |
| `inputs/lhc_switches_for_conditional.tsv` | 58,817 | `c4267a239231f713e84b0d9f521483f7dc326a1d3412db25317bfe646fae5f9e` | All 346 reconstructed `LHC_II` switch rows (221 gain >= 5; 211 complete-case scored) |
| `inputs/paralog_support_panels.json` | 411,010 | `d4f98acdbc41272ecccb35adeb1831e22cae014896934e23c97f4f2e4e2c35fb` | All 6 placement panels (216 molecules, 1,483 atom costs) with explicit placement, tie, and overhang rules |
| `inputs/rev2_cc40r_00052_matched_dna.tsv` | 4,882 | `efdf3d17f8441c2dacd05209081d8c56805ce6ab4e19d11be175914144e146ba` | BioSample `SAMEA2622106` matched `CC40R_00052` site-93 DNA `ERR868493.20276130` and TruSeq RNA `ERR1719161.32740624` with retrieval URLs |
| `inputs/rev2_hsp90_cc40r_00267_all24.tsv` | 20,788 | `331e979af30f298cd85d4f21e4bb775ac573e4e952a9f25a4fe573940e36fcc6` | All 24 `Hsp90` `CC40R_00267` SM reads with standard-code frame translations and `KKKK`/`KKRKK` coordinates |
| `inputs/rev2_lhc_attrition_ledger.tsv` | 392,453 | `968e3a4c0c28de0caa75a8119ad979b86648c6054d8b35bcb3c48a8d1c392f4a` | Exact `LHC_II` row-level attrition ledger (666 to 211 Q20/3v and 495 to 169 Q30/5v, incl. lineage tags for closer Figure-4 subsets) |
| `inputs/rev2_logan_dna30_contrary_contigs.fa` | 4,030 | `94eac23ad09bad939638406a982b97b034ed2574f1174d18eafc7100be51bcca` | All 15 unique Logan DNA30 contrary contig sequences (17 lead rows) |
| `inputs/rev2_logan_dna30_contrary_leads.tsv` | 13,209 | `653dab4f96b247c778a840478507827583e52cfb5d5bcdee36d6524e64087115` | Row-level adjudication of all 17 Logan DNA30 contrary leads across 30 assemblies |
| `inputs/rev2_paralog_panel_spots.tsv` | 132,181 | `4c4ee8f136c8951a9e17daadb4c44871a93b716db94653edc31d788a52bdae59` | Complete 216-row molecule-level export (1,483 normalized atom costs) matching `paralog_support_panels.json` |
| `inputs/rev2_rna_h_queries_32.tsv` | 8,664 | `8fc80c28cf209743b5b5e92cb54c8ec204db2a473ddd2dc7f002d7bd36ccaa81` | All 32 canonical RNA H query sequences (29 prior + 3 featured TruSeq `ERR1740118` R1 spots) |
| `inputs/rev2_strict_rc_gain5_event_ledger.tsv` | 591,038 | `0890859da4d103177e197cddeaac92cb2da06dd32eb95b85a23e14f5cf91d5b0` | Complete 1,276-row adapter-free `Q30/5v` `STRICT_R_TO_C` pair-only gain >= 5 transition ledger (to 630 retained) |
| `inputs/rna_h_queries_29.tsv` | 8,150 | `ee0c301cebe94f5d5e8453f7892730865ce5f4ae140e386b7accf4912df96c33` | Initial 29 RNA switch and Q query sequences screened against 908.5M DNA pairs |
| `results/citations_verified.json` | 8,907 | `10523658c4e30c76dcfcb362092d5c244adf5e97eb15b3d9294bfaf6087391c1` | 12/12 live-verified references (Crossref, NCBI PMC, DataCite, Zenodo, HTTP 200) and SuperScript II note |
| `results/phase1a_logan_discovery_summary.tsv` | 849 | `6bcee6cbbc22aa9f33c42cbb0106dbf427845032dd9a2fa9ae7640d0969c93f4` | De novo k = 26 R/Y discovery summary across 6 RNA and 5 DNA Logan assemblies |
| `results/phase1b_chance_fusion_summary.tsv` | 3,051 | `9f139530071a9462a87a6ea0df39e0ead2087bea027e82968ccca36d7d9b3ba2` | Exact conditional permutation and empirical parental-frequency summary on reconstructed `LHC_II` |
| `results/phase1b_dna_host_bounds_and_exon_sensitivity.tsv` | 17,550 | `423d19b4f3084f5a678914c971fa15c5ee0279ec330eddc0f94261860d1e9151` | Host-zero Poisson/NB bounds, empirical 77-marker nuclear controls, and exon-length simulation |
| `results/phase1b_dna_reversal_summary.tsv` | 22,561 | `71f010e9121eb2d5fe9b6e4e86f0add044fc1338a49ea2be839ce4ea8f41e1b5` | Selection, composition, competition, LORO, and LOFO decomposition of broad DNA M shift |
| `results/phase1b_dna_stream_manifest.tsv` | 4,279 | `8e80c12fb6d0653d2530d705f64d22a736d455c81ffbc741da873bfc67e6ef7c` | Full-archive streaming manifest and MD5/SHA-256 receipts for all 8 raw DNA runs |
| `results/phase1b_dna_switch_and_g_controls.tsv` | 6,042 | `e2aec1653991f74373615f6b0aa4ddcccf5bdd0092f393b6539d6a2042e53097` | DNA S=A/M=C G-rate controls, switch upper bounds, and full-panel reallocation table |
| `results/phase1b_logan_dna30_summary.tsv` | 43,803 | `f5cc81e5a29b487e32b331c94f9bb13e1c25e657ff150b57941dcac637d8213b` | Complete 30-run Logan DNA sweep (14,448 raw contig-to-pair hits by run and tier) |
| `results/phase1b_rna_g_and_chemistry.tsv` | 56,028 | `85049f66f12e1c045fb60cc8469a549d4751916891de6ae8f6019f225fcf51bb` | SMARTer vs. TruSeq Fisher tests, repeat cut bins, and `Q` locus audits |
| `results/phase1b_rna_stream_manifest.tsv` | 3,220 | `82b6ba0a42229105b64ce58110872966dc158854730c517dd5a2ff3908f86a6c` | Full-archive streaming manifest and ENA/AWS receipts for all 9 raw RNA runs |
| `results/phase1b_rna_switch_summary.tsv` | 49,781 | `654406d892968f4205c73fe924d9579942f8b2a3097a97e4fc0c05981f932c7f` | Pair-only vs. post-competition RNA switch counts across runs, families, LOLO, and controls |
| `results/phase1c_five_prime_completeness.tsv` | 15,074 | `c76728809d1e9a07cb0f175219741cfd4555826abc4488e43e19b3bfd0c13b32` | Per-contig 5'-completeness features (upstream stop, start Met, dinoflagellate SL) across 201 loci |
| `results/phase1c_five_prime_summary.json` | 4,783 | `ed81f815191c6d48b29689c527c92008b4033f57b369f4b097b50076b532a4be` | Family-level summary of 5'-completeness evidence (11 both, 38 Met-only, 20 stop-only, 132 neither) |
| `results/phase1c_station110_depth_swap.json` | 2,029 | `07fbc4c64c18e8e1cedd19a92386f41196eab23a763006f02a2c088f42a4ded5` | Station 110 5m vs. 50m reciprocal RNA/DNA locus overlap and polarity metrics |
| `results/rev2_cc40r_00324_holdout_summary.tsv` | 2,750 | `29c78ff1e2fd9dfdc4509b2112708356affc4618747a0dea1dc5ea3bbeaf1782` | Whole-library exclusion audit of `ERR1712224_4209724` across 7 outside RNA runs (5 libraries), captured raw RNA, 635,936 DNA pairs, and 1 DNA assembly (`ERR868438`) |
| `results/rev2_chance_fusion_audit.tsv` | 3,962 | `a3e541e98b1ba5601c771a7b1bf4af856ae98e21e5c86945c406eb3c64cd11a9` | Complete-case `LHC_II` arm-frequency audit (n = 211, Fréchet bounds, M-fixed sensitivity, closer Fig-4 3-run `R_TO_C` 75/85 & `TRONLY` 21/22 & `Q30` 71/79, DP >= 30) |
| `results/rev2_chance_fusion_exact_tails.tsv` | 2,015 | `6d9cf4ce749ec8789866aa6e70054c14d323c3a6c1bbfb1478e81e00b3827273` | Exact non-zero decimal permutation tails for gain >= 3 (1.30E-448, 2.82E-348) and gain >= 5 |
| `results/rev2_direct_h_32queries_ledger.tsv` | 7,778 | `a855bdc75701b7ae3e0bbb239c5625bdb6d20ee6e9df697bd9c986fc9ee61360` | Lossless 32-query (+ 3 R2 controls) direct raw-DNA H screening ledger (0 >= 95%, >= 60 bp) |
| `results/rev2_dna_disjoint_decomposition.tsv` | 14,430 | `61777887d3b34893be9e7ee3d60911369c45f9056c332303f066c6959f4d9d58` | Mutually exclusive atomic `D01`..`D10` DNA partition and panel rollups (100% of 30,623 spots; shared 6-WGS split; 94.64% of broad M) |
| `results/rev2_dna_sample_pair_coverage.tsv` | 10,831 | `01fb203fbcdbdafb7367a778aa5fff8da0617a62d066752b3386010c02e9bc63` | Per-pair and per-BioSample DNA coverage matrix across all 90 active `STD0` loci |
| `results/rev2_dna_switch_eligibility.tsv` | 165,958 | `9f8f1cc8d844e4e07327b2972d537152aeef1c1d099a86b9fd796d1c98c1b8d9` | Spot-level executable DNA switch eligibility ledger (`in_strict_std0_m_563` = 563/561; 846/846 >= 17v, unmasked Q0 0/846, 0/813 within-run, 0/809 pooled) |
| `results/rev2_g_rate_clean_cohort.tsv` | 17,721 | `c9a3269f219f6721c5625f6cc1ac0316c1f8ef7a9f2f104aa0dc0a85cbfbdb32` | Single reconciled 5,059-call clean `Q30/5v` gain >= 5 adapter-free hidden `S=A/M=C` G-rate table (100% numeric-vs-note parity across all 30 strict rows) |
| `results/rev2_host_and_stn110_refinements.json` | 33,770 | `4f74ca687f949b54e2f8fb95c78021d7911e748ec423b03f3963b605cd35f0be` | Borrowed mu = 77 full exon/dispersion sensitivity grid, Station 110 lineage split, and 5'-completeness phrasing |
| `results/rev2_microhomology_audit.tsv` | 1,998 | `15397b937dafe47f3aaedc62b2b9d40b4072b9cc712f1f0c298879764088a1d0` | Strictly adapter-free vs. adapter-flagged junction microhomology audit (`MS` 1.9165 vs. 1.8660 bp; `SM` 2.3974 vs. 1.8789 bp) |
| `results/rev2_rna_flowcell_lane_inventory.tsv` | 3,946 | `660a8d2d04821821022f08b73a3bddeb020a593a0f6dd1a080bffc53fb4e1c97` | Exact Illumina read-header vs. ENA flowcell, lane, instrument, and index inventory across all 9 streamed RNA runs |
| `results/rev2_rna_library_and_loo_rates.tsv` | 5,586 | `6f69de535f6915ad42d86b7c9b169593a12223849fb1fe078223489f7accb8d0` | Per-library (6 distinct preparations), per-run (9), LOO, and chemistry-stratified switch and high-G Q rates |
| `results/rev2_switch_directionality_grid.tsv` | 9,806 | `794be816f983d11592657f24e7c9e738ad06f702962bcbec1d9ffc87e3397012` | Full `Q30/5v` (gain >= 1, 3, 5) and `Q20/3v` (gain >= 3, 5) directionality grid across raw, dup-fam, and boundary units |
| `results/rev3_g_rate_replay_reconciliation.tsv` | 8,511 | `b78480da021623185a792fe22813ab22baa7e931c63d734dc2752ad9f1fdc063` | Compact 23-fragment single-base reconciliation ledger accounting for all 75 calls (+32 A, +21 C, +19 G, +3 T) separating the 5,059-call and 4,984-call series |
| `results/rev3_panel_placement_and_counterfactual_sensitivity.json` | 8,554 | `24468507283380726a83f2c0b9f73dabe2cef28ca82c19f51ca15891a4364c3a` | Two-stage vs. exhaustive ungapped panel placement sensitivity (incl. spot 128543156 R1), 5-level `panel3b` same-library counterfactual, and `obs_Q_sub` [78:346] crosswalk |
| `results/tier2_workflow_bounds.json` | 86,546 | `5138bdeb7924019c2eb629057cc5b18fab30e254761e9ce7f66009605a601dfb` | Reconciled Tier 2 model-conditional outputs (4 completed workflows, 124 primary / 126 total calls, `obs_Q_sub = full_oriented[78:346]` crosswalk, TruSeq Q affine 182 to 202) |
| `results/tier2_workflow_summary.tsv` | 15,272 | `6e1698b8b02f078bac78ae101d0de16502004e4f96ef0c7368d0ee80c5f8801b` | Tabular summary of 85 Tier 2 reporting rows (5 + 54 + 6 + 20) across 4 completed Lixiviant `sequence.*` workflows |

## 4. Reproducing Verification Locally and Regenerating Upstream Tables

No external packages or Lixiviant credentials are required to run the standalone verifier and table regenerator:

```bash
python -B -I -O verify_conjecture_40.py
python -B -I -O baselines/regenerate_rev2_tables.py
python -B -I -O verify_conjecture_40.py --self-test
```

To regenerate upstream streaming tables from scratch, download the 9 raw RNA runs (`PRJEB6609`) and 8 raw DNA runs (`PRJEB4352`, `PRJEB64422`) via the [ENA Portal API](https://www.ebi.ac.uk/ena/portal/api/) or AWS Open Data (`s3://sra-pub-run-odp/sra/<run>/<run>`). Fetch the 30 DNA and 6 RNA Logan v1 assemblies from `s3://logan-pub/c/<run>/<run>.contigs.fa.zst` ([Chikhi et al. 2024](https://doi.org/10.1101/2024.07.30.605881)). Exact `vdb-dump --rows` commands and ENA FTP URLs for `ERR868493.20276130` and `ERR1719161.32740624` are recorded in `inputs/rev2_cc40r_00052_matched_dna.tsv`.

## 5. Upstream Tools, Standards, Enzyme Documentation, and Licenses

- **Python 3.9+ standard library:** [https://www.python.org/](https://www.python.org/) (PSF License).
- **Logan planetary-scale assemblies:** [Chikhi et al., *bioRxiv* 2024](https://doi.org/10.1101/2024.07.30.605881) (public AWS Open Data bucket `s3://logan-pub`).
- **Tara Oceans expedition molecular methods and ENA links:** [Alberti et al., *Scientific Data* 2017](https://doi.org/10.1038/sdata.2017.93) (`PMC5538240`); [PANGAEA 875581](https://doi.pangaea.de/10.1594/PANGAEA.875581). Standard manufacturer documentation identifies SuperScript II as an engineered M-MLV RNase H- reverse transcriptase (automated HTTP fetch to Thermo Fisher product pages returns HTTP 403).
- **Original audit scripts and documentation in this folder:** [MIT License](../LICENSE).

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/algal-endosymbiont-editing/
- **Conjecture Catalog Entry:** https://conjectures.claude.com/genome-gazing/40
- **Lixiviant Workflows (Tier 2 Model-Conditional Bounds, 4 Completed Live, 124 Primary / 126 Total Completed Calls, 85 Summary Rows):**
  - `sequence.fastq-qc.v2`: https://lixiviant.ai/docs/modules/sequence/fastq-qc/
  - `sequence.certified-compare.v1`: https://lixiviant.ai/docs/modules/sequence/certified-compare/
  - `sequence.paralog-molecule-support.v1`: https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/
  - `sequence.adjudicate-locus.v1`: https://lixiviant.ai/docs/modules/sequence/adjudicate-locus/
- **Lixiviant Workflow (Incomplete Local Execution, Omitted from Completed Rosters):**
  - `sequence.mapping-candidates.v1`: https://lixiviant.ai/docs/modules/sequence/mapping-candidates/
- **Upstream Standards & Baseline Tools:** Python 3.9+ (https://www.python.org/), Logan v1 (https://doi.org/10.1101/2024.07.30.605881), ENA Portal API (https://www.ebi.ac.uk/ena/portal/api/).
- **Primary Public Datasets (INSDC Data Policy https://www.insdc.org/submitting-standards/insdc-status-document/):**
  - `PRJEB6609` (https://www.ebi.ac.uk/ena/browser/view/PRJEB6609), `PRJEB4352` (https://www.ebi.ac.uk/ena/browser/view/PRJEB4352), `PRJEB64422` (https://www.ebi.ac.uk/ena/browser/view/PRJEB64422).
- **Prior Community Audits (Verified in `results/citations_verified.json`; contrasts framed as panel-dependent hypotheses):**
  - Sergei L. Kosakovsky Pond, EvoMeter Review #75 (2026-12-25): https://spond.github.io/CV.js/blog/2026-12-25-green-algal-nucleomorph-mrna-editing-conjecture-40.html
  - Hanyu Jiang & Xiao (Michael) Yue (2026-12-19, `doi:10.5281/zenodo.25415476`): https://zenodo.org/records/25415476
  - Ricardo Pinho (2026-12-21, `doi:10.5281/zenodo.25496958`; GitHub updated 2026-12-23): https://zenodo.org/records/25496958 and https://github.com/rpinho/claude-conjectures
- **Peer-Reviewed Literature & Data Descriptors (7/7 Verified in `results/citations_verified.json`):**
  - Alberti et al., *Scientific Data* 4 (2017, `PMC5538240`): https://doi.org/10.1038/sdata.2017.93
  - Alberti, Pesant & Tara Oceans Consortium, PANGAEA (2017): https://doi.pangaea.de/10.1594/PANGAEA.875581
  - Chikhi et al., *bioRxiv* (2024): https://doi.org/10.1101/2024.07.30.605881
  - Houseley & Tollervey, *PLoS ONE* 5(8) (2010, `PMC2923612`): https://doi.org/10.1371/journal.pone.0012271
  - Sarai et al., *PNAS* 117(10) (2020, `PMC7071878`): https://doi.org/10.1073/pnas.1911884117
  - Zauner et al., *FEBS Letters* 577(3) (2004): https://doi.org/10.1016/j.febslet.2004.10.060
  - Matsuo et al., *Frontiers in Plant Science* 13 (2022): https://doi.org/10.3389/fpls.2022.918543
