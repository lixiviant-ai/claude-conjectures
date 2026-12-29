# Data Provenance: Conjecture #79 (*Cyclothone* Germline-Joined Antibody)

All primary sequencing archives and reference assemblies audited for [Claude Conjecture #79](https://conjectures.claude.com/genome-gazing/79) are open-access public INSDC records deposited in NCBI SRA, ENA, and NCBI RefSeq under the [INSDC Data Policy](https://www.insdc.org/submitting-standards/insdc-status-document/). Heavy raw paired-end FASTQ files and whole-genome reference FASTAs are never committed to this repository. Only the 28 pure-LF manifest-tracked frozen files (637,972 bytes total) locked in `sha256_manifest.json` and `manifest.tsv`, plus documentation and dark-plate figures, live in this folder.

## 1. Audited Sequencing Runs Across Three BioProjects (20 Runs, 39.161 Decimal Gb)

All 20 public Illumina paired-end runs (`inputs/runs_20_cohort_metadata.tsv`) span three NCBI BioProjects (`PRJNA720393`, `PRJNA801405`, and `PRJNA1159332`; `PRJNA1257902` is cited separately as a *Polyipnus clarus* comparative reference outside the 20-run ledger). Exact integer totals across all 20 runs reach 130,104,729 read pairs and 39,161,394,042 bp (39.161 decimal Gb). Canonical nuclear host depths (`strict-14` and `20-gene` in `inputs/hk20_per_exon_depth_matrix.tsv`) weight per-gene depths by *Borostomias antarcticus* RefSeq assembly `fBorAnt1.1` ([`GCF_949987555.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_949987555.1/)) callable exons >= 75 bp (67,068 bp `20-gene` and 36,722 bp `strict-14`, reproducing 40/40 depths to `max_abs_diff` = 0.000077x <= 0.0001x; full-CDS sensitivity uses 68,526 bp and 37,395 bp). Ten primary random-shotgun *Cyclothone* runs total 61,095,717 pairs and 18,433,162,718 bp (18.433 decimal Gb), giving 4.0419x `strict-14` and 10.3126x `20-gene` summed nuclear host depth across six resolved lineages. Four Stomiiformes controls (*Sigmops elongatus* and *Gonostoma atlanticum*) and three Monterey Canyon myctophid gut controls (*Stenobrachius leucopsarus*) establish matched denominators. Two bacteria-dominated low-fish vials (`SRR38094819`, `SRR38094823`; 0.0000x) and external hybrid-capture *C. microdon* run `SRR30622723` (`PRJNA1159332`, 307,746,744 bp = 0.308 Gb, capture-skewed depth 0.8602x) stay outside the 10-fish denominator.

| Run Accession | Cohort Group (Study) | Resolved Lineage / Voucher | Instrument & Selection | Read Pairs | Exact Bases (Gb) | `strict-14` (`20-gene`) | Archive Digest Prefix |
| :--- | :--- | :--- | :--- | ---: | ---: | ---: | :--- |
| `SRR22396776` | Primary *Cyclothone* (`PRJNA720393`) | *C. acclinidens* (SIO; COI 99.85%) | NovaSeq 6000, shotgun | 8,064,301 | 2,435,418,902 (2.435) | 0.8046x (1.7492x) | `r1_md5:7af86098...` |
| `SRR22396616` | Primary *Cyclothone* (`PRJNA720393`) | *C. atraria* (SIO; 12S 99.87%, COI 99.67%) | NovaSeq 6000, shotgun | 6,367,832 | 1,923,085,264 (1.923) | 0.6051x (1.3739x) | `r1_md5:26dd5535...` |
| `SRR22396918` | Primary *Cyclothone* (`PRJNA720393`) | *C. pallida* (SIO; COI 99.85%) | NovaSeq 6000, shotgun | 8,790,927 | 2,654,859,954 (2.655) | 0.6594x (1.7949x) | `r1_md5:aff303f8...` |
| `SRR22396892` | Primary *Cyclothone* (`PRJNA720393`) | *Cyclothone* sp. divergent (ENA *C. signata*; 12S 89.97%, COI 86.00%) | NovaSeq 6000, shotgun | 7,856,888 | 2,372,780,176 (2.373) | 0.4070x (1.1542x) | `r1_md5:c488233a...` |
| `SRR22396769` | Primary *Cyclothone* (`PRJNA720393`) | *C. pseudopallida* (SIO; ultra-low host depth) | NovaSeq 6000, shotgun | 3,222,922 | 973,322,444 (0.973) | 0.0332x (0.0820x) | `r1_md5:609a3cbe...` |
| `SRR22396850` | Primary *Cyclothone* (`PRJNA720393`) | *C. microdon* (USNM; COI 100.00%; ultra-low host depth) | NovaSeq 6000, shotgun | 4,479,039 | 1,352,669,778 (1.353) | 0.0609x (0.1746x) | `r1_md5:866fea1c...` |
| `SRR17816071` | Primary *Cyclothone* (`PRJNA801405`) | *C. signata* (Breusing `Cyclothone4`; COI `OM753079` 100.00%) | NextSeq 500, shotgun | 6,686,116 | 2,013,970,808 (2.014) | 0.3199x (0.8728x) | `r1_md5:77bf4ffb...` |
| `SRR17816072` | Primary *Cyclothone* (`PRJNA801405`) | *C. acclinidens* (Breusing `Cyclothone3`; COI `OM753078` 100.00%) | NextSeq 500, shotgun | 5,844,608 | 1,760,350,833 (1.760) | 0.4130x (1.1142x) | `r1_md5:d47664f0...` |
| `SRR17816073` | Primary *Cyclothone* (`PRJNA801405`) | *C. acclinidens* (Breusing `Cyclothone2`; COI `OM753077` 100.00%) | NextSeq 500, shotgun | 5,552,362 | 1,672,446,426 (1.672) | 0.3716x (1.0719x) | `r1_md5:9af2c601...` |
| `SRR17816074` | Primary *Cyclothone* (`PRJNA801405`) | *C. acclinidens* (Breusing `Cyclothone1`; COI `OM753076` 100.00%) | NextSeq 500, shotgun | 4,230,722 | 1,274,258,133 (1.274) | 0.3672x (0.9249x) | `r1_md5:bfa617ac...` |
| `SRR22396889` | Stomiiformes control (`PRJNA720393`) | *Gonostoma atlanticum* (SIO) | NovaSeq 6000, shotgun | 5,917,042 | 1,786,946,684 (1.787) | 0.6509x (1.5320x) | `ena_r1:abba1e80...` |
| `SRR33529926` | Stomiiformes control (`PRJNA720393`) | *Sigmops elongatus* (`USNM:FISH:477532`, canonical control) | NovaSeq X Plus, shotgun | 12,437,419 | 3,756,100,538 (3.756) | 2.0732x (3.6848x) | `sra_odp:a0f25400...` |
| `SRR38094779` | Stomiiformes control (`PRJNA720393`) | *Sigmops elongatus* (`USNM:FISH:485175`) | NovaSeq X Plus, shotgun | 7,653,278 | 2,311,289,956 (2.311) | 0.6680x (1.0898x) | `sra_odp:3a7d8354...` |
| `SRR25465041` | Stomiiformes control (`PRJNA720393`) | *Sigmops elongatus* (`USNM:FISH:466497`) | NovaSeq 6000, shotgun | 1,406,718 | 424,828,836 (0.425) | 0.0798x (0.2199x) | `ena_r1:8add45ae...` |
| `SRR38094819` | Excluded low-fish (`PRJNA720393`) | *Gonostoma atlanticum* (`USNM:FISH:485184`, bacteria-dominated) | NovaSeq X Plus, shotgun | 10,186,985 | 3,076,469,470 (3.076) | 0.0000x (0.0000x) | `sra_odp:e6253479...` |
| `SRR38094823` | Excluded low-fish (`PRJNA720393`) | *Sigmops elongatus* (`USNM:FISH:485180`, bacteria-dominated) | NovaSeq X Plus, shotgun | 6,029,396 | 1,820,877,592 (1.821) | 0.0000x (0.0000x) | `sra_odp:aa70e7b6...` |
| `SRR17816090` | Myctophid gut control (`PRJNA801405`) | *Stenobrachius leucopsarus* (Breusing `Stenobrachius4`) | NextSeq 500, shotgun | 6,511,022 | 1,961,914,687 (1.962) | 0.3553x (1.0261x) | `sra_odp:3db8d7a0...` |
| `SRR17816091` | Myctophid gut control (`PRJNA801405`) | *Stenobrachius leucopsarus* (Breusing `Stenobrachius3`) | NextSeq 500, shotgun | 9,746,237 | 2,938,073,506 (2.938) | 0.2232x (0.8037x) | `sra_odp:8adcf721...` |
| `SRR17816093` | Myctophid gut control (`PRJNA801405`) | *Stenobrachius leucopsarus* (Breusing `Stenobrachius1`) | NextSeq 500, shotgun | 7,775,915 | 2,343,983,311 (2.344) | 0.3756x (1.0272x) | `sra_odp:0e18655e...` |
| `SRR30622723` | External capture (`PRJNA1159332`) | *C. microdon* (`MCZ 159020 / KUIT 3327`, outside 10-fish denom.) | HiSeq 2500, hybrid capture | 1,345,000 | 307,746,744 (0.308) | 0.8602x (0.7881x) | `ena_r1:c1f3510d...` |

Full MD5 and SHA-256 archive digests for all 20 runs live in `inputs/runs_20_cohort_metadata.tsv`. Audited BioProjects are [`PRJNA720393`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA720393) ([Hoban et al., *PeerJ* 2022](https://doi.org/10.7717/peerj.13790)), [`PRJNA801405`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA801405) ([Breusing et al., *ISME Communications* 2022](https://doi.org/10.1038/s43705-022-00195-4)), and [`PRJNA1159332`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1159332); [`PRJNA1257902`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1257902) (*Polyipnus clarus*) is cited separately as a comparative Stomiiformes reference.

## 2. Three-Tier Verification Provenance Ledger

Running `python -I -O verify_conjecture_79.py` (under 15 seconds, Python 3.9+ standard library only, zero bare `assert` statements) runs 12 verification blocks across all 28 manifest-tracked files (637,972 bytes) and catches 44/44 refreshed-manifest negative mutations under `--self-test`. Every finding falls into one of three explicit tiers:

| Provenance Tier | Meaning | Covered Findings in Conjecture #79 |
| :--- | :--- | :--- |
| `locally_recomputed` | Recomputed directly from frozen read pairs, FASTA coding sequences, HSP tables, placement panels, and count ledgers using Python 3.9+ standard library alone. | Verifies 28-file manifest membership, byte sizes, SHA-256 digests, pure-LF endings, zero BOM, and 44/44 `--self-test` rejections. Recomputes callable >= 75 bp exon weights (`inputs/hk20_per_exon_depth_matrix.tsv`, 40/40 depths to 0.0001x) plus full-CDS and LOO sensitivities, and V-pair membership totals across 46 rows. Checks spot-level FASTQ SHA-256 digests, Phred+33 floors, direct `SRR22396918.8311409` 33-bp re-merge into 269 bp spanning [123, 231), 4-run 680-bp `IGL` composite coverage (501/680 multi-run and 572/680 best single run), and stop-free translations across 10 junction rows (5 junction-spanning fragments: 2 H and 3 L sharing the same 27-mer; `duplicate_family` 448933 and 449047 collapsed). Reconciles all 17 forensic borderline V+RSS spots against 184 exported HSPs (`inputs/vrss_1124839_orthology_hsps.tsv`), recomputes 37/51 (72.55%) post-RSS DP identity between spots 1124839 and 1931323, checks primary 119-to-118-to-117 drops, checks the exported 240-control summary transition table (6 broad and 13 detailed counts, without per-spot ID replay; `inputs/vrss_eligibility_attrition_crosswalk.tsv`), and verifies symmetric V-only separation. Checks all 31 pathway forensic rows (`CD79A` Ex3 89-nt 2+25 nt deletion, complex net -7 nt edit-distance-8 acceptor on 4270832, partial unphased Ex5 reads, `AICDA` Ex2 `R28*`/`Y32*`/`Q*`/`**` with `aa 47-55` 7/9 `IFDFGHLHN` and *Borostomias* `CACGTT` alignment, *Sigmops* `IGHM_TM` spot 6267471) and 33 audited `BAFF` spots (10 Ex4 spots = 9 distinct paired sequences). Recomputes 20 * d > 3 * L flags across 16 rows, 13 `paralog_panel_support` budget enumerations (`A1`, `A2`, `B1`, `B2`), and 72 combinatorial `Fraction` bounds. Also recomputes exact global Levenshtein distances (exported 63-vs-63 = 9 plus additional standalone 63-vs-62 = 8 slice check, 375-vs-336 = 60/63, 339-vs-336 = 28/31) and exact global affine DP optimal costs on all 30 locus specs (plus additional standalone budget-15 enumeration on 2347814). Also recomputes all 116 `JRSS` conditional Poisson rows (`[C/(C+D)]^m`, `20-gene`, full-CDS, `q_05`, Fisher tails, same-project check), deterministic seeded replays of parametric rate scaling and all-10-depth binomial hit-level retention plus half-rate sensitivity (seed 20261226), 21 pathway normalizations, 16 FASTA CDS lengths, and 22 Nei-Gojobori `dN/dS` rows plus the 20-row selection sensitivity matrix. |
| `derived_from_exported_records` | Verified arithmetically and structurally from frozen summary tables inside `inputs/` and `results/` without rerunning full-archive alignments. | Checks exact 20-run integer totals (130,104,729 pairs, 39,161,394,042 bp across 3 BioProjects; 10 primary *Cyclothone* 61,095,717 pairs, 18,433,162,718 bp, 4.0419x `strict-14`, 10.3126x `20-gene`, `SRR30622723` excluded). Verifies 20-run mixed vs. catfish-ablated vs. true V-only cohort totals (`results/vrss_symmetric_vonly_and_mixed.tsv`), DB class count totals (891/889/657, without enumerating every reference accession), 77-pair borderline QC crosswalk (`inputs/vrss_77_borderline_qc_crosswalk.tsv`), 31/31 live-verified citations (`results/citations_verified.json`), and 63 Tier 2 summary rows (53 unique `call_id`s) plus 30 anchored-allele specs (`inputs/tier2_adjudicate_locus_specs.tsv`). |
| `upstream_full_archive_or_external_tool` | Depends on full raw SRA/ENA FASTQ archives across the 20 runs, RefSeq *Borostomias antarcticus* (`GCF_949987555.1`), NCBI `BLAST+ 2.17.0+` screening, or live Tier 2 Lixiviant workflow executions. | Full-archive V+RSS and canonical `IgJ+23-RSS` scanning across 130.1M read pairs; `BLASTX`/`BLASTN 2.17.0+` classification across mixed (891 seqs), catfish-ablated (889 seqs), true V-only (657 seqs), and `BAFF` (`-seg yes`/`-seg no`, 114,968 pairs) screens; housekeeping 20-marker read extraction; and 53 unique live Tier 2 calls across `sequence.fastq-qc.v2`, `sequence.certified-compare.v1`, `sequence.paralog-molecule-support.v1`, and `sequence.adjudicate-locus.v1`. |

## 3. Frozen Sanitized Artifacts Manifest (28 Pure-LF Files)

Exact set membership, byte sizes, pure Unix LF endings, and SHA-256 digests for all 28 manifest-tracked files (637,972 bytes total) are locked in [`sha256_manifest.json`](sha256_manifest.json) and [`manifest.tsv`](manifest.tsv):

| Relative Path | Bytes | SHA-256 | Role |
| :--- | ---: | :--- | :--- |
| `baselines/reproduce_raw_vs_host_depth_baseline.py` | 10,971 | `8f117b3ab961beda3d2cec10355535d074f8dbc21688f4daa353850385d87401` | Standalone stdlib contrast of naive raw-bp, aggregate Poisson, and unfiltered V-set baselines vs. reconciled audit |
| `inputs/baff_audited_spots.tsv` | 33,299 | `efe39a80701b8d08424288e6fb97f62787354c45ae7d81dd2e321fa3415f8196` | Complete 33-spot masked (`-seg yes`) and unmasked (`-seg no`) `BLASTX 2.17.0+` `BAFF` audit (10 Ex4 spots = 9 distinct paired seqs) |
| `inputs/cyclothone_v_pair_membership.tsv` | 10,064 | `43baf48744814d2292cb6e80e7181ba91ce8a98914d16734f61460bd58a0087e` | Complete 46-row *Cyclothone* V-pair membership ledger (probe raw/distinct, broad distinct, disrupted copies, decoys, external) |
| `inputs/hk20_per_exon_depth_matrix.tsv` | 5,038 | `5d1cb781883c470635966614f92fc8dd7377b280210815eafa05d8f7c8db129e` | Per-exon depth matrix across 20 housekeeping markers with callable >= 75 bp weights (67,068/36,722 bp) and full-CDS lengths |
| `inputs/igl_680bp_composite_support.tsv` | 3,691 | `34f83534a040f71989e093b4d9c816450da24f67067ae438b5fa8a3f86f3f921` | Per-mate coverage map (15 mates across 4 runs; 501/680 = 73.68% multi-run; 572/680 = 84.12% best single run `SRR22396776`) |
| `inputs/joined_igh_igl_consensus.fa` | 16,979 | `6bd3a9e765797ebb8a392bb1e29da668ac3334d1524b3e1a21136276ee4679ba` | Frozen genomic, spliced CDS, and protein sequences for joined `IGH`/`IGL`, `IGHM`, `IGKC`, `CD79A` Ex3, and *Sigmops* controls |
| `inputs/junction_fragments_exact.tsv` | 13,497 | `676e5cdd7ffe95cc5bcab51c09053ced9e4785392002800f8c9d50e7a9d9b1fa` | All 10 exact paired-end junction fragments (5 strict: 2 H + 3 L sharing the same 27-mer; 2 dup-family; 3 partial CDR3) with SHA-256 |
| `inputs/non_ig_vset_divergence_reads.tsv` | 3,384 | `8c870ecf079a1e0aa972a27445a6ec1b56697252bca7f32f03ec3cebe154a445` | Exact 20 * d > 3 * L third-locus divergence stress windows (2 disrupted antibody copies + 6 `PIGR`/`CD300` reads, DNA & protein) |
| `inputs/panel_support_inputs.json` | 102,616 | `6e59bcf00dcc3eac2081a1b88d832a60dd099cb1cc6083240b76a11b30c40c1a` | All 13 explicit placement panels verifying 100% parity with `sequence.paralog-molecule-support.v1` |
| `inputs/pathway_forensic_reads.tsv` | 35,325 | `8e08d31cc2b2d18fd071a4f3a3bffc70d677714763edb78610c83a57e6034d53` | All 31 exact paired-end pathway reads (`CD79A` Ex3/partial Ex5, `AICDA` Ex2 with *Borostomias* `CACGTT` and Q11 details, `BAFF`, controls) |
| `inputs/runs_20_cohort_metadata.tsv` | 7,840 | `62ed5fe22d8a0081b7f3ebcedd33f06834861273def811b56b5e85ee8b590c78` | Complete 20-run cohort ledger across 3 BioProjects with taxonomy, integer base counts, `strict-14`/`20-gene` depth, and digests |
| `inputs/tier2_adjudicate_locus_specs.tsv` | 15,338 | `951dffcfda6ed233abdfb6b010a2a269092f754f41aece9892d5649cd5314fda` | Complete 30-case `sequence.adjudicate-locus.v1` input slices, coordinates, comparator notes, budget rules, and SHA-256 digests |
| `inputs/vrss_1124839_orthology_hsps.tsv` | 39,830 | `7cc753655fa38a9a28c481d4aa650066ec3dc595108e85b471aa4883742c9602` | Full 184-row `BLASTX`/`BLASTN 2.17.0+` HSP ledger covering all 17 forensic borderline spots (including all 3 competing nt hits) |
| `inputs/vrss_77_borderline_qc_crosswalk.tsv` | 21,200 | `36b3e52c85975921158b77958c7ed70f9f7e37dfd6a50f1e53b5615db84ff682` | Complete 77-pair borderline V+RSS QC crosswalk linking `sequence.fastq-qc.v2` to all 17 forensic borderline spots |
| `inputs/vrss_borderline_forensics.tsv` | 22,143 | `e2bb3101dfff4ffe5f43b1e91622cc2a1b24b1185dd264ec0639cccb53ff3be9` | All 17 forensic borderline V+RSS spots (spot 1124839 `unresolved_igv_tcr_candidate`, spots 1931323/1056625, catfish artifacts, controls) |
| `inputs/vrss_eligibility_attrition_crosswalk.tsv` | 15,180 | `0bca450b5faf300ac6724260a5231e6fa460e607d64794fd39ef375ef04d49c4` | DB class count totals (891/889/657), 77-QC blind Ig exclusions, primary 119-to-117 drops, and exported 240-control summary transition table |
| `results/citations_verified.json` | 19,529 | `efc7d98204d76543a11f970449e9df8ab477a2f317e7149766978823beb4938b` | 31/31 live-verified citations (18 Crossref/PubMed/PMC DOIs, 10 NCBI E-utilities records, 2 web records, 1 R stats reference) |
| `results/counts_combinatorial_bounds.tsv` | 9,592 | `ccd110e75e8bf3fa378b069b4dea640c76896ba96ff3f08f132cd49856bd456b` | 72 exact `Fraction` per-fish combinatorial copy-number miss bounds vs. naive pooled Poisson baseline |
| `results/dnds_and_coding_lesions.tsv` | 13,552 | `d11c63eabf74a48257e937696ccd63074911d044094e4e9868a3643be144372e` | 22 Nei-Gojobori JC `dN/dS` rows (kappa = 1.0 and 2.2, 2,000-rep CIs) plus 21 descriptive coding rows and defined 9/156 counting unit |
| `results/dnds_sensitivity_matrix.tsv` | 3,031 | `5fa1437aaa26c1993c77ce8cb4557c65e87fb268c414a10a9a05f675a8534c54` | 20-row selection sensitivity matrix (341-codon baseline, all 5 LOO pools, restored 360-codon and 112-codon `IGL` `gap_55`/`gap_57`) |
| `results/fish_10row_master_table.tsv` | 2,528 | `b016f78d140a1ae008940bb48129fe60a348b80cfead5390a8eb7a17e7240e96` | Per-fish locus and junction matrix across all 10 primary *Cyclothone* runs plus separated external `SRR30622723` |
| `results/immune_pathway_decay_summary.tsv` | 9,550 | `cc9aa7d918f2e09db65edf591054e0a42f0665cf124ec111e7edc0da8401c497` | 17 *Sigmops*-normalized (1.9496x) immune genes (`detected` status, exact `P_cond`/`q_05`) plus 4 unscored signaling controls |
| `results/jrss_host_depth_denominators.tsv` | 37,016 | `a3e0d63614922160be48dd87c6d25e1433489aa1dd1662d79b7ea0a5d3fb5279` | 20 per-run canonical `IgJ+23-RSS` counts plus 96 scaled rows (`[C/(C+D)]^m`, `20-gene`, full-CDS, `q_05`, Fisher tails, LOO, same-project) |
| `results/sensitivity_depth_matched.tsv` | 13,307 | `781276d67ea23d142a4250a6fd98101bbca0b799d6b8e86d83e740b4b510cad1` | 12 modeled locus sensitivity rows (incl. 0.5x rate), 9 parametric scaling rows, and 22 all-10-depth binomial hit-level retention rows |
| `results/tier2_sequence_workflow_summary.tsv` | 26,709 | `c796b2801a6e3e1333c358bd3bda26a57d7900c2288365ac7f943819352aa19a` | 63 summary rows across 53 unique live verified calls of 4 public Lixiviant `sequence.*` workflows (additional standalone checks labeled) |
| `results/vrss_20run_classifier_summary.tsv` | 4,150 | `46598b8494104af3fd4eeece8b6ab317e8cd76302d61b3783696217757588698` | RefSeq-balanced V+RSS classification totals across all 20 runs (`full`, `first_5m`, and `uniform_5m` windows) |
| `results/vrss_symmetric_vonly_and_mixed.tsv` | 13,483 | `a4b2ab4f5bb6d6f6163fb4bc40404b824029196e13c08a0da977c189652abfa1` | Symmetric mixed (891 seqs), catfish-`IGHD`-ablated (889 seqs), and true V-only (657 seqs) cohort totals plus per-run separation |
| `verify_conjecture_79.py` | 129,130 | `01e955e06e130ac2b1f96ba0e81b0937a15685934b87c7918c5c9ddc08e55905` | Standalone Python 3.9+ verifier (12 verification blocks, under 15 s, 44/44 refreshed-manifest `--self-test` negative mutations) |

## 4. Reproducing Verification Locally

No external packages or Lixiviant credentials are required to run the standalone verifier and baseline contrast script:

```bash
python -I -O verify_conjecture_79.py
python -I -O verify_conjecture_79.py --self-test
python -I -O baselines/reproduce_raw_vs_host_depth_baseline.py
```

Raw paired-end Illumina archives for all 20 SRA/ENA runs resolve via the [ENA Portal API](https://www.ebi.ac.uk/ena/portal/api/) and [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra) using the accessions listed in Section 1.

## 5. Upstream Tools, Standards, and Licenses

- **Python 3.9+ standard library:** [https://www.python.org/](https://www.python.org/) (PSF License).
- **NCBI BLAST+ 2.17.0+:** [https://blast.ncbi.nlm.nih.gov/](https://blast.ncbi.nlm.nih.gov/) (Public Domain; [Camacho et al., *BMC Bioinformatics* 2009](https://doi.org/10.1186/1471-2105-10-421)).
- **R Core Team `stats::poisson.test`:** [https://stat.ethz.ch/R-manual/R-devel/library/stats/html/poisson.test.html](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/poisson.test.html) (exact two-sample conditional binomial test of two Poisson rates).
- **Nei-Gojobori substitution estimator:** [Nei & Gojobori, *Molecular Biology and Evolution* 1986](https://doi.org/10.1093/oxfordjournals.molbev.a040410).
- **Original audit scripts and documentation in this folder:** [MIT License](../LICENSE).

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/cyclothone-germline-antibody/
- **Conjecture Catalog Entry:** https://conjectures.claude.com/genome-gazing/79
- **Lixiviant Workflows (Tier 2 Model-Conditional Bounds, 4 Executed Live, 53 Calls / 63 Rows):**
  - `sequence.fastq-qc.v2`: https://lixiviant.ai/docs/modules/sequence/fastq-qc/
  - `sequence.certified-compare.v1`: https://lixiviant.ai/docs/modules/sequence/certified-compare/
  - `sequence.paralog-molecule-support.v1`: https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/
  - `sequence.adjudicate-locus.v1`: https://lixiviant.ai/docs/modules/sequence/adjudicate-locus/
- **Lixiviant Workflow (Excluded Non-Zero Diagnostic Run):**
  - `sequence.mapping-candidates.v1`: https://lixiviant.ai/docs/modules/sequence/mapping-candidates/
- **Upstream Baseline Tools & Statistical Reference:** Python 3.9+ (https://www.python.org/), NCBI BLAST+ 2.17.0+ (https://blast.ncbi.nlm.nih.gov/), R `stats::poisson.test` (https://stat.ethz.ch/R-manual/R-devel/library/stats/html/poisson.test.html).
- **Primary Public Datasets & Reference Accessions (10/10 NCBI E-utilities Verified, INSDC Data Policy https://www.insdc.org/submitting-standards/insdc-status-document/):**
  - BioProjects: `PRJNA720393` (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA720393), `PRJNA801405` (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA801405), `PRJNA1159332` (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1159332), and *Polyipnus clarus* `PRJNA1257902` (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1257902).
  - Reference genome and orthology anchors: *Borostomias antarcticus* `GCF_949987555.1` (https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_949987555.1/) and *Sebastes umbrosus* `XM_037796537.1` (https://www.ncbi.nlm.nih.gov/nuccore/XM_037796537.1).
  - Immune gene anchors: *Borostomias* `cd79a` `XM_084444691.1` (https://www.ncbi.nlm.nih.gov/nuccore/XM_084444691.1), *Borostomias* `aicda` `XM_084445074.1` (https://www.ncbi.nlm.nih.gov/nuccore/XM_084445074.1) and `XP_084301200.1` (https://www.ncbi.nlm.nih.gov/protein/XP_084301200.1), and *Gadus morhua* `CAB91962.1` (https://www.ncbi.nlm.nih.gov/protein/CAB91962.1).
- **Prior Independent Audit (HTTP 200 Verified):** Sergei L. Kosakovsky Pond, EvoMeter (2026-12-20, https://spond.github.io/CV.js/blog/2026-12-20-bristlemouth-preassembled-antibody-conjecture-79.html).
- **Peer-Reviewed Literature (18/18 Verified in `results/citations_verified.json`):**
  - Hoban et al., *PeerJ* 10 (2022): https://doi.org/10.7717/peerj.13790
  - Breusing et al., *ISME Communications* 2 (2022): https://doi.org/10.1038/s43705-022-00195-4
  - Star et al., *Nature* 477 (2011): https://doi.org/10.1038/nature10342
  - Swann et al., *Science* 369 (2020): https://doi.org/10.1126/science.aaz9445
  - Roth et al., *PNAS* 117 (2020): https://doi.org/10.1073/pnas.1916251117
  - Mirete-Bachiller et al., *Molecular Immunology* 132 (2021): https://doi.org/10.1016/j.molimm.2021.01.022
  - Malmstrøm et al., *Nature Genetics* 48 (2016): https://doi.org/10.1038/ng.3645
  - Nei & Gojobori, *MBE* 3 (1986): https://doi.org/10.1093/oxfordjournals.molbev.a040410
  - Kokubu et al., *The EMBO Journal* 7 (1988): https://doi.org/10.1002/j.1460-2075.1988.tb03215.x
  - Lee et al., *The Journal of Experimental Medicine* 191 (2000): https://doi.org/10.1084/jem.191.10.1637
  - Rumfelt et al., *PNAS* 98 (2001): https://doi.org/10.1073/pnas.98.4.1775
  - Pettinello & Dooley, *Biomolecules* 4 (2014): https://doi.org/10.3390/biom4041045
  - Ghaffari & Lobb, *The Journal of Immunology* 162 (1999): https://doi.org/10.4049/jimmunol.162.3.1519
  - Guselnikov et al., *Frontiers in Immunology* 9 (2018): https://doi.org/10.3389/fimmu.2018.01079
  - Saha et al., *J. Exp. Zool. B* 322 (2014): https://doi.org/10.1002/jez.b.22558
  - Findly et al., *Dev. Comp. Immunol.* 170 (2025): https://doi.org/10.1016/j.dci.2025.105443
  - Camacho et al., *BMC Bioinformatics* 10 (2009): https://doi.org/10.1186/1471-2105-10-421
  - Salinas, Fernández-Montero, Ding & Sunyer, *Dev. Comp. Immunol.* 121 (2021, `PMC8177558`): https://doi.org/10.1016/j.dci.2021.104079
