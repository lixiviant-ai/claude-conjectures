# Data Provenance: Conjecture #289 (Giant Oarfish *LHB* and Comparative *LHB*/*FSHB* Loss)

All primary sequences, assemblies, and raw read archives audited for [Claude Conjecture #289](https://conjectures.claude.com/genome-gazing/289) are open-access records hosted by INSDC (NCBI / ENA / DDBJ) under the [INSDC Data Policy](https://www.insdc.org/submitting-standards/insdc-status-document/) (Public Domain / unrestricted reuse with citation). Heavy raw FASTQ, BAM, and full-genome FASTA archives are never committed to this repository; only the 63 pure-LF frozen sanitized files under `inputs/` and `results/` verified by `verify_conjecture_289.py` are tracked here.

## 1. Primary Public Accessions and Checksums

| Role | Accession | Organism | BioSample | Size (bytes) | Published / Verified MD5 | SHA-256 | Source URL |
| :--- | :--- | :--- | :--- | ---: | :--- | :--- | :--- |
| Giant oarfish assembly | [`GCA_900302585.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_900302585.1/) | *Regalecus glesne* (`fish_47`) | `SAMEA4028802` | 675,406,373 | `c57f47818a39f1a1260aab86ea31ead9` | `18c8a181ce027daa9f050d8cf8aee4064223b40ed4ba172d939904738a36da12` | [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_900302585.1/) |
| Giant oarfish raw WGS SRA | [`ERR1473891`](https://www.ebi.ac.uk/ena/browser/view/ERR1473891) | *Regalecus glesne* (`fish_47`) | `SAMEA4028802` | 19,715,349,292 | `e17bb2ec9731be354ca7aa9ef122c42a` | `0179993e130777122bdecf360c8626f4e49df02c944b675289e2e9afa0431b01` | [AWS SRA ODP](https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR1473891/ERR1473891) |
| Russell's oarfish assembly | [`GCA_060712675.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_060712675.1/) | *Regalecus russelii* | `SAMN41562722` | 725,690,425 | `c7383d3910cb1a847eb07011dfaa0128` | `5d21b52c5e50188a9233a595ff1b6c2093b9bce844be92faf1d66e4a1457dc82` | [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_060712675.1/) |
| Ribbonfish assembly (Exon 3 comparator; Exon 2 `CGT` Arg at Cys-2) | [`GCA_060712655.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_060712655.1/) | *Trachipterus ishikawae* | `SAMN41562723` (0 public SRA runs) | 1,025,878,333 | `cd719ea1b79136dc0adae1b2c6c12bcf` | `cb607d8d92f20334b8aa41531f1ec393373838db9909415ca46fc9d120876c5b` | [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_060712655.1/) |
| RefSeq protein query panel | `multi_refseq` (`protein_panel.faa`) | Teleostei | RefSeq | 2,447 | `a472a2a5fecae31e9519fb650bb88915` | `955632aeec671f72c863ef4290bc040ec66ee58ac5fdfc90dac54614595e67f1` | [NCBI E-utilities](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi) |

**ENA vs. SRA lossless equivalence:** Unpacking `ERR1473891` with NCBI `fasterq-dump` 3.4.1 yields 91,928,279 paired 150-bp reads (183,856,558 reads, 27.58 Gb, 0 orphans; R1 = R2 = 41,535,756,656 bytes). Checking the first 50,000 reads against ENA `ERR1473891_1.fastq.gz` (`ERR1473891.1` through `ERR1473891.50000`) confirms 50,000 of 50,000 exact matches in spot ID, sequence, and Phred+33 quality string (`results/sha256_manifest.json`).

**Whole-gene 12/12 canonical-Cys positive controls:** Because *Trachipterus ishikawae* `CM193889.1` carries `CGT` (Arg) at Exon 2 canonical Cys-2 (12 raw / 11 canonical Cys; ONT NextDenovo v2.0 100x, 0 public SRA runs for `PRJNA1117221` / `SAMN41562723`), *T. ishikawae* is kept strictly as the Exon 3 lampridiform frame comparator, while verified 12/12 canonical-Cys controls rely on *Gadus morhua* (`GCF_902167405.1`, RefSeq `XM_030378788.1` / `XP_030234648.1`; note `XM_030344061.1` is *agps*) and PacBio HiFi *Harpadon nehereus* (`GCA_048545015.1`, `JBLAWW010001205.1`, gapless 32,873-bp *COX20*–*ARFGEF3* slot; `results/trachipterus_lhb_exon_audit.tsv`).

## 2. Comparative Genome Cohort (29 Scanned Assemblies + 4 Reference Controls)

All 29 full-genome scanned assemblies (with exact TaxID, BioSample, release date, contig/scaffold N50, and genomic FASTA SHA-256) plus 4 RefSeq/GFF reference controls (`GCF_000225785.1`, `GCA_000325985.2`, `GCF_902167405.1` *Gadus morhua*, `GCF_011004845.1` *Esox lucius*) are recorded in [results/comparative_manifest.tsv](results/comparative_manifest.tsv):

- **Myctophiformes (14 assemblies, 11 species):** 12 primary (`GCF_963280865.1`, `GCF_963454915.1`, `GCF_963921795.1`, `GCF_963924005.1`, `GCF_964188405.1`, `GCF_951216825.1`, `GCA_039105355.1`, `GCA_049308485.2`, `GCA_987222375.1`, `GCA_987459045.1`, `GCA_990211875.1`, `GCA_990211885.1`) plus 2 alternate haplotypes (`GCA_963281105.1`, `GCA_963454925.1`).
- **Derived deep-sea Aulopiformes (6 assemblies, 5 species):** `GCF_963971535.1`, `GCA_040955285.2`, `GCA_965279225.1` (`SAMEA114806302`, *Bathysaurus mollis* strictly intergenic 21,121-bp *COX20*–*ARFGEF3* slot), `GCA_048564825.1` (`SAMN42749740`, second *Bathysaurus mollis* BioSample, exact strictly intergenic 20,010-bp *COX20*–*ARFGEF3* slot specific to `GCA_048564825.1`), `GCA_048564785.1`, `GCA_048544905.1` (*Ipnops sp. HX-2024h*, `candidate_remnant_no_intact_receptor` with 470-bp degraded 3' `LHCGR1` Exon 11 remnant exported in `results/ipnops_lhcgr1_remnant.tsv`).
- **Basal deep-sea Aulopiformes (1 assembly):** *Parasudis fraserbrunneri* `GCA_900302295.1` (`SAMEA4028766`, contig N50 4,177 bp).
- **Shallow / estuarine Aulopiformes positive controls (4 assemblies, 4 species):** *Harpadon nehereus* PacBio `GCA_048545015.1`, *Latropiscis purpurissatus* `GCA_988284235.1`, *Synodus sageneus* `GCA_988287525.1`, *Saurida undosquamis* `GCA_988285385.1`.
- **Muraenolepididae (2 assemblies, 2 species):** *Muraenolepis orangiensis* `GCA_027704905.1` (`SAMN25602345`; same BioSample as `SRR17897366`) and *M. marmorata* `GCA_900302325.1` (`SAMEA4028780`).
- **Coelacanthiformes (2 long-read assemblies, 1 BioSample `SAMN39710040`):** *Latimeria chalumnae* `GCF_037176945.1` (primary, gapless 40,423-bp strictly intergenic *ARL14EP*–*KCNA4*) and `GCA_037215105.1` (1.35 Gb partial alternate haplotype), sharing exact 141/141 bp (100.00% nucleotide identity) oriented DNA for the 47-aa 3' *FSHB* remnant.

Additional public follow-up records referenced for scope boundaries (metadata verified, not raw-read audited): *R. russelii* adult brain RNA-seq `SRR29199358` (`SAMN41560642`), *Latimeria menadoensis* (`DRP000666`, `SRR576101`), and all 55 NCBI SRA / 41 ENA Myctophiformes RNA-seq runs tabulated in [results/lanternfish_rna_reconciliation.tsv](results/lanternfish_rna_reconciliation.tsv).

## 3. Verification Provenance Tiers (`verify_conjecture_289.py`)

Running `python -I -O verify_conjecture_289.py` (~6.1 s runtime) checks all **63** frozen pure-LF files and tags every check block with one of three provenance levels:

| Provenance Tag | Meaning | Covered Findings in Conjecture #289 |
| :--- | :--- | :--- |
| `locally_recomputed` | Recomputed directly from frozen primary FASTA/FASTQ/TSV bytes inside `inputs/` and `results/` using Python 3.10+ standard library only (zero external binaries or network). | 63/63 SHA-256 + Unix LF manifest; 4/4 negative `--self-test` mutations; Exon 2/3 translations, `blocks.tsv` (0 readthrough labels), and 6-path locked 28-bp block (ED = 20, 6 mm); 82-pair anchor rules & exact Q20 predicates; exported `ERR1473891.89464032` raw-pair edit distances (`ed_D` = 18, `ed_I` = 18); 1,148 panel edit distances, `ERR1473891.15928008` counterexample (`ed_D` = 2, `ed_I` = 2), and 21 distinct local inward spans; 241 control mate rows (231 unique spots) and 37-spot stress-test binomials; *T. ishikawae* Exon 2 `CGT` & 12/12 canonical-Cys controls; Moray cod 9-ref Exon 2 & 3-*Gadus* Exon 3 gap enumerations; *Ipnops* 470-bp remnant translation (`RDLCLL*YRCGC`); coelacanth 141/141 bp oriented DNA identity & 47-aa translation; lanternfish 29-taxon translations & parsimony-informative sites (94 / 93 / 291 / 181). |
| `derived_from_exported_records` | Verified arithmetically and structurally from frozen tabular/JSON exports inside `results/` without rerunning upstream binaries. | Exact `I`-ref deletion positions (`G413`: 1, `A414`: 36 events / 32 spots, `T417`: 1, `T419`: 1) & 31 shared clean `D` intersection across both references and aligners (`bwa_mem_junction_reconciliation.tsv`); paired two-index synthetic spike-in contingency summaries (6,000 inputs, 3,751 true spanning, 3,151 strict calls with 0 swaps, 2,184/2,619 intact, `bwa_mem_synthetic_spikein.json`); exact closed uniform-cutoff-57 656 Mb minimum 21-rep subset sums (39 / 81 / 921 / 976 / 1,088; 19-spot range 976–1,007 vs. 5-paralog 1,099–1,131); anchored affine CSV counts; exact 20,010-bp `GCA_048564825.1` *Bathysaurus* 3-table consistency (alongside 21,121 bp on `GCA_965279225.1`); 44/44 single-copy IQ-TREE 2.4.0 raw pairwise p-AU < 0.001 (max 0.000710, joint-16 max 0.00146, leave-*Notolepis* `H2` 0.109) & 64 candidate trees; 17-copy synteny (`OZ502854.1` `chrnb2`–`s100t`, `kcna4` reconciled) & 25-run quartet strata. |
| `upstream_full_archive_or_external_tool` | Depends on full raw archives (91.93M-pair scanned input, 656 Mb assembly), external bioinformatics binaries, or live Lixiviant workflows whose frozen outputs are audited downstream. | Unmodified `scan_pairs.cpp` (91,928,279-pair scanned archive input; 0 intact under the four declared flank rules); exact seed-free `scan_endpoints.cpp` (22 reads x 656,003,707 bp at uniform cutoff 57; 0 same-scaffold alternatives through 57 edits, weak 64-edit similarity outside [150, 900)); 3,741,720-pair (4.07%) BWA-MEM 0.7.19-r1273 / minimap2 2.31-r1302 / SAMtools 1.24 alignments & local 31-pair altered-mate positive control; upstream control FASTQ recruitment (not bundled inside `control_loci_reads.tsv`) & 2-locus het-indel BWA check; 29-genome BLAST+ 2.17.0+; MAFFT 7.526; IQ-TREE 2.4.0; and live Tier 2 Lixiviant workflows. |

## 4. Frozen Sanitized Artifacts Manifest (63 Pure-LF Files)

Exact set membership (0 missing, 0 extra), byte sizes, pure Unix LF line endings (0 CRLF), and SHA-256 digests for all **63** frozen sanitized files (24 under `inputs/` and 39 under `results/`, excluding `results/sha256_manifest.json` itself) are stored in [results/sha256_manifest.json](results/sha256_manifest.json); [results/manifest.tsv](results/manifest.tsv) holds **62** derived-file rows (omitting itself and `sha256_manifest.json`) plus **5** upstream archive entries. Both manifests are checked automatically by `python -I -O verify_conjecture_289.py` and `python -I -O verify_conjecture_289.py --self-test`.

- **`inputs/` (24 frozen files):** `locus.fa`, `panel.fa`, `config.json`, `blocks.tsv`, `codons.tsv`, `evidence.tsv`, `extra_archive_hit_89464032.tsv` (raw 150-bp pair for the sole full-archive extra `20-bp <= 2mm` hit), `err1473891_lhb_ex3_R1.fastq`, `err1473891_lhb_ex3_R2.fastq`, `spanning_R1.fastq`, `spanning_R2.fastq`, `spanning_reads.fa`, `control_loci_reads.tsv` (241 mate rows across 231 unique spots; full 150-bp control FASTQs are not bundled), `gadus_morhua_lhb_exons.fna`, `moray_orangiensis_CM051018_LHB_locus.fna`, `moray_marmorata_OMKM01059585.1.fna`, MAFFT v7.526 Moray cod alignments (`moray_lhb_ex2_mafft_linsi_dna.fna`, `moray_lhb_ex2_mafft_linsi_prot.faa`, `moray_lhb_ex3_mafft_linsi_dna.fna`), and multi-exon lanternfish *FSHB* alignments and IQ-TREE ML trees (`lanternfish_fshb_multiexon_codons.fna`, `lanternfish_fshb_multiexon_prot.faa`, `lanternfish_fshb_ml_dna_pos12_29tax.treefile`, `lanternfish_fshb_ml_prot_29tax.treefile`, `lanternfish_fshb_ml_prot_no_notolepis_28tax.treefile`).
- **`results/` (39 frozen files + `sha256_manifest.json`):** Full-archive `scan_pairs` audit (`full_archive_scan_pairs_audit.json`), Q20 predicate and local-placement audit (`decision1_audit_summary.json`, `sensitivity.tsv`), 3.74M-pair allele-swapped BWA-MEM + SAMtools + minimap2 benchmark, nested 31-spot reconciliation, and paired two-index synthetic spike-in (`bwa_mem_benchmark_summary.json`, `bwa_mem_union_audit.tsv`, `bwa_mem_junction_reconciliation.tsv`, `bwa_mem_synthetic_spikein.json`, `empirical_het_1bp_indel_balance.json`), exact closed seed-free 656 Mb `scan_endpoints` audit (`genome_wide_nearmatch_audit.json`, `genome_wide_per_read_min_offtarget.tsv`, `genome_wide_seedfree_clusters.tsv`), directional slippage controls and coupled synthetic spike-in (`controls_calibration.tsv`, `controls_calibration_summary.json`, `spikein_asymmetric_recruitment.json`), lampridiform, ribbonfish, and panel alignments (`lampridiform_lhb_comparison.json`, `trachipterus_lhb_exon_audit.tsv`, `mapping_candidates_panel.csv`, `replay_panel_distances.tsv`), comparative audits (`comparative_manifest.tsv`, `cox20_synteny.tsv`, `co_absence_summary.tsv`, `lhcgr_receptor_hits.tsv`, `ipnops_lhcgr1_remnant.tsv`, `borderline_lhb_slot_hit_GCA_048564825.tsv`, `moray_cod_gap_enumeration.tsv`, `lanternfish_fshb_copies.tsv`, `lanternfish_fshb_au_tests.tsv`, `lanternfish_fshb_single_copy_au_tests.tsv`, `lanternfish_fshb_iqtree_runs_metadata.tsv`, `lanternfish_fshb_candidate_trees.nwk`, `coelacanth_fshb_remnant.tsv`, `lanternfish_rna_reconciliation.tsv`), Tier 2 Lixiviant workflow summaries (`adjudicate_anchored_reads.csv`, `paralog_support_bounds.json`, `exon3_pairwise_compare.json`, `fastq_qc_summary.json`, `fshb_paralog_phylo_summary.tsv`), and verified citations (`citations_verified.json`, `manifest.tsv`).

## 5. Reproducing Upstream Primary-Data Runs From Scratch

To regenerate the upstream giant oarfish extractions and 3.74M-pair whole-genome-indexed alignments from the 19.7 GB SRA archive (requires ~110 GB temporary disk space):

```bash
# 1. Download public SRA archive and verify published MD5
curl -fL -o ERR1473891 https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR1473891/ERR1473891
md5sum ERR1473891
# Expected: e17bb2ec9731be354ca7aa9ef122c42a

# 2. Losslessly unpack paired 150-bp FASTQ mates with NCBI sra-tools 3.4.1
fasterq-dump --split-files --include-technical ERR1473891 -O fastq_out/
# Yields 91,928,279 pairs (183,856,558 reads, 0 orphans)

# 3. Run literal 15/20/25 bp flank baseline on full mates or frozen Exon 3 slice
python baselines/run_literal_flank_baseline.py --r1 fastq_out/ERR1473891_1.fastq --r2 fastq_out/ERR1473891_2.fastq

# 4. Allele-swapped BWA-MEM 0.7.19-r1273 + SAMtools 1.24 on the 3,741,720-pair (4.07%) 16-mer [0, 2600) superset
# Build separate 105,196-scaffold indexes ref_D.fna (656,003,707 bp) and ref_I.fna (656,003,708 bp, +A before OMLC01070958.1:413)
bwa mem -t 8 -K 100000000 -I 308.05,68.72,605,17 -R '@RG\tID:ERR1473891\tSM:fish_47\tLB:ERR1473891\tPL:ILLUMINA' ref_D.fna superset_R1.fq superset_R2.fq \
  | samtools collate -u -O - - | samtools fixmate -m -u - - | samtools sort -u - | samtools markdup -s - bwa_D.markdup.bam
# Repeat against ref_I.fna and cross-check with minimap2 2.31-r1302 -ax sr
```

Full-archive paired scanning (`scan_pairs.cpp`, C++17 MSVC `/O2`, verified `DONE pairs=91928279` across 6 contiguous partitions; 0 intact matches under the four declared flank rules) and exact closed seed-free bit-parallel Myers scanning (`scan_endpoints.cpp` across 22 reads x 105,196 scaffolds at uniform cutoff 57, exact global off-target minimum 53 edits, 0 same-scaffold alternatives through 57 edits, weak 64-edit similarity outside [150, 900)) are archived in `results/full_archive_scan_pairs_audit.json`, `results/genome_wide_nearmatch_audit.json` (whose top-level 56 belongs to the earlier narrower `D_cost + 47` scan), `results/genome_wide_per_read_min_offtarget.tsv`, and `results/genome_wide_seedfree_clusters.tsv`.

## 6. Upstream Tools, Versions, and Licenses

- **BWA-MEM 0.7.19-r1273:** [https://github.com/lh3/bwa](https://github.com/lh3/bwa) (GPL-3.0; [Li, 2013](https://doi.org/10.48550/arXiv.1303.3997)).
- **SAMtools / htslib 1.24:** [https://www.htslib.org/](https://www.htslib.org/) (MIT/Expat).
- **minimap2 2.31-r1302:** [https://github.com/lh3/minimap2](https://github.com/lh3/minimap2) (MIT; [Li, 2018](https://doi.org/10.1093/bioinformatics/bty191)).
- **NCBI BLAST+ (`tblastn`) 2.17.0+:** [https://blast.ncbi.nlm.nih.gov/](https://blast.ncbi.nlm.nih.gov/) (Public Domain; [Camacho et al., 2009](https://doi.org/10.1186/1471-2105-10-421)).
- **MAFFT 7.526:** [https://mafft.cbrc.jp/alignment/software/](https://mafft.cbrc.jp/alignment/software/) (BSD).
- **IQ-TREE 2.4.0:** [https://iqtree.github.io/](https://iqtree.github.io/) (GPL-2.0).
- **NCBI `sra-tools` (`fasterq-dump`) 3.4.1:** [https://github.com/ncbi/sra-tools](https://github.com/ncbi/sra-tools) (Public Domain).
- **Python 3.10+ standard library:** [https://www.python.org/](https://www.python.org/) (PSF License).
- **Original audit scripts and documentation in this folder:** [MIT License](../LICENSE).

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/giant-oarfish-lhb/
- **Conjecture Catalog Entry:** https://conjectures.claude.com/genome-gazing/289
- **Lixiviant Workflows (Tier 2 Model-Conditional Bounds):**
  - `sequence.adjudicate-locus.v1`: https://lixiviant.ai/docs/modules/sequence/adjudicate-locus/
  - `sequence.paralog-molecule-support.v1`: https://lixiviant.ai/docs/modules/sequence/paralog-molecule-support/
  - `sequence.certified-compare.v1`: https://lixiviant.ai/docs/modules/sequence/certified-compare/
  - `sequence.fastq-qc.v2`: https://lixiviant.ai/docs/modules/sequence/fastq-qc/
  - `phylo.sequence.audit`: https://lixiviant.ai/docs/modules/phylogenetics/sequence-audit/
- **Upstream Baseline Tools:** BWA-MEM 0.7.19-r1273 (https://github.com/lh3/bwa), SAMtools 1.24 (https://www.htslib.org/), minimap2 2.31-r1302 (https://github.com/lh3/minimap2), NCBI BLAST+ 2.17.0+ (https://blast.ncbi.nlm.nih.gov/), MAFFT 7.526 (https://mafft.cbrc.jp/alignment/software/), IQ-TREE 2.4.0 (https://iqtree.github.io/), NCBI sra-tools 3.4.1 (https://github.com/ncbi/sra-tools)
- **Primary Dataset & License:** Malmstrøm et al. (2016), `GCA_900302585.1` / `ERR1473891` (https://www.ebi.ac.uk/ena/browser/view/ERR1473891, DOI https://doi.org/10.1038/ng.3645, INSDC Public Domain https://www.insdc.org/submitting-standards/insdc-status-document/)
- **Prior Community Audit:** Kosakovsky Pond S. L., EvoMeter Audit #26 (2026-12-20, https://spond.github.io/CV.js/blog/2026-12-20-fish-lhb-coelacanth-fshb-loss-conjecture-289.html)
