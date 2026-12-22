# Lixiviant Audits of Claude Conjectures

Independent primary-data audits of Anthropic's [Claude Conjectures](https://conjectures.claude.com/genome-gazing) catalog, published one conjecture at a time alongside full narrative writeups at [lixiviant.ai/analyses/](https://lixiviant.ai/analyses/). Each audit separates independently verifiable primary-data conclusions (**Tier 1**) from model-conditional bounds (**Tier 2**), testing whether public sequencing, genomic, or proteomics data support a conjecture with bounds, admit a concrete conventional alternative, reverse under a fixed selection rule, or yield a direct counterexample verifiable locally in under 60 seconds.

> **Scope boundary:** Public-data verification is not wet-lab confirmation. Every audit separates what primary public data establish from what still requires targeted sequencing or bench biochemistry.

## Audit Leaderboard

Machine-readable ledger: [leaderboard.json](leaderboard.json)

| # | Conjecture | Verdict | Tier 1 Verifiable Core & Comparative Bounds | Standalone Check | Full Analysis |
| ---: | :--- | :--- | :--- | :--- | :--- |
| [#289](289-giant-oarfish-lhb/) | [Giant oarfish *LHB* frameshift & comparative *LHB*/*FSHB* loss](https://conjectures.claude.com/genome-gazing/289) | `DATA_SUPPORTS_WITH_BOUNDS` | Full `ERR1473891` scanned input (91.93M pairs; small site-spanning subset): 0 intact under the four declared flank rules, 21 primary and 31 shared clean `D` spots across both `D`/`I` references and both BWA-MEM & minimap2 (3.74M superset; `D`-only 33 clean `D`, `I` 31; 0 clean intact `I`), uniform-cutoff-57 closed 656 Mb min off-target edit distance 53 (0 hits <= 45, 0 same-scaffold <= 57), directional `AAA` to `AA` controls (0/80 slippage, 95% UB 4.51%); *R. russelii* Cys-6 C to R + independent +1 T; *T. ishikawae* Exon 2 `CGT` (Arg at Cys-2); exact 9-ref gap enumeration resolves Moray cod Exon 2 loss to Cys-2; same-assembly N-free co-absence in 4 lanternfish species & replicated *B. mollis* (21,121-bp and `GCA_048564825.1` 20,010-bp slots; *Ipnops* `candidate_remnant_no_intact_receptor`; basal *Parasudis* keeps `LHCGR2` Exon 11 ORF; 44/44 single-copy IQ-TREE raw pairwise p-AU < 0.001, max 0.000710, joint-16 max 0.00146, `H2` 0.109 giving provisional lanternfish *FSHB* support) | [`verify_conjecture_289.py`](289-giant-oarfish-lhb/verify_conjecture_289.py) | [lixiviant.ai/analyses/giant-oarfish-lhb/](https://lixiviant.ai/analyses/giant-oarfish-lhb/) |
| [#25](25-human-linc03112-peptide/) | [Human *LINC03112* 42-aa conserved micropeptide](https://conjectures.claude.com/genome-gazing/25) | `DATA_SUPPORTS_WITH_BOUNDS` | 38 fish genomes (80 candidate intervals; 69 intact 42-aa ORFs, DHRSX-blinded synteny): 34/34 disrupted focal Ohnolog B loci (18 Gadiformes + 1 *Stylephorus* + 15 Elopomorpha; 13/34 400-kb windows with N-gaps), 18/18 N-free 78-nt *Stylephorus* + Gadiformes loci share an exon-3 `AGA` to `TGA` nonsense triplet aligning to zebrafish *dhrsx* residue 38 (E38) vs. *Zeus faber* `AGA` (4/5 longer exons, 5/6 wider panel, 191/324 = 59.0%), and 37/38 genomes retain assembled *dhrsx* homologs elsewhere (34 linked = 29 intact A ORFs + 1 disrupted Pacific cod A interval + 3 ORF-less A + 1 pre-3R; 2 split incl. *M. productus* uncertain linkage; 1 unlinked); bounded endpoint neutral comparisons (<= 41 sense residues, codons 2–42): 8 both-TGA Gadiformes pairs 1 aa diff vs. 57.01 expected (all 9 flank-matched 1 vs. 59.95, 2 N-free 0 vs. 19.44), 6 flank-matched Elopomorpha pairs 2 vs. 22.91 (2 multi-marker B 0 vs. 8.17, 3 N-free 0 vs. 14.35, unmatched 7th pair 1 vs. 34.40 at p_S); Leung et al. cortex Iso-Seq `PB.27739.1` (2,033 nt, 6 CCS, 0/18 fusions, 73/126 = 57.94% ORF GC, 97/106 = 91.51% upstream GC) links 42-aa ORF and competing -106 ATG ovORF (nt 455 `ATG` to `TTG` creates ovORF His36Leu while `UUG` initiation is possible), with CPAT (29,998/32,802 = 91.5%) separated from deposited SQANTI2/GMST (59,592/65,473 = 91.02%, start-less 158-aa CDS 3–479); exact recount3 `gtexv2` Brain 16,786/16,894 (99.36%), Target ALS 8,882/8,924 (99.53%), 0 direct *DHRSX*, sole pan-SRA long-range hit (`SRR7094746`) to nested *ZBED1*; 3.001B-read 100%-coverage Ribo-seq replay (1,070 rat hits across 5 cohorts, shared BioSample `SAMN15014698`, whole-c35 counts 99/23/14 [hi-per Adult Somata 2/71]/15/69; Batch B excl. whole c35 94/112 = 83.93% UMI, 89/94 = 94.68% hi-per UMI, excl. c35+36 82/98 & 77/81 UMI, 3/1,070 c20–26 P-sites vs. 131/1,070 overlaps, 20/20 official `.sra` c7–19 spots; Mouse T2T `ERP111066` 150/220 codons 1–42 vs. partial `SRP429843` 11/22; Macaque L=29 [23, 9, 49] to [23, 9, 28] excl. pos 113; Human H9 Clontech smRNA exact P-sites 13 vs. 3 at -106 [all 3 DMSO in Rep 3] and 1 vs. 0 at 0, DMSO matched-control joint-rephasing LR invariance across all 4 offset rules with log score +14.77 all 25 / Reps 1–2 +8.51/+9.91 vs. Rep 3 -3.65); exact KD19 DP union bound <= 0.002420 (tail <= 8.71e-10) and run-transition bound <= 0.001601 (tail <= 1.654e-12); `MSV000080000`/`PXD004651` documents mouse-lung proteomics alongside lipidomics, mouse N-term is `MQSLVSPVTK` (I5V, -14.0157 Da), and human `Ac-M(ox)QSLISPVTK` collides at 0.0000 Da (`C50H88N12O17S1`) with *ACTB* `EITALAPSTMK` | [`verify_conjecture_25.py`](25-human-linc03112-peptide/verify_conjecture_25.py) | [lixiviant.ai/analyses/human-linc03112-peptide/](https://lixiviant.ai/analyses/human-linc03112-peptide/) |

## Five-Verdict Taxonomy

Every audit locks one verdict from the five outcomes below after adversarial review and a mandatory defense-counsel check:

| Verdict | Meaning | Minimum Public Standard |
| :--- | :--- | :--- |
| `COUNTEREXAMPLE_FOUND` | Primary public data contain a concrete, locus-verified sequence, read set, or peptide contradicting a strict absence or exclusivity claim. | Survives defense-counsel review and reproduces directly from frozen primary slices in under 60 seconds. |
| `ALTERNATIVE_EXPLAINS_DATA` | Under the declared model and primary data, a concrete conventional explanation (paralog, oxidized residue, overlapping frame, or dropout) accounts for the observations with zero exotic contribution required. | Explicit conventional assignment exported in sanitized CSV/JSON and verified standalone; open biological questions stated explicitly. |
| `REVERSES_UNDER_FILTER` | Headline counts, ratios, or direction reverse under a fixed selection rule, symmetric denominator, or independent control stratum. | Exact side-by-side table comparing original vs. fixed-rule counts, showing which strata survive and which reverse. |
| `DATA_SUPPORTS_WITH_BOUNDS` | Primary public data support the core sequence or signal claim with explicit quantitative and scope bounds. | Independently verifiable Tier 1 primary-data checks, matched controls, clearly separated Tier 2 model-conditional bounds, and explicit remaining experimental gaps. |
| `INSUFFICIENT_OR_MISSING_DATA` | Listed accessions lack raw reads, scan IDs, matched genotypes, or detection sensitivity required to decide the claim. | Exact accession and coverage audit, quantitative detection sensitivity bound, and the lowest-cost resolving observation or assay. |

## Reproduce Any Audit Locally (Under 60 Seconds, No Account Required)

Each audited conjecture lives in its own numbered folder (`<NNN>-<slug>/`) with a fixed layout containing final cleaned outputs and standalone verifiers only:

```text
<NNN>-<slug>/
├── README.md                   # Complete analysis mirroring lixiviant.ai/analyses/<slug>/ with inline figures
├── DATA_PROVENANCE.md          # Accessions, SHA-256 digests, dataset licenses, tool versions, workflow doc links
├── verify_conjecture_<NNN>.py  # Standalone <60 s Python script (python -I -O safe, --self-test)
├── baselines/                  # Current-version standard bioinformatics baseline scripts
├── inputs/                     # Sanitized, LF-normalized, rights-cleared locus slices and compact tables
├── results/                    # LF-normalized summary tables, assignments, bounds, verified citations
└── figures/                    # Analysis figures rendered inline in README.md
```

To verify a published audit without a Lixiviant account or external dependencies:

```bash
cd <NNN>-<slug>
python -I -O verify_conjecture_<NNN>.py
python -I -O verify_conjecture_<NNN>.py --self-test
```

Raw sequencing archives (`*.fastq.gz`, `*.bam`, `*.mzML`, full genome FASTAs) are never committed to this repository; `DATA_PROVENANCE.md` in each folder gives exact public accessions and checksums for reproducing upstream extraction from scratch.

## How Each Audit Separates Evidence

1. **Verbatim scope lock:** Each audit archives the original conjecture claim and respects limitations Anthropic already disclosed (single-specimen assembly scope, non-pituitary RNA-seq, untested physiology).
2. **Tier 1 primary-data verification upfront:** Standard open-source pipelines (BWA-MEM, SAMtools, minimap2, BLAST+, MAFFT, IQ-TREE, seed-free exact edit scanners) and exact denominator tables establish independently verifiable primary-data results, tagging every check block explicitly as `locally_recomputed` (from frozen slices), `derived_from_exported_records` (from frozen summary exports without rerunning external binaries), or `upstream_full_archive_or_external_tool` (full raw archives or external binaries audited downstream).
3. **Mandatory defense-counsel review:** Following the empirical finding from [rpinho/claude-conjectures](https://github.com/rpinho/claude-conjectures) that one-sided automated critiques over-falsify (0 of 4 initial falsification calls survived defense review), every critique faces an explicit defense check before locking a verdict.
4. **Tier 2 model-conditional bounds separated clearly:** Conclusions depending on declared scoring models, phylogenetic assumptions, or Lixiviant's [public bioinformatics workflows](https://lixiviant.ai/docs/modules/) are placed in dedicated later sections with explicit conditional phrasing.

## Community Prior Art

We cross-check active open-science audits of Claude Conjectures before publishing each study, including [rpinho/claude-conjectures](https://github.com/rpinho/claude-conjectures), Sergei Pond's [EvoMeter](https://spond.github.io/CV.js/blog/2026-12-18-claude-conjectures-scorecard.html), [jedhubbsBCH/claude-conjectures-audit](https://github.com/jedhubbsBCH/claude-conjectures-audit), and targeted single-conjecture replications. See [PRIOR_ART.md](PRIOR_ART.md) for full credits, cross-check status, and exact methodological differences.

## License and Corrections

Original scripts and documentation in this repository are released under the [MIT License](LICENSE). Third-party dataset rights and primary citations are recorded separately in each conjecture folder's `DATA_PROVENANCE.md`.

To suggest a correction, report a missed accession, or challenge an assumption, open an issue with the conjecture number and public accession or email [contact@lixiviant.ai](mailto:contact@lixiviant.ai).

[Lixiviant Analyses](https://lixiviant.ai/analyses/) · [Workflow Documentation](https://lixiviant.ai/docs/) · [Prior Art](PRIOR_ART.md)
