# Human pangenome graphs as a store/compressor for a lab's raw short reads (state as of 29 November 2026)

*Method note for the report writer: in this session full-page fetching was blocked (hosts `www.humanpangenome.org` and `pmc.ncbi.nlm.nih.gov` are outside the session's allowed network domains), so every finding below comes from search-result summaries of the cited pages, not from reading the full text. Items tagged **[verify]** are numbers that the search tool paraphrased from a table or that I recall from an abstract without re-reading it; they should be checked against the source before being printed as exact figures. Items without the tag were quoted by the search tool as text from the source.*

---

## 1. Status of human pangenome references in late 2026, and what a pangenome graph actually stores

### Takeaway
A human pangenome graph is a compressed, indexed collection of a few hundred haplotype-resolved *reference assemblies* (HPRC Release 2: about 460 haplotypes from 232 individuals; draft Release 1: 94 haplotypes) — it is a better *reference*, not a container for a laboratory's sequencing reads. As of November 2026 the HPRC Release 2 graphs exist as a pre-publication data release plus a July 2026 preprint, Release 3 (>700 haplotypes) was scheduled for summer 2026 but I found no confirmation that it shipped, and several population pangenomes (Chinese, Arab, Japanese/Saudi, Icelandic) exist alongside it.

### Cited Findings
**HPRC**
- Release 1 (May 2023, "first draft"): 47 phased, diploid genome assemblies (94 haplotypes) from 1000 Genomes samples — [HPRC Release Timeline](https://humanpangenome.org/release-timeline/); paper: Liao et al., "A draft human pangenome reference", Nature 2023 — [Nature](https://www.nature.com/articles/s41586-023-05896-x).
- Liao et al. 2023 abstract figures **[verify — recalled from the abstract, not re-read in this session]**: the draft adds 119 Mbp of euchromatic polymorphic sequence and 1,115 gene duplications relative to GRCh38; analysing short reads with the draft pangenome reduced small-variant discovery errors by 34% and increased structural variants detected per haplotype by 104% versus GRCh38-based workflows — [Nature](https://www.nature.com/articles/s41586-023-05896-x).
- Release 2 was announced on 12 May 2025 as a *pre-publication* release; graph-based alignments were described as coming later; data are on AWS S3, INSDC archives and AnVIL — [HPRC Data Release 2](https://www.humanpangenome.org/hprc-data-release-2).
- Release 2 "incorporates genomes from a total of 232 individuals"; integration of data types reduced misassemblies approximately threefold — [IGSR HPRC2 collection](https://www.internationalgenome.org/data-portal/data-collections/hprc2).
- The HPRC timeline describes Release 2 (spring 2025) as an "intermediate release" of more than 200 samples (over 400 haplotypes) — [HPRC Release Timeline](https://humanpangenome.org/release-timeline/).
- HPRC2 preprint (bioRxiv, posted July 2026, DOI 10.64898/2026.07.21.739710; **preprint, not peer-reviewed as far as I could find**): "approximately fivefold expansion in genome number over HPRC Release 1"; 460 haplotypes; covers over 99% of common variants observed in the All of Us Research Program v8 cohort; relative to HPRC1 halves the number of structurally unreliable regions and base errors per haplotype; 12% of the human genome is segmentally duplicated in HPRC2; adds 6.47 million non-reference common CpGs — [Sciety record](https://sciety.org/articles/activity/10.64898/2026.07.21.739710); [PMC copy](https://pmc.ncbi.nlm.nih.gov/articles/PMC13419748/).
- Haplotype counts differ slightly between sources: 460 (preprint), 464 in the Minigraph-Cactus graph, 462 in the phased VCF derived from it; a "release 2.1" graph with 464 haplotypes is referenced — [JBrowse HPRC tutorial](https://jbrowse.org/jb2/docs/tutorials/pangenome_hprc/); [JBrowse demo README](https://jbrowse.org/demos/hprc/README.txt).
- Release 2 graph builds: Minigraph-Cactus graphs are published for both GRCh38 and CHM13 as reference backbone, in GFA and GBZ form, including full (unclipped) variants — [hpp_pangenome_resources hprc-v2.0-mc.md](https://github.com/human-pangenomics/hpp_pangenome_resources/blob/main/hprc-v2.0-mc.md). A separate PGGB-ecosystem repository holds "pangenome alignment, implicit/explicit graph, and variants for human pangenome project release 2" — [pangenome/HPRCv2](https://github.com/pangenome/HPRCv2).
- Sizes of the v2.1 Minigraph-Cactus graph files: base-level GFA about 63 GB, SV-resolution (minigraph-stage) GFA 842 MB, GBZ about 5.4 GB — [JBrowse HPRC tutorial](https://www.jbrowse.org/jb2/docs/tutorials/pangenome_hprc/).
- Release 3 is listed as *planned* for summer 2026: "a stable release comprising more than 350 assemblies (>700 haplotypes)", near telomere-to-telomere, with samples from new recruitment (e.g. Mount Sinai Health System) and international partners — [HPRC Release Timeline](https://humanpangenome.org/release-timeline/). The 350-individual / 700-haplotype goal dates from the 2022 HPP perspective — [Nature 2022](https://www.nature.com/articles/s41586-022-04601-8).

**Other pangenomes and complete genomes**
- Chinese Pangenome Consortium Phase I (Gao et al., Nature 2023): 116 haplotype-phased de novo assemblies from 58 core samples representing 36 minority Chinese ethnic groups; stated aim is to de novo sequence at least 500 individuals — [Nature](https://www.nature.com/articles/s41586-023-06173-7).
- Draft Arab Pangenome Reference: healthy Arab individuals from eight locations (UAE, Saudi Arabia, Oman, Jordan, Egypt, Morocco, Syria, Yemen) — [bioRxiv preprint 2024](https://www.biorxiv.org/content/10.1101/2024.07.09.602638.full.pdf). An Emirati T2T-level pangenome preprint reports median continuity 150 Mb and median QV 59 — [Research Square preprint](https://www.researchsquare.com/article/rs-7649659/latest.pdf).
- JaSaPaGe (Japanese + Saudi pangenome graph): built from phased diploid assemblies of 9 Saudi and 10 Japanese individuals; reported to outperform GRCh38 and T2T-CHM13 in variant calling — search result pointed to one of [PMC12343856](https://pmc.ncbi.nlm.nih.gov/articles/PMC12343856) / [PMC12458380](https://pmc.ncbi.nlm.nih.gov/articles/PMC12458380) **[verify which record]**.
- Icelandic pangenome reference (Nature 2026, DOI 10.1038/s41586-026-10924-7): 698 Icelandic haplotypes added to the HPRC graph, 788 haplotypes in total, more than 50 million variants; short-read WGS of a further 57,630 Icelanders was mapped to it, and more than 6% of the new variants had been missed by linear-reference mapping — [Nature](https://www.nature.com/articles/s41586-026-10924-7); [GenomeWeb coverage](https://www.genomeweb.com/genetic-research/icelandic-pangenome-reveals-hidden-variants-tied-disease-risk).
- T2T-CHM13 "adds nearly 200 million base pairs (Mbp) of sequence, corrects thousands of structural errors relative to GRCh38" (Aganezov et al., Science 2022) — [bioRxiv version](https://www.biorxiv.org/content/10.1101/2021.07.12.452063v1.full).
- HG002 "Q100" project: complete diploid T2T genome of HG002; a derived benchmark achieves near-perfect accuracy across 99.4% of the complete diploid genome — same pair of PMC records as above **[verify which record]**: [PMC12458380](https://pmc.ncbi.nlm.nih.gov/articles/PMC12458380) / [PMC12343856](https://pmc.ncbi.nlm.nih.gov/articles/PMC12343856).

**What the graph stores**
- GBZ is "a compressed format storing a graph as traversed by sample haplotypes" — [vg wiki, File Types](https://github.com/vgteam/vg/wiki/File-Types).
- GBZ is "a space-efficient binary format for a subset of GFA1 with many paths", built on Giraffe/GBWT data structures, proposed for "pangenome graphs representing aligned sequences" (Sirén & Paten, Bioinformatics 2022) — [Bioinformatics](https://academic.oup.com/bioinformatics/article/38/22/5012/6731924).

### Inferences
- A pangenome graph (GFA/GBZ) contains nodes of reference sequence plus one path per assembled haplotype of the *panel* genomes. Nothing in any HPRC release format is designed to hold a patient's read set, read names or base qualities. "Storing data in the pangenome" in the sense the lab lead heard therefore means, at most, storing *alignments of reads to* the graph (GAM/GAF/GAF-base, see section 3) — which is a different and much less mature thing.
- The reference itself is a moving target: 94 haplotypes (2023) → about 460 (2025/2026) → planned >700; two parallel builders (Minigraph-Cactus, PGGB); two linear backbones (GRCh38, CHM13); minor releases (v2.0, v2.1).

### Gaps
- Could not confirm whether HPRC Release 3 was actually released by November 2026 (the timeline page only gives the plan). `www.humanpangenome.org` must be allowed in the session's network settings to check.
- Could not confirm whether the HPRC2 paper has been accepted by a journal (only the July 2026 preprint was found).
- No information found on a Chinese Pangenome Consortium Phase II publication.
- Exact per-builder (PGGB) Release 2 graph statistics were not retrievable.

---

## 2. File formats, their standardisation status, tooling maturity, and clinical use (is GRCh38 still the clinical reference?)

### Takeaway
Pangenome formats are community/tool-author specifications (GFA on GitHub, rGFA/GAF by Heng Li, GBZ/GBWT by Jouni Sirén, GAM by the vg team); I found no evidence that any of them is a GA4GH-approved standard, whereas CRAM, VCF/BCF, htsget and refget are. Pangenome *mapping* of short reads is mature enough to ship in commercial pipelines (Illumina DRAGEN multigenome mapper, NVIDIA Parabricks Giraffe + pangenome-aware DeepVariant), but these pipelines emit ordinary linear-coordinate BAM/CRAM/VCF, and clinical genomics in 2026 still runs on GRCh38 (and in many labs GRCh37).

### Cited Findings
**Formats and who maintains them**
- GFA: the public GFA-spec repository holds GFA 1.0/1.1 (GFA1.md) and GFA 2.0 (GFA2.md); W-lines were suggested by Heng Li as a GFA 1 extension for haplotype information in pangenome graphs — [GFA-spec](https://github.com/pmelsted/GFA-spec).
- rGFA is a strict subset of GFA with tags that trace each segment to a linear reference, giving a stable coordinate system; GAF is a text format for sequence-to-graph alignments and a strict superset of PAF — [gfatools rGFA.md](https://github.com/lh3/gfatools/blob/master/doc/rGFA.md); introduced with minigraph (Li, Feng & Chu, Genome Biology 2020) — [Genome Biology](https://link.springer.com/doi/10.1186/s13059-020-02168-z).
- vg file roles: GAM is vg's main Protobuf format for aligned reads; GAF is a text format recommended for interchange; BAM is for alignments against a linear reference — [vg wiki, File Types](https://github.com/vgteam/vg/wiki/File-Types). vg documents its own GAF dialect — [vg doc/static/GAF.md](https://github.com/vgteam/vg/blob/master/doc/static/GAF.md).
- GBZ serialization is specified in the author's repository — [gbwtgraph SERIALIZATION.md](https://github.com/jltsiren/gbwtgraph/blob/master/SERIALIZATION.md).
- "Software tools for pangenome graphs use the text-based Graphical Fragment Assembly format as their data interchange format"; "the adoption of the gbz format within the pangenome graph community has remained limited, largely due to its sophisticated data structures, binary file format, and the consequential dependence on external libraries" (WABI 2025 paper on the `sqz` GFA path compressor) — [LIPIcs WABI 2025](https://drops.dagstuhl.de/storage/00lipics/lipics-vol344-wabi2025/LIPIcs.WABI.2025.14/LIPIcs.WABI.2025.14.pdf).
- GA4GH: the GA4GH standards registry lists CRAM, BCF, VCF, htsget and refget as "Approved" — [GA4GH registry](https://registry.ga4gh.org/v1/standards); the hts-specs repository holds the SAM/BAM/CRAM, VCF, htsget and refget specifications — [samtools/hts-specs](https://github.com/samtools/hts-specs). Three separate searches for a GA4GH-approved GFA, GAF or GBZ standard returned nothing.

**Tooling (research-grade to commercial)**
- vg Giraffe short-read mapper (Sirén et al., Science 2021; "Genotyping common, large structural variations in 5,202 genomes using pangenomes, the Giraffe mapper, and the vg toolkit") — [bioRxiv version](https://www.biorxiv.org/content/10.1101/2020.12.04.412486.full.pdf).
- Long-read Giraffe (preprint posted October 2025): for both short and long reads, Giraffe mapping to a pangenome with more than 450 HPRC haplotypes "is comparable in speed to linear mappers" — [PMC preprint copy](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12621775/).
- Personalized pangenome references (haplotype sampling), Sirén et al., Nature Methods 21(11), 2024, implemented in vg for Giraffe — [DOI 10.1038/s41592-024-02407-2](https://doi.org/10.1038/s41592-024-02407-2) **[verify DOI — recalled]**.
- Pangenome-aware DeepVariant: added in DeepVariant 1.9 and supported in NVIDIA Parabricks 4.6; a vendor summary of the paper says it reduced errors by up to 25.5% compared with linear-reference DeepVariant (secondary source) — [NVIDIA blog](https://developer.nvidia.com/blog/improve-variant-calling-accuracy-with-nvidia-parabricks/). Parabricks ships a `pangenome_germline` pipeline (GPU Giraffe → pangenome-aware DeepVariant) that writes a coordinate-sorted BAM — [Parabricks docs](https://docs.nvidia.com/clara/parabricks/tool-reference/tools/pangenome_germline.md); [Parabricks giraffe tool](https://docs.nvidia.com/clara/parabricks/v4.8.0/tool-reference/tools/giraffe).
- Graph construction/representation comparison (minigraph, Minigraph-Cactus, PGGB; GBZ reduces PGGB and Minigraph-Cactus pangenomes 3.5–5×) — [Genome Biology 2023](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-03098-2).
- Illumina DRAGEN: peer-reviewed description in Nature Biotechnology 2024 — [Nature Biotechnology](https://www.nature.com/articles/s41587-024-02382-1). First-generation multigenome mapper (v3.7) used a 16-sample pangenome; v4.3 expanded "from 32 to 128 population samples of 26 different ancestries" — [Illumina article](https://www.illumina.com/science/genomics-research/articles/second-gen-multigenome-mapping.html). DRAGEN 4.5.4 customer release notes (dated 31 March 2026 per the search summary **[verify]**) state the pangenome reference expanded to 144 globally diverse samples — [DRAGEN 4.5.4 release notes](https://www.illumina.com/content/dam/illumina-support/documents/downloads/software/dragen/release-notes/200080420_00_DRAGEN_4.5.4_Customer_Release_Notes.pdf).
- DRAGEN's pangenome reference is a hash table (`hash_table.cmp` etc.) built from a linear reference plus a population msVCF; Illumina states "the pangenome is the recommended reference for germline human analyses" — [DRAGEN v4.5 reference support](https://help.connected.illumina.com/dragen/dragen-v4.5/product-guides/dragen-v4.5/dragen-reference-support); [Prepare a Reference Genome, v4.4](https://help.dragen.illumina.com/dragen-v4.4/product-guide/dragen-v4.4/dragen-reference-support/prepare-a-reference-genome).
- In DRAGEN, "reads are aligned to the pangenome and reported in the target reference genome coordinates" (GRCh38) — [medRxiv preprint 2026 on DRAGEN mosaic calling](https://www.medrxiv.org/content/10.64898/2026.02.03.26345450v1.full.pdf).
- An Illumina DRAGEN v4.4 webinar slide (2025) labels the multigenome mapper / pangenome reference "For Research Use Only. Not for use in diagnostic procedures." — [DRAGEN v4.4 webinar deck](https://www.illumina.com/content/dam/illumina-marketing/emailers/2025/DRAGEN_v4.4_Webinar_Presentation.pdf).

**Clinical adoption / GRCh38 dominance**
- 2026 review (European Journal of Human Genetics): "Many bioinformatic pipelines, analysis platforms and tools still do not support T2T-CHM13 and instead rely on GRCh37/38"; successful implementation of pangenome-based approaches "will therefore depend on upskilling and training within the genomics community" — [EJHG 2026](https://www.nature.com/articles/s41431-026-02125-7).
- 2026 GeroScience paper: routine pangenome implementation "currently faces substantial practical barriers. These include the need for upgraded computational infrastructure, bioinformatic standardization, and rigorous regulatory validation prior to clinical adoption" — [GeroScience 2026](https://link.springer.com/article/10.1007/s11357-026-02436-z).
- 2026 Genome Medicine study (cardiomyopathy gene panels): "the impact of routine pangenome adoption in the clinical context has not been assessed to date" — [Genome Medicine 2026](https://link.springer.com/article/10.1186/s13073-026-01749-0).
- GREGoR consortium review: many clinical laboratories still use GRCh37 more than a decade after GRCh38, because of the lag in infrastructure (allele frequencies, in silico scores, tools, clinical databases) — [arXiv 2412.14338](https://arxiv.org/pdf/2412.14338).
- Nature Biotechnology editorial (2022): most clinical genetics laboratories are unprepared; "every time a sequencing pipeline is changed, it needs recertification by regulatory authority" — [Nat Biotechnol 2022](https://www.nature.com/articles/s41587-022-01484-y).
- NHGRI Human Genome Reference Program planning report (meeting of October 2022): "the vast majority still use GRCh38"; proposed moving away from GRCh38 as a bridge after 2024 (a planning target, not an accomplished fact) — [NHGRI report](https://www.genome.gov/sites/default/files/media/files/2023-02/HGRP-Planning-Meeting%20Report-Jan-03-23.pdf).
- 2026 consensus paper "Harmonizing standards and resources for the medical genome": recommends benchmarking against complete diploid genomes such as HG002 and implementing pangenome reference graphs, and stresses that clinical adoption "requires coordinated updates to key databases and standardized methods to translate findings between reference systems during the transition" — [PMC13506173](https://pmc.ncbi.nlm.nih.gov/articles/PMC13506173/).

### Inferences
- The two pangenome approaches that have reached commercial, supported pipelines (DRAGEN multigenome mapping; Giraffe + pangenome-aware DeepVariant in Parabricks) both use the pangenome *transiently* to improve mapping/calling and then project results onto a linear reference. The archival artefacts they leave are ordinary BAM/CRAM and VCF in GRCh38 (or CHM13) coordinates. Nothing in these products stores reads "in" a graph.
- Because no pangenome format is governed by a standards body with versioned, approved specifications (the way CRAM is under GA4GH), an archive keyed to GBZ/GAF/GAM would depend on the continued maintenance of specific research software (vg, gbwtgraph, gbz-base).
- For an MGI DNBSEQ-T7 lab the DRAGEN route is not directly relevant (Illumina product); the open route is vg Giraffe / Parabricks, which accepts any short-read FASTQ.

### Gaps
- I could not open the GA4GH registry in full; "no GA4GH pangenome format standard" is a negative search finding, not a statement quoted from GA4GH. The registry at registry.ga4gh.org should be checked directly before the report states it categorically.
- Current (late-2026) regulatory labelling of DRAGEN pangenome mapping (RUO vs IVD/"Dx" products) was not confirmed; the RUO label found is from a 2025 webinar deck.
- Not researched in this session (no sources collected): PanGenie, GraphAligner, ODGI and XG maturity; whether any accredited clinical laboratory has validated a Giraffe-based pipeline.

---

## 3. How reads aligned to a pangenome are stored today; sizes; is there any validated, production-grade, lossless way to archive short reads relative to a pangenome graph?

### Takeaway
No. As of November 2026 I found no validated, production-grade, losslessly round-tripping archive format for short reads relative to a pangenome graph. The closest thing — GAF-base (Bioinformatics, published 2 November 2026) — is explicitly described by its authors as *not* the pangenome equivalent of BAM/CRAM, is still under active development, and in the authors' own benchmark is *larger* than a linear-reference CRAM of the same reads. Base qualities, which are the largest part of a losslessly compressed Illumina-type read set, gain nothing from a pangenome: GAF-base encodes them with the same htslib rANS codec family that CRAM uses.

### Cited Findings
**What people do with graph alignments in practice**
- vg Giraffe's default output is GAM ("a binary format corresponding to the internal representation of the alignments"); GAF is "a text-based format supported by other pangenomics tools"; "a compressed GAF file is usually smaller than the corresponding GAM file"; SAM/BAM/CRAM output (surjection to a linear reference path) is supported, with a note that as of vg 1.49.0 there were inconsistent reports of poor performance when writing SAM/BAM/CRAM unless a second graph is supplied with `-x` — [vg wiki, Giraffe best practices](https://github.com/vgteam/vg/wiki/Giraffe-best-practices); [vg wiki, Mapping short reads with Giraffe](https://github.com/vgteam/vg/wiki/Mapping-short-reads-with-Giraffe).
- The commercial GPU implementation (Parabricks) runs Giraffe and writes a coordinate-sorted BAM, i.e. a linear-coordinate file — [Parabricks giraffe](https://docs.nvidia.com/clara/parabricks/v4.8.0/tool-reference/tools/giraffe).
- DRAGEN reports pangenome-mapped reads in target (GRCh38) coordinates — [medRxiv 2026](https://www.medrxiv.org/content/10.64898/2026.02.03.26345450v1.full.pdf).

**GAF vs GAM size**
- Novak et al., "Efficient indexing and querying of annotations in a pangenome graph" (bioRxiv, October 2024; preprint): compared with binary GAM, GAF files are "twice as fast to sort and half as large on disk"; test data were 30X Illumina short reads from HG002; the GAM was converted with `vg convert`, then sorted with `vg gamsort` in GAF mode and bgzip-compressed; sorting the GAM took 11h47; tabix indexing of the sorted GAF took 18.6 min — [bioRxiv](https://www.biorxiv.org/content/10.1101/2024.10.12.618009v1); [PubMed record](https://pubmed.ncbi.nlm.nih.gov/39464141). One search summary gave the sizes as 52 GiB (bgzipped GAF) versus 108 GiB **[verify — a second search could not re-find these two numbers; they are consistent with the "half as large as GAM" statement]**.
- The same paper notes that GAF "could also be used to store paths representing annotations in a pangenome graph, but there are no tools to index and query them efficiently" (the gap it addresses) — [PMC11507721](https://pmc.ncbi.nlm.nih.gov/articles/PMC11507721/).

**GAF-base (the most advanced graph-relative alignment store found)**
- "GBZ-base and GAF-base: indexed pangenome file formats": bioRxiv preprint 11 July 2026 (DOI 10.64898/2026.07.10.737775); published in Bioinformatics 42(11):btag796 on 2 November 2026 (DOI 10.1093/bioinformatics/btag796) — [PubMed](https://pubmed.ncbi.nlm.nih.gov/42929766/); [Bioinformatics](https://academic.oup.com/bioinformatics/article/42/11/btag796/9001992); [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.07.10.737775v1).
- GAF-base is "an SQLite-backed binary format largely equivalent to GAF"; it "lets us extract all alignments to the subgraph, and is smaller than any other file format for sequence-to-graph alignments" — [Bioinformatics](https://academic.oup.com/bioinformatics/article/42/11/btag796/9001992).
- Size results: "GAF-base was between 16% and 30% smaller than sorted and compressed GAF"; against linear formats, "In all cases, the size of GAF-base was between BAM and CRAM and closer to CRAM" — [PMC13759212](https://pmc.ncbi.nlm.nih.gov/articles/PMC13759212).
- Table 2 of that paper, Illumina dataset, as paraphrased by the search tool **[verify exact values]**: GAM ≈ 113 GiB; uncompressed GAF ≈ 321 GiB; gzipped GAF ≈ 43 GiB; sorted gzipped GAF ≈ 36 GiB; GAF-base ≈ 27 GiB; BAM ≈ 64 GiB; CRAM ≈ 18 GiB. Datasets in the table are Element, Illumina, HiFi and ONT — [PMC13759212](https://pmc.ncbi.nlm.nih.gov/articles/PMC13759212).
- Authors' own caveat: "While GAF-base files are smaller than other sequence-to-graph alignment formats, the GAF-base should not be understood as the pangenome equivalent of BAM or CRAM." — [Bioinformatics](https://academic.oup.com/bioinformatics/article/42/11/btag796/9001992).
- Dependence on the graph: "A reference-based GAF-base must be always used with a reference graph (a GBZ graph or a GBZ-base)"; a reference-free variant that stores node sequences in the database can also be built — [Bioinformatics](https://academic.oup.com/bioinformatics/article/42/11/btag796/9001992); [docs.rs gbz-base](https://docs.rs/gbz-base).
- Qualities and names inside GAF-base: quality strings are "encoded with the ANS implementation from HTSlib (Bonfield 2022). Currently rANS 4x16 with an order-1 model and run-length encoding"; query/pair names are "compressed with Zstandard"; quality strings can be dropped at build time with `--no-quality` — [PMC13759212](https://pmc.ncbi.nlm.nih.gov/articles/PMC13759212); [jltsiren/gbz-base README](https://github.com/jltsiren/gbz-base).
- Maturity: the repository README says the GBZ-base file format has stabilized while GAF-base "is still under active development"; another README passage quoted by the search tool says the file formats "are under development and can change without warning"; conversion back is via `db2gaf` / `gaf-base decompress` — [jltsiren/gbz-base](https://github.com/jltsiren/gbz-base).

**Research on pangenome-/graph-reference read compression (2023–2026)**
- Four differently worded searches for a 2023–2026 paper or preprint that losslessly compresses sequencing reads (FASTQ) against a variation graph or pangenome, with a reported ratio versus a linear reference, returned no such work. What the searches returned instead compresses *graphs/assemblies*, not reads: `sqz` (grammar-based GFA path compression, up to 5× better than bgzip on HPRC graphs) — [bioRxiv 2025](https://www.biorxiv.org/content/10.1101/2025.05.22.655470v1.full); GFAz (18–84× on large human pangenome GFAs) — [ACM](https://dl.acm.org/doi/10.1145/3797905.3807870); PanMAN (microbial pangenomes) — [PMC13657194](https://pmc.ncbi.nlm.nih.gov/articles/PMC13657194); tag-array pangenome indexing — [Algorithms Mol Biol 2026](https://link.springer.com/article/10.1186/s13015-026-00301-4).
- The state-of-the-art dedicated read compressors that surfaced are reference-free, e.g. PgRC2 (Bioinformatics 41(3), 2025), which builds a pseudogenome from the reads themselves rather than using any external reference or pangenome — [Bioinformatics](https://academic.oup.com/bioinformatics/article/41/3/btaf101/8051895).

**Do quality scores benefit from a (pan)genome reference?**
- htslib CRAM benchmark (NovaSeq-era data, 10 million alignments): quality values ≈ 50% of the compressed output, sequence ≈ 23%, read names ≈ 18% — [htslib CRAM benchmarks](https://www.htslib.org/benchmarks/CRAM.html).
- "Although reference compression is where the original work focussed, it is wrong to assume that this is the primary reason for CRAM's reduced file size"; column-wise separation of data types "is often the biggest factor in file reduction" — CRAM 3.1 paper (Bonfield, Bioinformatics 2022) — [PMC8896640](https://pmc.ncbi.nlm.nih.gov/articles/PMC8896640).
- CRAM 3.1 with Illumina data is 7–15% smaller than CRAM 3.0 and 50–70% smaller than the corresponding BAM — [PMC8896640](https://pmc.ncbi.nlm.nih.gov/articles/PMC8896640).
- A Broad Institute slide deck reports that about 40% of the Broad CRAM footprint consists of quality scores — [slide deck](https://docs.google.com/presentation/d/1EAG3Mz_Rwszn1xzvLFlFDtZJKeTfTcqo/htmlpresent).

### Inferences
- Quality strings and read names are independent of which reference the bases are encoded against; GAF-base literally reuses CRAM's quality codec. A pangenome can therefore only shrink the *sequence* stream, and only the part of it that encodes differences from the reference. With qualities at roughly 40–50% and names at up to roughly 18% of a lossless Illumina-type CRAM, the ceiling on any pangenome gain is small (see section 4 for a rough bound).
- In the only head-to-head table found, the graph-relative store (GAF-base, ≈ 27 GiB) is about 1.5× larger than the linear-reference CRAM (≈ 18 GiB) of the same Illumina reads **[based on the to-be-verified table values]**. So today the pangenome route is not even competitive on size with plain CRAM, let alone with specialised FASTQ compressors.
- GAM/GAF/GAF-base store *alignments*. None of the sources states that unaligned reads, original read order, or a byte-identical FASTQ can be recovered from them; the authors describe GAF-base as an indexed query format ("extract all alignments to the subgraph"), not as an archive. A lossless FASTQ round trip from a graph alignment is therefore unproven.
- "Surject to BAM/CRAM" (`vg surject`, or direct BAM output from Giraffe/Parabricks/DRAGEN) is the de facto way pangenome-mapped short reads are stored in 2026. That makes the stored object a normal linear CRAM, and all the usual CRAM-archive questions (covered by other researchers) apply unchanged.

### Gaps
- Whether GAF-base preserves unaligned reads and guarantees an exact GAF → GAF-base → GAF (or FASTQ) round trip was not stated in any accessible snippet; the repository source/tests would have to be read.
- Whether vg's GAF output always carries base qualities (`bq:Z`) was not confirmed from vg's own documentation (the tag is documented in the gbz-base crate).
- Exact Table 2 values of the GAF-base paper and the coverage of its Illumina dataset need checking in the full text; without the coverage the numbers cannot be scaled to the lab's ~58–60 GB `.fq.gz` files.
- No "graph-based CRAM" proposal in hts-specs was found; absence of evidence only (the hts-specs issue tracker was not searchable in this session).

---

## 4. Does a better reference (T2T-CHM13 or a pangenome) measurably improve reference-based compression of reads compared with GRCh38?

### Takeaway
There is evidence that better references make short reads fit slightly better (fewer mismatches, more properly paired reads), but I found no study that measured the resulting CRAM/archive size, and the plausible gain is at most a few percent of total size because sequence mismatches are a minor component of a lossless archive.

### Cited Findings
- SweGen re-analysis (1,000 Swedish genomes; "T2T-CHM13 improves read mapping and detection of clinically relevant genetic variation in the Swedish population", Genome Research 35(11):2377, 2025): mean mismatch rate 0.54% (IQR 0.48–0.58%) with T2T-CHM13 versus 0.65% (IQR 0.60–0.69%) with GRCh38 and 0.78% (IQR 0.73–0.82%) with GRCh37; properly paired reads 99.4% (IQR 99.4–99.5%) with T2T-CHM13 versus 98.2% with GRCh38 and 97.9% with GRCh37 — [Genome Research](https://genome.cshlp.org/content/35/11/2377).
- Aganezov et al. (Science 2022): T2T-CHM13 adds nearly 200 Mbp and corrects thousands of structural errors relative to GRCh38; more than 106 Mbp of the additional sequence requires reads longer than 300 bp to map uniquely — [bioRxiv version](https://www.biorxiv.org/content/10.1101/2021.07.12.452063v1.full).
- Pangenome mapping benefit is reported in terms of variant-calling accuracy, not file size: HPRC draft pangenome reduced small-variant errors by 34% **[verify, see section 1]** — [Nature 2023](https://www.nature.com/articles/s41586-023-05896-x); in Iceland more than 6% of newly catalogued variants had been missed by linear-reference mapping — [GenomeWeb](https://www.genomeweb.com/genetic-research/icelandic-pangenome-reveals-hidden-variants-tied-disease-risk).
- CRAM size is insensitive to read order because of reference-based sequence encoding, but the benchmark does not compare references — [htslib CRAM benchmarks](https://www.htslib.org/benchmarks/CRAM.html).
- A dedicated search for a same-sample CRAM size comparison between CHM13 and GRCh38 found none.

### Inferences
- Rough bound (my arithmetic, not a measured result): moving from GRCh38 to T2T-CHM13 lowers the mismatch rate by about 17% relative ((0.65 − 0.54)/0.65). Sequence is roughly a quarter of a lossless Illumina-type CRAM (htslib benchmark above), and only part of that quarter encodes mismatches (the rest is positions, flags, soft clips, unmapped reads). Even if the whole sequence stream scaled with the mismatch rate, the total file would shrink by about 0.17 × 0.23 ≈ 4%; the realistic figure is lower. A pangenome could reduce mismatches further (true variants become graph matches), but most residual mismatches in short reads are sequencing errors, which no reference removes.
- Consequently, the choice of reference is not a meaningful lever for the lab's storage problem; the codec for quality scores and read names is.

### Gaps
- No published measurement of CRAM (or any reference-based archive) size versus reference choice (GRCh37/GRCh38/CHM13/pangenome) was found; the 4% figure above is an upper-bound estimate and should be presented as such.
- No mismatch-rate data specific to MGI/DNBSEQ-T7 reads on CHM13 or a pangenome were found.

---

## 5. Related but distinct: compression of collections of assemblies/genomes (AGC, ropebwt3, MiniPhy, GBZ and others)

### Takeaway
The spectacular compression numbers associated with pangenomes (hundreds of human haplotypes in a few gigabytes) come from compressing near-identical, error-free, quality-free *assembled genomes*. None of these tools takes a patient's read set, and their results do not transfer to FASTQ.

### Cited Findings
- AGC (Deorowicz, Danek & Li, Bioinformatics 39(3):btad097, 2023): designed for collections of assembled genomes with fast queries and updates; generic tools such as gzip reach only about 4-fold on such collections; tested on the HPRC set of 94 human haplotype assemblies plus GRCh38 and CHM13; for that set MBGC is "the only tool that can compete in terms of compression ratio", producing a 1.95 GB archive in longer time; choice of reference genome changes the ratio by less than 7% — [Bioinformatics](https://academic.oup.com/bioinformatics/article/39/3/btad097/7067744); [PMC9994791](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9994791/). A pre-built archive "HPRC-yr1.agc" (CHM13 + 94 haploid assemblies) is distributed — [Zenodo](https://zenodo.org/records/7694116).
- ropebwt3 (Li, "BWT construction and search at the terabase scale", Bioinformatics, 28 November 2024, DOI 10.1093/bioinformatics/btae717): indexed 320 assembled human genomes in 65 hours and 7.3 terabases of bacterial assemblies in 26 days with up to 170 GB peak memory — [arXiv 2409.00613](https://arxiv.org/abs/2409.00613v2); [PMC11646566](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11646566/). The README describes a 100-human-assembly index of about 10 GB — [lh3/ropebwt3](https://github.com/lh3/ropebwt3).
- MiniPhy / phylogenetic compression (Břinda et al., Nature Methods 22:692–697, April 2025, DOI 10.1038/s41592-025-02625-2): for *microbial* collections approaching millions of genomes, lossless phylogenetic compression improves compression ratios of assemblies, de Bruijn graphs and k-mer indexes by one to two orders of magnitude; it orders genomes by estimated phylogeny and then uses XZ — [bioRxiv version](https://www.biorxiv.org/content/10.1101/2023.04.15.536996.full.pdf); [MiniPhy repository](https://github.com/karel-brinda/miniphy).
- GBZ (Sirén & Paten, Bioinformatics 2022): compressed GFA-subset format with GBWT-encoded haplotype paths — [Bioinformatics](https://academic.oup.com/bioinformatics/article/38/22/5012/6731924). In an independent comparison GBZ reduced PGGB and Minigraph-Cactus pangenomes 3.5–5× — [Genome Biology 2023](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-03098-2). HPRC v2.1 Minigraph-Cactus graph: GBZ about 5.4 GB versus base-level GFA about 63 GB — [JBrowse HPRC tutorial](https://www.jbrowse.org/jb2/docs/tutorials/pangenome_hprc/).
- Newer graph/assembly compressors: GFAz (18–84× on large human pangenome GFAs) — [ACM](https://dl.acm.org/doi/10.1145/3797905.3807870); `sqz` — [WABI 2025](https://drops.dagstuhl.de/storage/00lipics/lipics-vol344-wabi2025/LIPIcs.WABI.2025.14/LIPIcs.WABI.2025.14.pdf); PanMAN (microbial; reports 5.3-fold relative to AGC on its datasets) — [PMC13657194](https://pmc.ncbi.nlm.nih.gov/articles/PMC13657194); Hecate (arXiv 2026; pairwise referential compression of two HPRC assemblies, authors note AGC is not optimised for that scenario) — [arXiv 2603.15390](https://arxiv.org/pdf/2603.15390).

### Inferences
- Why this does not carry over to reads: an assembly is one error-corrected sequence per haplotype with no qualities, and two human haplotypes differ at roughly 0.1% of positions, so the 461st haplotype costs almost nothing. A 30× read set is ~30 noisy, shuffled copies of one genome *plus* a quality value per base and a name per read; those two streams dominate lossless size and have no counterpart in an assembly.
- The one indirect link to a patient archive: if a lab ever stores a patient's *assembled* genome (long-read era), AGC/GBZ-style formats would be the natural container — but that is a different data product from the raw short reads the lab must keep losslessly.
- It is useful for the report to state this explicitly, because "pangenome graphs compress hundreds of genomes into a few GB" is the most likely origin of the belief that the pangenome solves raw-data storage.

### Gaps
- The exact AGC archive size for the HPRC set was not captured in a snippet (only the competitor's 1.95 GB figure); check the paper's abstract/Table before quoting an AGC number.
- The exact compressed size of the 661k bacterial collection under MiniPhy was not retrieved.

---

## 6. Stability and longevity risks of tying an archive to a graph reference — and the converse implication (keep raw reads reference-independent)

### Takeaway
Graph references and their file formats are still changing release-to-release and are maintained by research groups, so a reference-based archive that can only be decoded with one specific graph build would be fragile. The better-supported lesson from the pangenome transition is the opposite one: because the reference is going to change (GRCh37 → GRCh38 → T2T-CHM13 → pangenome releases), a lab should keep reads in a lossless form from which the original FASTQ can be regenerated, so that they can be re-aligned later.

### Cited Findings
**Churn and dependence**
- A reference-based GAF-base "must be always used with a reference graph (a GBZ graph or a GBZ-base)" — alignments cannot be decoded without the exact graph — [Bioinformatics 2026](https://academic.oup.com/bioinformatics/article/42/11/btag796/9001992).
- The gbz-base README warns that the file formats are under development and can change without warning; GAF-base "is still under active development" — [jltsiren/gbz-base](https://github.com/jltsiren/gbz-base).
- HPRC graphs exist in multiple, non-identical builds: v2.0 and v2.1 Minigraph-Cactus graphs, GRCh38-based and CHM13-based variants, clipped and full versions, plus separate PGGB products — [hpp_pangenome_resources](https://github.com/human-pangenomics/hpp_pangenome_resources/blob/main/hprc-v2.0-mc.md); [pangenome/HPRCv2](https://github.com/pangenome/HPRCv2); haplotype counts of 460/462/464 depending on product — [JBrowse tutorial](https://jbrowse.org/jb2/docs/tutorials/pangenome_hprc/).
- Graph node structure is tool-dependent: as of Cactus v2.9.1 all output graphs have nodes of at most 1024 bp "because the gbz and dist indexes require this" — [Cactus pangenome.md](https://github.com/ComparativeGenomicsToolkit/cactus/blob/master/doc/pangenome.md).
- rGFA was created precisely because general graphs lack a stable coordinate system; it adds tags tying each segment to a linear reference coordinate — [gfatools rGFA.md](https://github.com/lh3/gfatools/blob/master/doc/rGFA.md).
- A further release (Release 3, >700 haplotypes) is planned — [HPRC Release Timeline](https://humanpangenome.org/release-timeline/).
- The Human Pangenome Project perspective itself notes that adopting an updated linear reference "has caused significant bottlenecks for many laboratories" — [Nature 2022](https://www.nature.com/articles/s41586-022-04601-8).

**Statements supporting retention of re-alignable raw reads**
- College of American Pathologists NGS laboratory standards (Arch Pathol Lab Med 2015): recommend retaining FASTQ files if feasible, or an archival format such as BAM from which FASTQ can be regenerated, since these "will likely allow reanalysis at a later date, if indicated"; they acknowledge long-term retention "may be cost prohibitive" and point to newer compression formats — [Arch Pathol Lab Med 2015](https://aplm.kglmeridian.com/view/journals/arpa/139/4/article-p481.xml).
- Survey of European sequencing institutions (Frontiers in Genetics 2020): FASTQ is the most widely retained format (26 respondents, ~79%); raw formats are kept for future re-analysis and re-interpretation; "VCF and FASTQ formats cannot be converted back to the prior data format (BAM and BCL, respectively)" — [Front Genet 2020](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2020.00303/full).
- Re-alignment to a newer reference changes clinical answers: in the 2026 EJHG review, a rearrangement misread as a translocation under GRCh38 was correctly resolved on re-analysis with T2T-CHM13, and short-read-only callable regions disappeared when reads were mapped to T2T-CHM13, indicating GRCh38 mapping artefacts — [EJHG 2026](https://www.nature.com/articles/s41431-026-02125-7).
- 2026 consensus on the medical genome: the transition requires "standardized methods to translate findings between reference systems" — i.e. the field expects labs to live through at least one more reference change — [PMC13506173](https://pmc.ncbi.nlm.nih.gov/articles/PMC13506173/).
- Reference transitions are slow and overlapping (many labs still on GRCh37; GRCh38 >10 years old) — [GREGoR review, arXiv 2412.14338](https://arxiv.org/pdf/2412.14338).

### Inferences
- A patient archive must outlive several reference generations (the lab's data may be kept for decades; GRCh38 dates from 2013, T2T-CHM13 from 2022, HPRC graphs from 2023/2025, with another release planned). An archive whose decodability depends on one graph build plus research software of that vintage imports exactly the instability the lab wants to avoid.
- Reference-based compression is acceptable for archiving only if it is *reference-recoverable*: all reads (including unmapped), original qualities and names retained, the exact reference pinned by checksum and archived with the data (or embedded), and FASTQ regeneration verified. Linear-reference CRAM can meet this (details belong to the CRAM researcher); no graph-relative format has demonstrated it.
- The pangenome transition therefore argues *for* choosing a reference-free lossless FASTQ compressor or a carefully configured lossless CRAM today, and *against* waiting for, or betting on, a graph-native archive.
- Lift-over of old alignments/variants between reference systems is recognised as a problem needing standard methods; re-alignment from raw reads sidesteps it, which is another reason to keep the reads.

### Gaps
- No source was found that explicitly states whether node identifiers are stable or unstable across HPRC graph releases (v1.x → v2.0 → v2.1); that different builds have different node spaces is an inference from the multiple builds and the Cactus node-length rule.
- I did not find a post-2020 professional-society statement (ACMG, CAP revision, ESHG, Japanese guidelines) that explicitly links raw-read retention to the T2T/pangenome transition; the CAP 2015 wording is general ("reanalysis at a later date"). Regulatory retention requirements are covered by another researcher.
- No GA4GH statement specifically about pangenome-era archiving was found.

---

## 7. Bottom line: what is production-ready vs research-stage in 2026, and what a lab should do now

### Takeaway
In 2026 a pangenome graph is a production-ready *mapping/variant-calling reference* in some pipelines and a research-stage (not production-ready) *storage substrate*; it does not solve, and is not on a visible path to solve, lossless storage of a lab's raw short reads. The practical consequence for archive design is to keep reads in a lossless, reference-independent or reference-recoverable form and treat the pangenome as a future analysis target.

### Cited Findings
| Capability | Status in Nov 2026 | Evidence |
|---|---|---|
| Pangenome reference graphs themselves (HPRC v2.x Minigraph-Cactus GFA/GBZ; PGGB products) | Released as pre-publication data + July 2026 preprint; further release planned | [HPRC Data Release 2](https://www.humanpangenome.org/hprc-data-release-2); [HPRC2 preprint record](https://sciety.org/articles/activity/10.64898/2026.07.21.739710); [timeline](https://humanpangenome.org/release-timeline/) |
| Short-read mapping to a pangenome (vg Giraffe; GPU Giraffe in Parabricks; DRAGEN multigenome mapper) | Production software; DRAGEN recommends its pangenome reference for germline analysis; output projected to linear coordinates | [vg Giraffe best practices](https://github.com/vgteam/vg/wiki/Giraffe-best-practices); [Parabricks](https://docs.nvidia.com/clara/parabricks/tool-reference/tools/pangenome_germline.md); [DRAGEN reference support](https://help.connected.illumina.com/dragen/dragen-v4.5/product-guides/dragen-v4.5/dragen-reference-support) |
| Pangenome-aware variant calling (pangenome-aware DeepVariant) | Shipped in DeepVariant 1.9 / Parabricks 4.6; clinical impact "not assessed to date" | [NVIDIA blog](https://developer.nvidia.com/blog/improve-variant-calling-accuracy-with-nvidia-parabricks/); [Genome Medicine 2026](https://link.springer.com/article/10.1186/s13073-026-01749-0) |
| Clinical reference standard | Still GRCh38 (GRCh37 in many labs); pangenome adoption faces infrastructure, standardisation and regulatory-validation barriers | [EJHG 2026](https://www.nature.com/articles/s41431-026-02125-7); [GeroScience 2026](https://link.springer.com/article/10.1007/s11357-026-02436-z); [GREGoR](https://arxiv.org/pdf/2412.14338) |
| Graph alignment formats (GAM, GAF) | Working tool formats; not standards-body approved; GAF about half the size of GAM | [vg File Types](https://github.com/vgteam/vg/wiki/File-Types); [Novak et al. 2024 preprint](https://www.biorxiv.org/content/10.1101/2024.10.12.618009v1) |
| Compact graph-relative alignment store (GAF-base) | Published 2 Nov 2026; under active development; authors say it is not a BAM/CRAM equivalent; larger than CRAM in their benchmark | [Bioinformatics 2026](https://academic.oup.com/bioinformatics/article/42/11/btag796/9001992); [gbz-base README](https://github.com/jltsiren/gbz-base) |
| Lossless FASTQ archive relative to a pangenome graph | Not found — no tool, paper or preprint (2023–2026) | negative result of four searches; see section 3 |
| Compression of assembly collections (AGC, GBZ, ropebwt3, MiniPhy) | Mature, but applies to assembled genomes, not read sets | [AGC](https://academic.oup.com/bioinformatics/article/39/3/btad097/7067744); [GBZ](https://academic.oup.com/bioinformatics/article/38/22/5012/6731924) |

### Inferences
- Scientifically honest answer to the lab lead: the statement "the pangenome graph will be the new standard for storing and processing data" is partly right about *processing* (mapping and variant calling against a pangenome is already real and improves accuracy) and is not supported for *storing raw reads*. The pangenome stores reference haplotypes; patient reads would at best be stored as alignments to it, and for that there is no standard, no validated lossless round trip, and no size advantage over linear CRAM today.
- Even in the long run, a pangenome cannot deliver a large storage win for lossless short-read archives, because base qualities and read names — the bulk of the compressed size — are independent of the reference. Any future "graph CRAM" would improve only the minority sequence stream, by a few percent at most.
- What the pangenome transition should change in archive design today:
  1. Do not make the archive depend on any graph build or graph-alignment format (GBZ/GAM/GAF/GAF-base).
  2. Keep all reads (mapped and unmapped), original base qualities and read names losslessly, in a form from which the original FASTQ can be regenerated and verified (reference-free FASTQ compressor, or lossless CRAM with the exact reference pinned by checksum and archived alongside) — because re-alignment to T2T-CHM13 and to successive pangenome releases is the expected future use of the data.
  3. Treat alignments and variant calls (including any pangenome-derived ones) as regenerable derivatives, not as the archival record.
  4. Record reference identity (name, version, checksums) and pipeline versions with every derived file, since coordinate systems will coexist for years.
  5. Revisit the question when (a) a graph-relative read format is standardised by a body such as GA4GH and (b) a clinical-grade pangenome reference is frozen; neither exists as of November 2026.
- If the lab wants to *use* the pangenome now, the low-risk way is as a research or secondary analysis layer (e.g. vg Giraffe or Parabricks Giraffe + pangenome-aware DeepVariant on DNBSEQ FASTQ, surjected to GRCh38), leaving the raw-data archive untouched.

### Gaps
- No evidence was found of any accredited clinical laboratory archiving raw reads in a graph-relative format, nor of any vendor (Illumina, MGI, NVIDIA) offering one; this is absence of evidence from web search, not a documented statement.
- MGI/BGI-specific pangenome tooling (e.g. whether MegaBOLT/ZBOLT pipelines offer pangenome mapping in 2026) was not researched here.
- All numeric values tagged **[verify]** should be confirmed in the full texts once `pmc.ncbi.nlm.nih.gov`, `www.humanpangenome.org`, `academic.oup.com` and `github.com` pages can be fetched.
