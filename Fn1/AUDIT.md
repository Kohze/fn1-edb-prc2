# FN1 preprint audit

5 December 2026 · Robin Gounder¹ and Samuel Schmidt¹˒²  
¹Vaionex Corporation · ²Cornell University  
Correspondence: robin@vaionex.com

## Findings that determine the conclusion

| Question | Result verified against the source data |
|---|---|
| Which exons passed the original screen? | Of 18,567 annotated cassette events, 1,254 in 786 genes met the coverage cutoff. Only Fn1 EDB and Enah exon 11a passed the knockout and addback criteria at both boundaries. Across all 1,680 label assignments, 67 gave at least one hit and 25 gave at least two. [Screen](source_data/fn1_all_cassette_screen.tsv) · [Label permutations](source_data/fn1_all_cassette_permutations.tsv) |
| Do these shifts recur in held-out libraries? | EDB was selected on all 27 training splits and met the held-out criteria in 24. Enah was selected on 24 splits and passed in nine. The direction reversed in every selected split at both exons. The splits reuse the same nine libraries. [Held-out results](source_data/fn1_all_cassette_holdout.tsv) |
| How close was addback to wild type? | All four boundary means ended within two percentage points of wild type. Only the left genomic EDB boundary had its entire 90% interval within the five-point equivalence margin. [Boundary estimates and intervals](source_data/fn1_all_cassette_recovery_precision.tsv) |
| Is the result sensitive to the denominator for aligned reads? | Restricting the estimate to canonical inclusion and skipping junctions left two hits among 1,117 covered exons. Under this definition 27 of 1,680 label assignments yielded at least two hits. [Canonical-junction analysis](source_data/fn1_all_cassette_exact_rescue_summary.tsv) |
| How much of the broader splicing profile recovered? | Across the 786 genes, the estimated mean squared distance from wild type was 2.77 after knockout and 5.89 after addback in squared percentage points. The two-sided permutation P was 0.10. These data support a claim about selected exons. [Distance estimates](source_data/fn1_all_cassette_profile_distances.tsv) |
| What does H3K27me1 explain? | The EDA exon-body signal returned closer to wild type than the EDB signal, while EDB inclusion returned closer than EDA inclusion in the primary aligned counts. Each condition supplied one chromatin profile. The signal ordering and sensitivity to window size do not determine causation. [Calibrated values by region](spike_calibrated_chromatin.tsv) |

## Checks against public deposits

- The primary EZH2 series contained nine RNA libraries across three conditions. The independent PRC2 series contained 24 biological samples and 96 technical runs. Multiple technical runs for one sample were summed before computing inclusion. The experiments use edited lines, which limits conclusions about clone-to-clone reproducibility. [Primary GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103685) · [Independent GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127804)
- Downloaded public recount3 junction matrices independently reproduced 1,002,618 primary count fields and 891,216 RBFOX2-series count fields. Both original screen hits were recovered. Fn1 EDB and Enah exon 11a ranked first and second among 698 covered events in the independent RBFOX2 comparison. Both decreased after RBFOX2 depletion, whereas their responses to PRC2 loss had opposite signs. The comparison supports a candidate regulator for EDB and leaves the driver of the Enah response open. [Public input manifest](source_data/fn1_all_cassette_recount3_inputs.tsv) · [Reproduction script](source_data/fn1_all_cassette_recount3.py)
- The 273-base EDB exon contained the two published purine-rich motifs starting at coding-sense positions 119 and 237. Forward and reciprocal genome-chain mapping recovered the same 63-base ENAH exon 11a interval in mouse and human. [Original motif study](https://academic.oup.com/nar/article/27/19/3945/1058707) · [Orthology coordinates](source_data/fn1_enah_orthology.tsv)
- The three original H3K27me1 tracks and fly-read calibration factors reproduced the exon, local-window and gene-profile comparisons. The within-gene controls also gained signal. Local gain alone cannot identify an exon-specific mechanism. [Track accessions and normalization](source_data/fn1_enah_gene_calibration.tsv)
- The independent PRC2 RNA series reproduced the opposed EDB and Enah directions after Suz12 loss. Its differences among edited lines cannot establish which cofactor caused the response. The public kidney matrix reproduced all 306 tested fields across 51 libraries. An independent check of original ENCODE alignments reproduced all 48 specified junction counts across eight kidney libraries. [External PRC2 extraction](source_data/fn1_all_cassette_external_panel_extract.py) · [Kidney matrix check](source_data/fn1_kidney_matrix_audit.py) · [Kidney BAM inputs](source_data/fn1_kidney_encode_inputs.tsv)
- For postnatal muscle, eight original ENCODE FASTQ files contained 8,724,284 reads. All 821 archived read sequences matched their source files. Original alignments reproduced the corresponding molecule records for day 4 (592) and day 10 (229). The FASTQs and BAMs passed archive MD5 checks. These are measurements of splice combinations in muscle, a distinct tissue from the stem-cell experiment. [BAM extraction](source_data/fn1_enah_p4_phase_extract.py) · [FASTQ extraction](source_data/fn1_enah_p4_raw_extract.py)

## Direct check of original stem-cell RNA reads

All nine single-end FASTQs matched their deposited byte sizes and MD5 checksums. The scan read all 314,160,703 records. Nine canonical 32-base probes were tested against 141,767 GENCODE M21 transcript records and all 66 reference genome sequences. Each probe matched its intended gene alone in transcript sequences. Each boundary estimate used the same-library sum of its inclusion and canonical skipping counts. The table gives equal-weight means of the three library fractions per condition.

| Exon and genomic boundary | Knockout minus wild type (pp) | Addback minus wild type (pp) |
|---|---:|---:|
| Enah 11a, left | +21.26 | +1.34 |
| Enah 11a, right | +17.43 | +2.62 |
| Fn1 EDA, left | -11.90 | +2.78 |
| Fn1 EDA, right | -16.26 | +4.47 |
| Fn1 EDB, left | -29.32 | +0.04 |
| Fn1 EDB, right | -28.59 | -2.43 |

The sequence counts reproduced the opposing knockout responses and placed all four EDB and exon 11a addback means within 2.7 points of wild type. At each exon, the right boundary lay outside the two-point range seen in the aligned counts. [Public FASTQ manifest](source_data/fn1_raw_fastq_manifest.tsv) · [Junction sequences](source_data/fn1_raw_junction_probes.tsv) · [Counts by library](source_data/fn1_raw_junction_counts.tsv) · [Effects by exon](source_data/fn1_raw_junction_effects.tsv)

## Publication and reproducibility checks

The same title and numerical conclusions appear in the submission edition and the full research edition. Their figure numbers differ. The submission edition explains the mapping. The title page includes the numbered affiliations, correspondence, date and keywords. The abstract and introduction distinguish the primary addback experiment, the held-out comparisons and the independent perturbations.

The six main and 20 supplementary figures were regenerated and compared with the released renderings at the pixel level. The PDF verifier also compares every embedded figure stream in both editions and in the supplement to the corresponding vector original. The bibliography has 88 entries, including 86 distinct DOIs and two GEO records. DOI metadata were checked and five publication years corrected to their indexed issue years. [Reference audit](reference_audit.tsv) · [Figure sources](article_figure_sources.html) · [Supplementary data](supplementary_data.html)

The Supplementary Data S12 research note contained 72 distinct links that depended on the original project directory. Each now opens the matching local file. The release includes the 49 supporting files that were missing, including the original tables and plots. [Supplementary Data S12](source_data/Fn1_Polycomb_findings.md)

Previously external inputs needed by the packaged analysis scripts now accompany the release, including sample manifests, the original cassette-event panel and the Fn1/Enah coding-exon annotations. The reproduction guide identifies which checks run offline and which fetch original deposits. [Reproduction guide](README.md) · [Local verifier](verify.py)

## Independent RNA comparisons added 6 December 2026

The original double knockout reduced EDB inclusion 14.9 percentage points more than EDA in direct junction counts (95% Welch interval, 10.0–19.7). The corresponding difference after 96 hours of SUZ12 depletion was 45.6 points (37.4–53.7). All three washout libraries lay between the depleted and untreated EDB ranges. The frozen regulator model predicted a 2.3-point decrease from normalized Rbfox2 RNA, compared with the observed 44.3-point decrease. The parental 1A and independently derived V19 lines both showed a decline in Enah 11a inclusion during 2i conversion. Several external EDB boundary counts fell below the original screen cutoff. The molecular mediator in PRC2-perturbed cells remains unresolved. [External junction counts](source_data/external_junctions.tsv) · [Analysis code](source_data/external_contrasts.py) · [SRA ranges](source_data/external_ranges.tsv)

Filtering coverage within each six-library training set retained the original pass counts for EDB and Enah. Among the additional training candidates, none met both the held-out coverage and response criteria. [Training-fold analysis](source_data/external_training_coverage.py)

## Recovery, candidate regulators and matched chromatin

In the two independent studies the Figure 1 direct-count recovery fractions were 95.9% and 25.7%. All 27 omissions per study retained the near-baseline addback and partial early washout results. Each EDB-versus-EDA loss contrast gave two extreme assignments out of 20. Both tests used libraries as the unit. [Recovery and exact tests](source_data/edb_recovery_summary.tsv) · [Omitted libraries](source_data/edb_recovery_omissions.tsv)

Srsf1 RNA fell in both perturbations and recovered to 85.8% of its control mean at early SUZ12 washout. Rbfox2 RNA was 119.2% of its control mean at washout. These abundance measurements do not identify a mediator. Exact-exon H3K27me3 at EDB was 2.54 and 1.14 after depletion and 1.62 and 3.85 after washout, in deposited replicate order. The matched tracks provide no consistent evidence for local H3K27me3 recovery at EDB. [Per-library RNA](source_data/regulator_library_counts.tsv) · [Replicate chromatin signals](source_data/suz12_local_tracks.tsv)

## Final submission check, 6 December 2026

The recovery and exact permutation calculations were rerun from the junction counts. The regulator analysis was rerun from the deposited gene counts, and the local chromatin measurements were extracted again from the 12 deposited tracks. The abstract identifies the aligned-junction screen and the direct canonical-junction comparisons and specifies that the held-out splits reuse the original nine libraries. The data availability statement identifies the RNA and chromatin accessions and maps both panels of Figure 1 to the source tables.
