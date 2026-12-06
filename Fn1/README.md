# Fn1 EDB inclusion falls after PRC2 disruption and recovers after EZH2 reconstitution in mouse embryonic stem cells

The [preprint](article.pdf) and [20 supplementary figures](supplementary_figures.pdf) are the submission PDFs. The [audit](AUDIT.md) records the source checks and limits of interpretation. The [article source](article.tex), [reference audit](reference_audit.tsv) and [supplementary data index](supplementary_data.html) accompany the paper.

[Article figure source index](article_figure_sources.html). Each main figure lists the tables read by its rendering code. From a working copy of the manuscript folder, run `python source_data/render_article_figure.py N` with the Article figure number.

[Supplementary figures](supplementary_figures.pdf) and [supplementary data index](supplementary_data.html). Each supplementary figure links to its vector files and plotting code in the index.

[Article edition](article.pdf) and [LaTeX source](article.tex). This edition contains six main figures, with additional analyses, figures and tables after the main text. The source-data index uses the full research edition figure numbers. The Article data availability section maps both sets of figure numbers.

The [full research edition](manuscript.pdf) and its [LaTeX source](manuscript.tex) present the same study in the original figure order. Both editions use the same [bibliography](references.bib) and vector figures. Editable SVG copies and tab-separated source data accompany them.

Build the preprint with `latexmk -lualatex article.tex`, the supplement with `latexmk -lualatex supplementary_figures.tex` and the full research edition with `latexmk -lualatex manuscript.tex`. With a minimal TeX installation, run LuaLaTeX, BibTeX, then LuaLaTeX twice for each paper. The supplement uses LuaLaTeX. The article uses the standard article class, natbib and unsrtnat.

To regenerate Figure 1 from the accompanying source tables, run `python source_data/lead_figures.py` in this manuscript directory with Matplotlib, NumPy and pandas installed. The script writes the vector PDF and SVG into this directory.

Figure rendering was checked with Python 3.11.5, Matplotlib 3.7.2, NumPy 1.26.4 and pandas 2.0.3. To regenerate a supplementary figure, open its plotting code from the supplementary data index and run that script with Python from the source_data directory in a working copy. Some scripts also regenerate intermediate tables.

To verify the two primary junction screens from the public recount3 matrices, run `python source_data/fn1_all_cassette_recount3.py` from the manuscript folder with internet access, requests, SciPy, NumPy and pandas. The script checks the downloaded files against the [input manifest](source_data/fn1_all_cassette_recount3_inputs.tsv), recomputes the per-library junction counts and tests the reported exon selection and ranking.

For a pixel-identical rendering with the software versions above, set the Matplotlib backend to QtAgg for supplementary figures S14, S15, S17. The remaining supplementary figures reproduced with Agg. Set the backend before starting Python, for example with `$env:MPLBACKEND = "QtAgg"` in PowerShell.

## Reproduce the main results

Run the analysis scripts in a working copy. They write new versions of their result tables or figures.

| Question | Inputs and command |
|---|---|
| Which exons passed the screen and how often do the same criteria select hits under label permutation? | Run `python source_data/fn1_screen.py`. The package includes the original cassette panel, the nomination panel, the nine sample labels and the per-library counts. |
| How consistently does each exon return in a library excluded from selection? | Run `python source_data/fn1_all_cassette_holdout.py` and `python source_data/fn1_all_cassette_recovery_precision.py`. Each split holds out one library per condition. The 27 splits reuse nine libraries. |
| Does an independent count of the original RNA sequences support the same direction? | Download the nine original single-end FASTQs from the [ENA manifest](source_data/fn1_raw_fastq_manifest.tsv). With pyahocorasick installed, run `python source_data/verify_raw_junctions.py FASTQ_DIRECTORY recounted.tsv --effects effects.tsv` and compare against [the released counts](source_data/fn1_raw_junction_counts.tsv). Compare the group contrasts with the [effect table](source_data/fn1_raw_junction_effects.tsv). The scanner checks each deposited MD5. The [specificity verifier](source_data/verify_junction_probes.py) takes the GENCODE M21 transcriptome and GRCm38 primary-assembly FASTAs in gzip format. |
| Which chromatin measurements underlie the comparison? | The [spike-calibrated signals](spike_calibrated_chromatin.tsv) and [three track accessions](source_data/fn1_enah_gene_calibration.tsv) distinguish genomic windows and conditions. Run `python source_data/fn1_enah_gene_tracks.py` and `python source_data/fn1_enah_chromatin.py` with fsspec, pybigtools and internet access. The compact GTF contains the original Fn1 and Enah protein-coding exon records from [GENCODE M21](https://www.gencodegenes.org/mouse/release_M21.html). |
| How can the independent series be checked? | Run `python source_data/fn1_all_cassette_external_panel_extract.py` for the two PRC2 series and `python source_data/fn1_kidney_matrix_audit.py` for the 51-library kidney series. The eight ENCODE kidney BAM checks use `python source_data/fn1_kidney_eda_iiics.py` with samtools on PATH, or samtools in Ubuntu under WSL. |
| How can the original muscle molecules be verified? | For each day (4 and 10), run `python source_data/fn1_enah_p4_phase_extract.py --day DAY` and `python source_data/fn1_enah_p4_raw_extract.py --day DAY`. These retrieve original ENCODE BAMs and FASTQs. Set `FN1_LONG_READ_CACHE` to reuse a local archive. |

Run `python verify.py --checksums` in an unmodified release to verify the PDFs against their vector originals, the reported estimates, local source links and release hashes. This check uses Python 3.11 or later with NumPy, pandas, Beautiful Soup 4 and PyMuPDF. After rebuilding the PDFs, run `python verify.py` to verify their contents independently of their creation timestamps.

### Independent RNA comparisons

[Counts for 33 libraries](source_data/external_junctions.tsv) and [SRA spot ranges](source_data/external_ranges.tsv) accompany the new Results. Run python source_data/external_contrasts.py for exon means and paired-exon contrasts, python source_data/external_rbfox2_model.py for the frozen-model prediction and python source_data/external_training_coverage.py for the training-fold coverage check. With SRA Toolkit on PATH, python source_data/external_recount.py SRR34942422 verifies a single deposited run directly. Run accessions identify biological libraries. The n column counts paired fragments in GSE305055 and single reads in GSE237656.

The [recovery summary](source_data/edb_recovery_summary.tsv) and [54 omission estimates](source_data/edb_recovery_omissions.tsv) can be regenerated offline with `python source_data/edb_recovery_sensitivity.py`. The [regulator counts](source_data/regulator_library_counts.tsv) can be regenerated with `python source_data/external_rbfox2_model.py`, which downloads the deposited gene counts for the timed experiment. The [replicate chromatin measurements](source_data/suz12_local_tracks.tsv) can be regenerated with `python source_data/suz12_local_tracks.py` using fsspec, aiohttp and pybigtools with internet access. The signal columns use the depositor’s BigWig scale, with uncovered bases counted as zero.
