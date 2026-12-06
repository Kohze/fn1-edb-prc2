"""Verify the FN1 preprint, figures and primary estimates in a released copy."""
import argparse
import hashlib
import re
from pathlib import Path
from urllib.parse import unquote, urlsplit

import numpy as np
import pandas as pd
import pymupdf
from bs4 import BeautifulSoup

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "source_data"


def verify_estimates():
    window = (DATA / "fn1_enah_molecule_phase_mm10.txt").read_text().strip()
    edb = window[71613762-71602450:71614035-71602450].translate(str.maketrans("ACGT","TGCA"))[::-1]
    assert len(edb) == 273
    for motif, offset in [("AGGAGAAGGGA", 118), ("GGAGAGAG", 236)]:
        assert edb.count(motif) == 1 and edb.index(motif) == offset
    panel = pd.read_table(DATA / "fn1_all_cassette_screen.tsv")
    hits = panel[panel.returned].set_index("gene")
    assert len(panel) == 1254 and panel.gene.nunique() == 786 and set(hits.index) == {"Fn1", "Enah"}
    folds = pd.read_table(DATA / "fn1_all_cassette_holdout.tsv")
    selected = folds[folds.full_hit & folds.training_hit]
    for gene, expected in {"Fn1": (27, 24), "Enah": (24, 9)}.items():
        sample = selected[selected.gene == gene]
        assert len(sample) == len(sample.drop_duplicates(["wt", "ko", "addback"]))
        assert sample.direction.all() and (len(sample), sample.held_rule.sum()) == expected
        for edge in ("left", "right"):
            assert abs(hits.at[gene, edge+"_addback"] - hits.at[gene, edge+"_wt"]) < 2
    null = pd.read_table(DATA / "fn1_all_cassette_permutations.tsv")["all"]
    assert (len(null), (null >= 1).sum(), (null >= 2).sum()) == (1680, 67, 25)
    precision = pd.read_table(DATA / "fn1_all_cassette_recovery_precision.tsv")
    equivalence = precision.query("start == 'WT' and end == 'addback' and lower90 > -5 and upper90 < 5")
    assert list(zip(equivalence.gene, equivalence.boundary)) == [("Fn1", "left")]
    distances = pd.read_table(DATA / "fn1_all_cassette_profile_distances.tsv").query("panel == 'eligible'").set_index("contrast")
    assert np.allclose(distances.loc[["EzhDKO minus WT","addback minus WT"], "distance_sq"], [2.77, 5.89], atol=.005)
    contrast = pd.read_table(DATA / "fn1_all_cassette_profile_contrasts.tsv").set_index("panel").loc["eligible"]
    assert np.isclose(contrast.difference, 3.11632) and np.isclose(contrast.permutation_p, 0.1)
    chromatin = pd.read_table(ROOT / "spike_calibrated_chromatin.tsv")
    signal = chromatin.query("region == 'cassette_exact'").pivot(index="gene",columns="group",values="calibrated")
    residual = (signal.restored - signal.WT).abs()
    assert residual["Fn1_EDA"] < residual["Fn1_EDB"]
    assert np.allclose(chromatin.rpm / chromatin.discrete_rpm_step * 1e6 / chromatin.fly_denominator, chromatin.calibrated, atol=2e-6)


def verify_raw_counts():
    manifest = pd.read_table(DATA / "fn1_raw_fastq_manifest.tsv")
    counts = pd.read_table(DATA / "fn1_raw_junction_counts.tsv")
    effects = pd.read_table(DATA / "fn1_raw_junction_effects.tsv").set_index(["exon", "boundary"])
    keys = ["run", "group", "total_reads", "fastq_md5"]
    pd.testing.assert_frame_equal(
        counts[keys].drop_duplicates().sort_values("run").reset_index(drop=True),
        manifest[keys].sort_values("run").reset_index(drop=True))
    assert manifest.groupby("group").size().to_dict() == {"WT": 3, "EzhDKO": 3, "addback": 3}
    assert set(manifest.run) == set(pd.read_table(DATA / "prc2_SRP117246_manifest.tsv").external_id)
    assert manifest.total_reads.sum() == 314160703 and len(counts) == 81 and len(effects) == 6
    reads = counts.pivot(index=["exon", "group", "run"], columns="junction", values="exact_reads")
    assert len(reads) == 27 and reads.notna().all().all() and (reads >= 0).all().all()
    for boundary in ["left", "right"]:
        inc = reads[boundary + " inclusion"]
        means = (100 * inc / (inc + reads["skip"])).groupby(["exon", "group"]).mean().unstack()
        estimates = effects.xs(boundary, level="boundary").loc[means.index]
        for field, values in {"wild_type": means.WT, "knockout": means.EzhDKO, "addback": means.addback,
                              "knockout_minus_wt": means.EzhDKO - means.WT,
                              "addback_minus_ko": means.addback - means.EzhDKO,
                              "addback_minus_wt": means.addback - means.WT}.items():
            np.testing.assert_allclose(estimates[field], values)



def verify_external_results():
    recovery = pd.read_table(DATA / 'edb_recovery_summary.tsv').set_index('study').sort_index()
    omitted = pd.read_table(DATA / 'edb_recovery_omissions.tsv')
    assert not omitted.duplicated(['study','omitted_baseline','omitted_loss','omitted_endpoint']).any()
    limits = omitted.groupby('study').edb_recovered_percent.agg(['min','max','count'])
    assert limits['count'].eq(27).all()
    np.testing.assert_allclose(limits[['min','max']], recovery[['omission_min','omission_max']])
    np.testing.assert_allclose(recovery.edb_recovered_percent, [95.8839,25.6664], atol=.0001)
    np.testing.assert_allclose(recovery.loss_minus_baseline_edb_minus_eda_pp, [-14.8708,-45.5787], atol=.0001)
    assert (recovery.extreme_assignments == 2).all() and (recovery.all_assignments == 20).all()
    np.testing.assert_allclose(recovery.two_sided_p, recovery.extreme_assignments / recovery.all_assignments)

    rna = pd.read_table(DATA / 'regulator_library_counts.tsv')
    assert len(rna) == 54 and not rna.duplicated(['study','gsm','gene']).any()
    size = rna.groupby(['study','group','gene']).gsm.nunique()
    assert len(size) == 18 and size.eq(3).all()
    control = rna[rna.group.isin(['WT','mock'])].groupby(['study','gene']).normalized.mean()
    per_library = 100 * rna.normalized / rna.join(control.rename('baseline'), on=['study','gene']).baseline
    np.testing.assert_allclose(rna.percent_control, per_library)
    means = rna.groupby(['study','group','gene']).percent_control.mean()
    for study, groups, expected in [
        ('GSE103685',['Ezh1/Ezh2 dKO','EZH2 rescue'],[89.7,109.4]),
        ('GSE305055',['aux','res'],[67.2,85.8])]:
        np.testing.assert_allclose([means[study,g,'Srsf1'] for g in groups], expected, atol=.05)
    assert np.isclose(means['GSE305055','res','Rbfox2'],119.2,atol=.05)

    tracks = pd.read_table(DATA / 'suz12_local_tracks.tsv')
    assert tracks.gsm.nunique() == 12 and len(tracks) == 60
    assert tracks.covered_fraction.between(0,1).all()
    edb = tracks.query("gene == 'Fn1_EDB' and region == 'cassette_exact' and target == 'H3K27me3'")
    signals = edb.pivot(index='condition',columns='replicate',values='mean_signal')
    np.testing.assert_allclose(signals.loc[['Auxin','SimpleRescue']], [[2.54,1.14],[1.62,3.85]], atol=.005)
    hoxa9 = tracks.query("gene == 'Hoxa9' and target == 'SUZ12'")
    assert hoxa9[hoxa9.condition == 'Auxin'].mean_signal.max() < hoxa9[hoxa9.condition == 'Mock'].mean_signal.min()


def verify_links():
    for path in ROOT.rglob("*.html"):
        soup = BeautifulSoup(path.read_text(encoding="utf-8"), "html.parser")
        for el in soup.select("[href], [src]"):
            link = urlsplit(el.get("href") or el.get("src") or "")
            if not link.scheme and link.path:
                assert (path.parent / unquote(link.path)).exists(), (path, link.path)
    table = pd.read_table(ROOT / "supplementary_data.tsv")
    for rel in table.file:
        assert (ROOT / rel).is_file(), rel
    index = BeautifulSoup((ROOT / "supplementary_data.html").read_text(encoding="utf-8"), "html.parser")
    sections = {section["id"]: {a["href"] for a in section.select("a[href]")}
                for section in index.select("section[id]")}
    assert sections == table.groupby("item").file.apply(set).to_dict()
    for path in ROOT.rglob("*.md"):
        for target in re.findall(r"\]\(([^ )]+)\)", path.read_text(encoding="utf-8")):
            link = urlsplit(target)
            if not link.scheme and link.path:
                assert (path.parent / unquote(link.path)).is_file(), (path, target)
    for path in ROOT.rglob("*.tex"):
        for target in re.findall(r"\\href\{run:([^}]+)\}", path.read_text(encoding="utf-8")):
            assert (path.parent / target).is_file(), (path, target)


def verify_pdf(stem):
    tex = (ROOT / (stem + ".tex")).read_text(encoding="utf-8")
    figures = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex)
    keys = {key for group in re.findall(r"\\cite\{([^}]+)\}",tex) for key in group.split(",")}
    with pymupdf.open(ROOT / (stem + ".pdf")) as doc:
        assert {k[5:] for k in doc.resolve_names() if k.startswith("cite.")} == keys
        images = [doc.xref_stream(x).strip() for page in doc for x,_,parent,_ in page.get_xobjects() if not parent]
        assert len(images) == len(figures)
        for stream, figure in zip(images, figures):
            with pymupdf.open(ROOT / figure) as original:
                assert original[0].read_contents().strip() == stream, figure
        assert all("??" not in page.get_text() and page.get_text().strip() for page in doc)
        first = " ".join(doc[0].get_text().split())
        assert "Robin Gounder1, Samuel Schmidt1,2" in first
        assert "1Vaionex Corporation 2Cornell University" in first
        assert "5 December 2026" in first and "robin@vaionex.com" in first
        assert any(link.get("uri") == "mailto:robin@vaionex.com" for link in doc[0].get_links())
        if stem == "supplementary_figures":
            assert len(doc) == 20
            for index,page in enumerate(doc,1):
                assert f"Supplementary Figure S{index}" in page.get_text()
        else:
            assert len(keys) == 88 and doc.metadata["keywords"]
            for phrase in ("Keywords","24 of 27","9 of the 24"):
                assert phrase in first, phrase
        print(f"{stem}: {len(doc)} pages, {len(figures)} verified vector figures, {len(keys)} resolved references")


def verify_checksums():
    actual = {f.relative_to(ROOT).as_posix() for f in ROOT.rglob("*")
              if f.is_file() and f != ROOT / "SHA256SUMS.txt" and not {".git", "__pycache__"}.intersection(f.parts)
              and f.suffix != ".pyc"}
    listed = set()
    with (ROOT / "SHA256SUMS.txt").open(encoding="utf-8") as manifest:
        for line in manifest:
            expected, rel = line.rstrip("\n").split("  ", 1)
            assert rel in actual and rel not in listed, rel
            listed.add(rel)
            with (ROOT / rel).open("rb") as stream:
                assert hashlib.file_digest(stream, "sha256").hexdigest() == expected, rel
    assert listed == actual, sorted(actual - listed)
    print(f"Verified the SHA-256 digest of all {len(listed)} release files")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checksums", action="store_true", help="check the original release bytes as well")
    args = parser.parse_args()
    verify_estimates()
    verify_raw_counts()
    verify_external_results()
    verify_links()
    for name in ("article","manuscript","supplementary_figures"):
        verify_pdf(name)
    if args.checksums:
        verify_checksums()
