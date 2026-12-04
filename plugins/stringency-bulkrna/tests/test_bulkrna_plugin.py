"""The plugin loads, and its extractors write the envelopes the predicates and init read."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from stringency.plugins import load_plugins


def _extract(tool: Path, obj: Path, design: dict, tmp: Path) -> dict:
    d = tmp / "design.json"
    d.write_text(json.dumps(design))
    out = subprocess.run(
        [sys.executable, str(tool), str(obj), str(d)], capture_output=True, text=True, check=True
    )
    return json.loads(out.stdout)


def test_plugin_loads() -> None:
    p = load_plugins(refresh=True)["stringency-bulkrna"]
    assert p.version == "0.1.0" and {"pipeline", "open"} <= set(p.modes)
    assert set(p.object_types) == {
        "sample_table",
        "counts_matrix",
        "analysis_summary",
        "fastq_dir",
        "genome_fasta",
        "gene_annotation",
        "transgene_fasta",
    }
    assert set(p.objective_questions) == {"processed_counts", "differential_expression"}
    assert {"align_quantify", "test_bulk_de", "normalize_counts"} <= set(p.operations)
    assert len(p.predicates()) == 18
    assert all(t.script.exists() for t in p.tools.values())
    assert "library_type" in p.design_schema["required"]
    assert "factors" not in p.design_schema["required"]  # a counts-only study declares none


def test_sample_table_extractor(tmp_path: Path) -> None:
    p = load_plugins(refresh=True)["stringency-bulkrna"]
    sheet = tmp_path / "samples.csv"
    sheet.write_text(
        "sample,fastq_1,fastq_2,genotype,animal\n"
        "a,a.fastq.gz,,wt,m1\n"
        "b,b.fastq.gz,,ko,m2\n"
        "c,c.fastq.gz,,ko,m3\n"
    )
    design = {
        "units": {"observation": "sample", "sample": "sample", "animal": "animal"},
        "factors": {"genotype": {"column": "genotype", "levels": ["wt", "ko", "het"]}},
    }
    env = _extract(p.tools["extract_sample_table"].script, sheet, design, tmp_path)
    assert env["type"] == "sample_table" and env["n_obs"] == 3
    assert env["fields"]["columns"]["genotype"]["levels"] == ["ko", "wt"]
    assert env["counts_per_group"]["genotype"]["ko"] == {"sample": 2, "animal": 2}
    assert env["counts_per_group"]["genotype"]["het"] == {"sample": 0, "animal": 0}
    assert env["domain"]["layout"] == "single" and env["domain"]["n_duplicate_samples"] == 0


def test_counts_matrix_and_summary_extractors(tmp_path: Path) -> None:
    p = load_plugins(refresh=True)["stringency-bulkrna"]
    counts = tmp_path / "counts.tsv"
    counts.write_text("gene_id\tgene_name\ts1\ts2\nG1\tA\t10\t30\nG2\tB\t5\t0\n")
    env = _extract(p.tools["extract_counts_matrix"].script, counts, {}, tmp_path)
    assert env["n_obs"] == 2 and env["fields"]["samples"] == ["s1", "s2"]
    assert "columns" not in env["fields"]
    assert env["domain"]["library_size_min"] == 15 and env["domain"]["library_size_max"] == 30
    summary = tmp_path / "facts.json"
    summary.write_text(json.dumps({"n_samples": 9, "samples_fail": "a;b", "nested": [1]}))
    env = _extract(p.tools["extract_analysis_summary"].script, summary, {}, tmp_path)
    assert env["domain"] == {"n_samples": 9, "samples_fail": "a;b"} and env["n_obs"] == 9


def test_declared_input_extractors(tmp_path: Path) -> None:
    """A declared input's type must be the plugin's; these describe a file without scanning it."""
    import gzip

    p = load_plugins(refresh=True)["stringency-bulkrna"]
    reads = tmp_path / "reads"
    reads.mkdir()
    (reads / "a.fastq.gz").write_bytes(b"x")
    (reads / "b.fastq").write_bytes(b"xy")
    (reads / "notes.txt").write_text("not a read file")
    env = _extract(p.tools["extract_fastq_dir"].script, reads, {}, tmp_path)
    assert env["n_obs"] == 2 and env["domain"]["n_not_gzipped"] == 1
    assert env["fields"]["files"] == ["a.fastq.gz", "b.fastq"]
    fasta = tmp_path / "genome.fa.gz"
    with gzip.open(fasta, "wt") as f:
        f.write(">chr1 one\nACGT\n>chr2\nAC\n")
    env = _extract(p.tools["extract_genome_fasta"].script, fasta, {}, tmp_path)
    assert env["type"] == "genome_fasta" and env["n_obs"] == 2
    assert env["domain"]["first_sequence"] == "chr1" and env["domain"]["gzipped"] is True
    env = _extract(p.tools["extract_transgene_fasta"].script, fasta, {}, tmp_path)
    assert env["type"] == "transgene_fasta" and env["fields"]["sequences"] == ["chr1", "chr2"]
    row = "1\thavana\tgene\t1\t9\t.\t+\t.\t"
    for attrs, flavor in (
        ('gene_id "G"; gene_name "A"; gene_biotype "lncRNA";', "ensembl"),
        ('gene_id "G"; gene_type "lncRNA"; gene_name "A";', "gencode"),
        ('gene_id "G"; gene "A";', "other"),
    ):
        gtf = tmp_path / f"{flavor}.gtf"
        gtf.write_text("#!genome-build GRCm39\n" + row + attrs + "\n")
        env = _extract(p.tools["extract_gene_annotation"].script, gtf, {}, tmp_path)
        assert env["domain"]["flavor"] == flavor and env["domain"]["genome_build"] == "GRCm39"
