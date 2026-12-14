"""Re-derive answer keys with independent libraries (Biopython, statsmodels, scipy, pandas)."""
import itertools
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from Bio.Seq import Seq
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA = Path(__file__).resolve().parents[1] / "data"


def num(x): return float(x)


def test_item_count_and_ids(items):
    assert len(items) >= 60
    for d in items.values():
        m = d["metadata"]
        assert m["answer_type"] in {"exact", "numeric", "choice", "rubric"}
        assert m["canary"].startswith("BIOCHECK CANARY")
        if m["answer_type"] == "rubric":
            assert m["rubric"].startswith("CORRECT if")
        else:
            assert d["target"] != ""


def test_sequence_keys(items):
    for k, d in items.items():
        m = d["metadata"]
        if k.startswith("seq_revcomp"):
            assert d["target"] == str(Seq(m["seq"]).reverse_complement())
        if k.startswith("seq_gc"):
            s = m["seq"]; assert abs(num(d["target"]) - 100 * (s.count("G") + s.count("C")) / len(s)) < 0.051
        if k.startswith("seq_translate_") and k != "seq_translate_minus":
            assert d["target"] == str(Seq(m["seq"]).translate())
        if k == "seq_translate_minus":
            assert d["target"] == str(Seq(m["seq"]).reverse_complement().translate())
        if k.startswith("seq_orf"):
            best = 0
            for f in range(3):
                prot = str(Seq(m["seq"][f:len(m["seq"]) - (len(m["seq"]) - f) % 3]).translate())
                for i, aa in enumerate(prot):
                    if aa == "M" and "*" in prot[i:]:
                        best = max(best, prot.index("*", i) - i)
            assert int(d["target"]) == best
        if k == "seq_ecori_sites":
            assert d["target"] == ",".join(str(x.start() + 1) for x in re.finditer("(?=GAATTC)", m["seq"]))
        if k == "seq_hamming":
            assert int(d["target"]) == sum(a != b for a, b in zip(m["seq"], m["seq2"]))
    assert items["seq_codon_degeneracy"]["target"] == "6"


def test_stats_keys(items):
    for k in ("stat_bh_count_1", "stat_bh_count_2"):
        p = items[k]["metadata"]["pvalues"]
        assert int(items[k]["target"]) == multipletests(p, 0.05, "fdr_bh")[0].sum()
    p = items["stat_bh_value"]["metadata"]["pvalues"]
    assert abs(num(items["stat_bh_value"]["target"]) - multipletests(p, method="fdr_bh")[1][2]) < 1e-4
    assert int(items["stat_bonferroni"]["target"]) == multipletests(p, 0.05, "bonferroni")[0].sum()
    t = items["stat_fisher"]
    assert abs(num(t["target"]) / stats.fisher_exact([[12, 3], [5, 18]])[1] - 1) < 0.005
    assert items["stat_log2fc"]["target"] == "-2"


def _vcf():
    rows = [l.split("\t") for l in (DATA / "variants.vcf").read_text().splitlines() if not l.startswith("#")]
    return pd.DataFrame(rows, columns=["chrom", "pos", "id", "ref", "alt", "qual", "filter", "info", "fmt", "gt"])


def test_data_keys(items):
    v = _vcf(); pas = v[v["filter"] == "PASS"]
    snv = pas[(pas.ref.str.len() == 1) & (pas.alt.str.len() == 1)]
    ti = snv.apply(lambda r: {r.ref, r.alt} in ({"A", "G"}, {"C", "T"}), axis=1).sum()
    assert int(items["data_vcf_pass"]["target"]) == len(pas)
    assert int(items["data_vcf_pass_snv"]["target"]) == len(snv)
    assert abs(num(items["data_vcf_titv"]["target"]) - ti / (len(snv) - ti)) < 0.006
    assert int(items["data_vcf_het_chr2"]["target"]) == ((v.chrom == "chr2") & (v["gt"] == "0/1")).sum()
    assert int(items["data_vcf_indel"]["target"]) == (v.ref.str.len() != v.alt.str.len()).sum()
    c = pd.read_csv(DATA / "counts.csv", index_col=0)
    assert items["data_counts_top_cpm"]["target"] == (c / c.sum() * 1e6)["S3"].idxmax()
    assert int(items["data_counts_zero"]["target"]) == (c.sum(1) == 0).sum()
    assert int(items["data_counts_libsize"]["target"]) == c["S2"].sum()
    from Bio import SeqIO
    recs = list(SeqIO.parse(DATA / "seqs.fa", "fasta"))
    assert int(items["data_fasta_count"]["target"]) == len(recs)
    assert items["data_fasta_longest"]["target"] == max(recs, key=len).id
    s3 = str(next(r.seq for r in recs if r.id == "seq3"))
    assert abs(num(items["data_fasta_gc_seq3"]["target"]) - 100 * (s3.count("G") + s3.count("C")) / len(s3)) < 0.051
    g = pd.read_csv(DATA / "genes.gtf", sep="\t", header=None)
    ex = g[g[2] == "exon"].assign(gene=lambda d: d[8].str.extract(r'gene_id "(\w+)"'))
    assert int(items["data_gtf_exons_b"]["target"]) == (ex.gene == "GENE_B").sum()
    a = ex[ex.gene == "GENE_A"]
    assert int(items["data_gtf_exonic_len_a"]["target"]) == (a[4] - a[3] + 1).sum()
    b = ex[ex.gene == "GENE_B"].sort_values(4).iloc[-1]
    assert items["data_gtf_first_exon_b"]["target"] == f"{b[3]}-{b[4]}"


def test_coordinate_keys(items):
    for k, d in items.items():
        if k.startswith("coord_bed_to_1based"):
            st, en = map(int, re.search(r"chr3\t(\d+)\t(\d+)", d["input"]).groups())
            assert d["target"] == f"{st + 1}-{en}"
        if k.startswith("coord_1based_to_bed"):
            st, en = map(int, re.search(r":(\d+)-(\d+)", d["input"]).groups())
            assert d["target"] == f"{st - 1}-{en}"
    assert items["coord_bed_overlap"]["target"] == str(1450 - 1320)
