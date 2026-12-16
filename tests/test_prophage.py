"""Tests for the PROPHAGE entry point's four scripts.

Each test fixes behaviour that was wrong once, or that a later reader would plausibly
"simplify" into being wrong. Run: python -m unittest discover -s tests
"""
import csv
import pathlib
import subprocess
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
BIN = ROOT / "bin"


def run(script, *args):
    r = subprocess.run([sys.executable, "-I", str(BIN / script), *map(str, args)],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise AssertionError("%s failed: %s" % (script, r.stderr))
    return r.stdout


def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, text):
    pathlib.Path(path).write_text(text)
    return str(path)


class CheckvTrim(unittest.TestCase):
    """The trimmed interval has to land on the contig, not on the sequence CheckV saw."""

    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())

    def test_offset_is_added_back(self):
        # A provirus called at 1001-1300 on the contig; CheckV keeps 101-200 of the 300 bp it
        # was handed. On the contig that is 1101-1200, not 101-200.
        fasta = write(self.tmp / "p.fna",
                      ">b1~k141_1|provirus_1001_1300\n%s\n" % ("A" * 300))
        cont = write(self.tmp / "c.tsv",
                     "contig_id\tregion_types\tregion_coords_bp\n"
                     "b1~k141_1|provirus_1001_1300\thost,viral,host\t1-100,101-200,201-300\n")
        run("checkv_trim.py", "--fasta", fasta, "--contamination", cont,
            "--out-fasta", self.tmp / "o.fna", "--out-table", self.tmp / "o.tsv")
        row = tsv(self.tmp / "o.tsv")[0]
        self.assertEqual((row["new_start"], row["new_end"]), ("1101", "1200"))
        self.assertEqual(row["verdict"], "trimmed")
        header = (self.tmp / "o.fna").read_text().splitlines()[0]
        self.assertEqual(header, ">b1~k141_1|provirus_1101_1200")

    def test_middle_host_region_does_not_split_the_element(self):
        # An element is one interval. A host call between two viral calls is an annotation
        # gap, so the element is cut outermost-viral to outermost-viral and stays whole.
        fasta = write(self.tmp / "p.fna",
                      ">b1~k141_1|provirus_1_400\n%s\n" % ("C" * 400))
        cont = write(self.tmp / "c.tsv",
                     "contig_id\tregion_types\tregion_coords_bp\n"
                     "b1~k141_1|provirus_1_400\tviral,host,viral\t50-100,101-200,201-300\n")
        run("checkv_trim.py", "--fasta", fasta, "--contamination", cont,
            "--out-fasta", self.tmp / "o.fna", "--out-table", self.tmp / "o.tsv")
        rows = tsv(self.tmp / "o.tsv")
        self.assertEqual(len(rows), 1)
        self.assertEqual((rows[0]["new_start"], rows[0]["new_end"]), ("50", "300"))

    def test_untouched_provirus_keeps_its_coordinates(self):
        fasta = write(self.tmp / "p.fna",
                      ">b1~k141_1|provirus_5_104\n%s\n" % ("G" * 100))
        cont = write(self.tmp / "c.tsv", "contig_id\tregion_types\tregion_coords_bp\n")
        run("checkv_trim.py", "--fasta", fasta, "--contamination", cont,
            "--out-fasta", self.tmp / "o.fna", "--out-table", self.tmp / "o.tsv")
        row = tsv(self.tmp / "o.tsv")[0]
        self.assertEqual(row["verdict"], "no host region")
        self.assertEqual((row["new_start"], row["new_end"]), ("5", "104"))


class Members(unittest.TestCase):
    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())
        self.fasta = write(self.tmp / "t.fna",
                           ">A01F4_bin1~k141_123|provirus_1_30\n%s\n"
                           ">B09F4_bin7~k141_123|provirus_5_24\n%s\n"
                           % ("A" * 30, "A" * 20))
        self.clusters = write(self.tmp / "cl.tsv",
                              "representative\tmember\n"
                              "A01F4_bin1~k141_123|provirus_1_30\tA01F4_bin1~k141_123|provirus_1_30\n"
                              "A01F4_bin1~k141_123|provirus_1_30\tB09F4_bin7~k141_123|provirus_5_24\n")

    def test_bin_contig_and_sample_are_split_apart(self):
        # The same contig name in two samples is the collision the bin prefix prevents; both
        # rows must keep their own bin and sample.
        out = self.tmp / "m.tsv"
        run("prophage_members.py", "--clusters", self.clusters, "--fasta", self.fasta,
            "--prefix", "e99", "--out", out)
        rows = tsv(out)
        self.assertEqual({r["contig"] for r in rows}, {"k141_123"})
        self.assertEqual({r["bin"] for r in rows}, {"A01F4_bin1", "B09F4_bin7"})
        self.assertEqual({r["sample"] for r in rows}, {"A01F4", "B09F4"})
        self.assertEqual({r["element"] for r in rows}, {"e99_0001"})
        self.assertEqual(sorted(r["length_bp"] for r in rows), ["20", "30"])
        self.assertEqual([r["seq_name"] for r in rows if r["is_representative"] == "yes"],
                         ["A01F4_bin1~k141_123|provirus_1_30"])

    def test_element_ids_are_stable_across_runs(self):
        a, b = self.tmp / "a.tsv", self.tmp / "b.tsv"
        for out in (a, b):
            run("prophage_members.py", "--clusters", self.clusters, "--fasta", self.fasta,
                "--prefix", "e99", "--out", out)
        self.assertEqual(a.read_text(), b.read_text())


class LocusMerge(unittest.TestCase):
    """The measured case: one locus, identity inside a species, alignment fraction below it."""

    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())

    def members(self, rows):
        head = ("element\tseq_name\tbin\tsample\tcontig\tstart\tend\t"
                "length_bp\thost_species\tis_representative\n")
        return write(self.tmp / "m.tsv", head + "".join(rows))

    def skani(self, rows):
        head = ("Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\t"
                "Ref_name\tQuery_name\n")
        return write(self.tmp / "ani.tsv", head + "".join(rows))

    def merge(self, members, skani, ani=95.0, af=20.0):
        g, s = self.tmp / "g.tsv", self.tmp / "s.tsv"
        run("locus_merge.py", "--members", members, "--skani", skani,
            "--ani", ani, "--af", af, "--out-groups", g, "--out-summary", s)
        return tsv(g), tsv(s)

    def test_mosaic_pair_below_species_alignment_merges(self):
        m = self.members([
            "e99_0001\tA~c1|provirus_1_40000\tA_bin1\tA\tc1\t1\t40000\t40000\tEnterococcus faecalis\tyes\n",
            "e99_0002\tB~c1|provirus_1_16000\tB_bin1\tB\tc1\t1\t16000\t16000\tEnterococcus faecalis\tyes\n",
        ])
        a = self.skani([
            "f\tf\t97.4\t37.0\t99.3\tA~c1|provirus_1_40000\tB~c1|provirus_1_16000\n",
        ])
        groups, summary = self.merge(m, a)
        self.assertEqual(len({r["locus"] for r in groups}), 1)
        self.assertEqual(summary[0]["n_elements"], "2")
        self.assertIn("mosaic", summary[0]["evidence"])
        # The point of the step: prevalence over the locus exceeds any single element's.
        self.assertEqual(summary[0]["n_samples_union"], "2")
        self.assertEqual(summary[0]["max_n_samples_single"], "1")

    def test_identity_inside_species_but_no_shared_segment_stays_apart(self):
        m = self.members([
            "e99_0001\tA~c1|provirus_1_40000\tA_bin1\tA\tc1\t1\t40000\t40000\tEnterococcus faecalis\tyes\n",
            "e99_0002\tB~c1|provirus_1_16000\tB_bin1\tB\tc1\t1\t16000\t16000\tEnterococcus faecalis\tyes\n",
        ])
        a = self.skani([
            "f\tf\t97.4\t5.0\t8.0\tA~c1|provirus_1_40000\tB~c1|provirus_1_16000\n",
        ])
        groups, _ = self.merge(m, a)
        self.assertEqual(len({r["locus"] for r in groups}), 2)

    def test_different_host_species_blocks_a_mosaic_merge(self):
        # A conserved module shared between two host genera is not a shared locus.
        m = self.members([
            "e99_0001\tA~c1|provirus_1_40000\tA_bin1\tA\tc1\t1\t40000\t40000\tEnterococcus faecalis\tyes\n",
            "e99_0002\tB~c1|provirus_1_16000\tB_bin1\tB\tc1\t1\t16000\t16000\tStaphylococcus epidermidis\tyes\n",
        ])
        a = self.skani([
            "f\tf\t97.4\t37.0\t99.3\tA~c1|provirus_1_40000\tB~c1|provirus_1_16000\n",
        ])
        groups, _ = self.merge(m, a)
        self.assertEqual(len({r["locus"] for r in groups}), 2)

    def test_overlap_in_one_genome_merges_without_any_sequence_comparison(self):
        m = self.members([
            "e99_0001\tA~c1|provirus_1000_5000\tA_bin1\tA\tc1\t1000\t5000\t4001\tEnterococcus faecalis\tyes\n",
            "e99_0002\tA~c1|provirus_4000_9000\tA_bin1\tA\tc1\t4000\t9000\t5001\tEnterococcus faecalis\tyes\n",
        ])
        a = self.skani([])
        groups, summary = self.merge(m, a)
        self.assertEqual(len({r["locus"] for r in groups}), 1)
        self.assertIn("co-location", summary[0]["evidence"])

    def test_adjacent_but_not_overlapping_stays_apart(self):
        m = self.members([
            "e99_0001\tA~c1|provirus_1000_5000\tA_bin1\tA\tc1\t1000\t5000\t4001\tEnterococcus faecalis\tyes\n",
            "e99_0002\tA~c1|provirus_5001_9000\tA_bin1\tA\tc1\t5001\t9000\t4000\tEnterococcus faecalis\tyes\n",
        ])
        groups, _ = self.merge(m, self.skani([]))
        self.assertEqual(len({r["locus"] for r in groups}), 2)


class Machinery(unittest.TestCase):
    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())
        self.members = write(self.tmp / "m.tsv",
            "element\tseq_name\tbin\tsample\tcontig\tstart\tend\tlength_bp\thost_species\tis_representative\n"
            "e99_0001\tA~c1|provirus_1_100\tA_bin1\tA\tc1\t1\t100\t100\tEnterococcus faecalis\tyes\n"
            "e99_0002\tB~c1|provirus_1_100\tB_bin1\tB\tc1\t1\t100\t100\tEnterococcus faecalis\tyes\n"
            "e99_0003\tC~c1|provirus_1_100\tC_bin1\tC\tc1\t1\t100\t100\tEnterococcus faecalis\tyes\n")

    def pharokka(self, rows):
        return write(self.tmp / "p.tsv",
                     "contig\tannot\tcategory\n" + "".join(rows))

    def tiers(self, pharokka, domtbl=None):
        out = self.tmp / "o.tsv"
        args = ["--members", self.members, "--pharokka", pharokka, "--out", out]
        if domtbl:
            args += ["--domtbl", domtbl]
        run("element_machinery.py", *args)
        return {r["element"]: r for r in tsv(out)}

    def test_three_tiers(self):
        p = self.pharokka([
            "A~c1|provirus_1_100\tintegrase\tintegration and excision\n",
            "A~c1|provirus_1_100\tlarge terminase subunit\thead and packaging\n",
            "B~c1|provirus_1_100\tintegrase\tintegration and excision\n",
            "C~c1|provirus_1_100\thypothetical protein\tunknown function\n",
        ])
        t = self.tiers(p)
        self.assertEqual(t["e99_0001"]["tier"], "lysogenic")
        self.assertEqual(t["e99_0002"]["tier"], "likely_lysogenic")
        self.assertEqual(t["e99_0003"]["tier"], "cryptic")

    def test_capsid_is_phrogs_major_head_protein_not_the_word_capsid(self):
        # Searching for "capsid" read zero nearly everywhere: PHROGs does not use the word.
        p = self.pharokka([
            "A~c1|provirus_1_100\tintegrase\tintegration and excision\n",
            "A~c1|provirus_1_100\tmajor head protein\thead and packaging\n",
        ])
        t = self.tiers(p)
        self.assertEqual(t["e99_0001"]["capsid"], "1")
        self.assertEqual(t["e99_0001"]["tier"], "lysogenic")

    def test_hmm_hit_rescues_an_integrase_phrogs_did_not_name(self):
        # The case that made this necessary: an element with circular-junction reads was
        # recorded as having no integrase, so the column measured the annotation.
        p = self.pharokka([
            "B~c1|provirus_1_100\thypothetical protein\tunknown function\n",
            "B~c1|provirus_1_100\tlarge terminase subunit\thead and packaging\n",
        ])
        self.assertEqual(self.tiers(p)["e99_0002"]["tier"], "likely_lysogenic")
        dom = write(self.tmp / "d.txt",
                    "# target\tacc\tlen\tquery\n"
                    "B~c1|provirus_1_100_3 - 300 Phage_integrase - 100 1e-30 100.0\n")
        t = self.tiers(p, dom)
        self.assertEqual(t["e99_0002"]["integrase"], "1")
        self.assertEqual(t["e99_0002"]["tier"], "lysogenic")

    def test_counts_are_copies_not_genes(self):
        # Two integrase genes in one copy is still one copy with an integrase; counting genes
        # would make a many-copy element look better equipped for no biological reason.
        p = self.pharokka([
            "A~c1|provirus_1_100\tintegrase\tintegration and excision\n",
            "A~c1|provirus_1_100\ttyrosine integrase\tintegration and excision\n",
        ])
        self.assertEqual(self.tiers(p)["e99_0001"]["integrase"], "1")


if __name__ == "__main__":
    unittest.main()
