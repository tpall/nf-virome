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


class AttCore(unittest.TestCase):
    """A planted core has to come back with the right length, sequence and offsets."""

    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())

    def build(self, core, left_gap=0, right_gap=0, element_len=2000, flank=3000):
        """host + attL[core] + element + attR[core] + host, with the element edges optionally
        called inside the true boundary by left_gap / right_gap bp."""
        import random
        random.seed(11)
        rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))
        host_l, host_r, element = rnd(flank), rnd(flank), rnd(element_len)
        seq = host_l + core + element + core + host_r
        # true boundaries, 1-based inclusive, of core-to-core inclusive
        true_start = flank + 1
        true_end = flank + len(core) + element_len + len(core)
        start = true_start + left_gap
        end = true_end - right_gap
        fa = self.tmp / "g.fna"
        with open(fa, "w") as fh:
            fh.write(">b1~k141_1\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i + 70] + "\n")
        mem = write(self.tmp / "m.tsv",
            "element\tseq_name\tbin\tsample\tcontig\tstart\tend\tlength_bp\thost_species\tis_representative\n"
            "e99_0001\tb1~k141_1|provirus_%d_%d\tb1\tA\tk141_1\t%d\t%d\t%d\tEnterococcus faecalis\tyes\n"
            % (start, end, start, end, end - start + 1))
        return mem, str(fa)

    def att(self, mem, fa, window=1200, floor=13):
        c, su = self.tmp / "c.tsv", self.tmp / "s.tsv"
        run("att_core.py", "--members", mem, "--genomes", fa, "--window", window,
            "--chance-floor", floor, "--out-candidates", c, "--out-summary", su)
        return tsv(c), tsv(su)

    def test_recovers_a_planted_core(self):
        core = "TTCTGTAGCGGAATTGAAC"          # 19 bp, the length measured on a real element
        mem, fa = self.build(core)
        cand, summary = self.att(mem, fa)
        self.assertEqual(summary[0]["core"], core)
        self.assertEqual(summary[0]["core_len"], "19")
        self.assertEqual(summary[0]["above_chance_floor"], "yes")
        best = [c for c in cand if c["core"] == core][0]
        # The called edges are the true ones here. attL starts exactly at the element start,
        # and attR starts one core length before the element end, since the element span runs
        # core to core inclusive. That is the offset convention the table reports.
        self.assertEqual(best["offset_from_start"], "0")
        self.assertEqual(best["offset_from_end"], "-%d" % len(core))

    def test_window_has_to_reach_a_boundary_called_inside_the_element(self):
        # The reason the window is 1200 and not 600: a called start 1,002 bp inside the element
        # puts the core outside a 600 bp window, and the core is then simply not found.
        core = "TTCTGTAGCGGAATTGAAC"
        # A long element, so the two windows cannot overlap at either setting and the only
        # thing being tested is reach.
        mem, fa = self.build(core, left_gap=1002, right_gap=1002, element_len=8000)
        _, narrow = self.att(mem, fa, window=600)
        self.assertNotEqual(narrow[0]["core"], core)
        _, wide = self.att(mem, fa, window=1200)
        self.assertEqual(wide[0]["core"], core)
        self.assertEqual(wide[0]["copies_agreeing"], "1")

    def test_short_element_does_not_match_its_own_middle(self):
        # Windows wider than half the element would put the element's middle in both, and the
        # overlap is identical to itself: the search then reports the element as a core.
        core = "TTCTGTAGCGGAATTGAAC"
        mem, fa = self.build(core, element_len=1500)
        _, summary = self.att(mem, fa, window=1200)
        self.assertEqual(summary[0]["core"], core)

    def test_chance_level_repeat_is_flagged_not_dropped(self):
        # An element whose only repeat is chance-level is a different statement from an element
        # nothing was searched for, so the row stays with above_chance_floor = no.
        mem, fa = self.build("ACGTACGTAC")       # 10 bp, inside the 8-12 bp chance band
        cand, summary = self.att(mem, fa)
        self.assertEqual(summary[0]["above_chance_floor"], "no")
        self.assertTrue(len(cand) >= 1)
        self.assertEqual(summary[0]["copies_searched"], "1")

    def test_copy_with_no_genome_sequence_is_counted_not_silently_dropped(self):
        core = "TTCTGTAGCGGAATTGAAC"
        mem, fa = self.build(core)
        mem2 = write(self.tmp / "m2.tsv", pathlib.Path(mem).read_text() +
            "e99_0002\tzz~k141_9|provirus_1_100\tzz\tZ\tk141_9\t1\t100\t100\t\tyes\n")
        _, summary = self.att(mem2, fa)
        row = [r for r in summary if r["element"] == "e99_0002"][0]
        self.assertEqual(row["copies"], "1")
        self.assertEqual(row["copies_searched"], "0")
        self.assertEqual(row["above_chance_floor"], "no")


class Flanks(unittest.TestCase):
    """The query has to be host sequence, and how much of it there was has to be visible."""

    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())
        import random
        random.seed(5)
        rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))
        self.core = "TTCTGTAGCGGAATTGAAC"
        self.host_l, self.host_r = rnd(4000), rnd(4000)
        self.element = rnd(6000)
        seq = self.host_l + self.core + self.element + self.core + self.host_r
        self.seq = seq
        self.true_start = len(self.host_l) + 1                  # 1-based, at attL
        self.true_end = len(self.host_l) + len(self.core) * 2 + len(self.element)
        self.fa = self.tmp / "g.fna"
        with open(self.fa, "w") as fh:
            fh.write(">b1~k141_1\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i + 70] + "\n")

    def members(self, start, end, contig="k141_1", bin_="b1"):
        return write(self.tmp / "m.tsv",
            "element\tseq_name\tbin\tsample\tcontig\tstart\tend\tlength_bp\thost_species\tis_representative\n"
            "e99_0001\t%s~%s|provirus_%d_%d\t%s\tA\t%s\t%d\t%d\t%d\tEnterococcus faecalis\tyes\n"
            % (bin_, contig, start, end, bin_, contig, start, end, end - start + 1))

    def extract(self, mem, att=None, flank_bp=2000, min_flank=300):
        t = self.tmp / "ft.tsv"
        args = ["--members", mem, "--genomes", self.fa, "--flank-bp", flank_bp,
                "--min-flank-bp", min_flank, "--outdir", self.tmp / "fl", "--out-table", t]
        if att:
            args += ["--att-cores", att[0], "--att-candidates", att[1]]
        run("extract_flanks.py", *args)
        fna = (self.tmp / "fl" / "Enterococcus_faecalis.fna")
        recs = {}
        if fna.exists():
            name = None
            for line in fna.read_text().splitlines():
                if line.startswith(">"):
                    name = line[1:]
                    recs[name] = ""
                elif name:
                    recs[name] += line
        return tsv(t)[0], recs

    def att_files(self, called_start, called_end):
        """att core tables placing the true boundary where the planted core is."""
        d_start = (self.true_start - 1) - (called_start - 1)
        d_end = (len(self.host_l) + len(self.core) + len(self.element)) - called_end
        su = write(self.tmp / "as.tsv",
            "element\tcopies\tcopies_searched\tcore_len\tcore\tcopies_agreeing\tmedian_boundary_error_bp\tabove_chance_floor\n"
            "e99_0001\t1\t1\t%d\t%s\t1\t0\tyes\n" % (len(self.core), self.core))
        ca = write(self.tmp / "ac.tsv",
            "element\tseq_name\tbin\tcontig\telem_start\telem_end\tcore_len\tcore\tleft_copy_pos\tright_copy_pos\toffset_from_start\toffset_from_end\tboundary_error_bp\tabove_chance_floor\n"
            "e99_0001\tb1~k141_1|provirus_%d_%d\tb1\tk141_1\t%d\t%d\t%d\t%s\t0\t0\t%d\t%d\t0\tyes\n"
            % (called_start, called_end, called_start, called_end, len(self.core), self.core,
               d_start, d_end))
        return su, ca

    def test_flank_is_host_sequence_when_the_boundary_is_correct(self):
        mem = self.members(self.true_start, self.true_end)
        row, recs = self.extract(mem)
        self.assertEqual(row["flank_from"], "called_boundary")
        self.assertEqual(recs["e99_0001_L"], self.host_l[-2000:])
        self.assertEqual(recs["e99_0001_R"], self.host_r[:2000])

    def test_att_core_moves_the_cut_off_the_called_boundary(self):
        # A called boundary 1,002 bp inside the element would put element sequence in the query,
        # and element sequence selects carriers only -- the one thing the panel must not assume.
        called_start = self.true_start + 1002
        called_end = self.true_end - 1002
        mem = self.members(called_start, called_end)
        naive_row, naive = self.extract(mem)
        self.assertEqual(naive_row["flank_from"], "called_boundary")
        # the naive cut runs 1,002 bp into the element, so the query carries element sequence
        self.assertIn(self.element[:500], naive["e99_0001_L"])
        self.assertIn(self.core, naive["e99_0001_L"])

        fixed_row, fixed = self.extract(mem, att=self.att_files(called_start, called_end))
        self.assertEqual(fixed_row["flank_from"], "att_core")
        self.assertEqual(fixed["e99_0001_L"], self.host_l[-2000:])
        self.assertEqual(fixed["e99_0001_R"], self.host_r[:2000])

    def test_truncated_flank_is_reported_not_hidden(self):
        # 548 of 922 copies in one cohort sat within 1,200 bp of a contig edge. A short flank
        # has to read as a short flank.
        mem = self.members(201, self.true_end)       # only 200 bp of host on the left
        row, recs = self.extract(mem, min_flank=300)
        self.assertEqual(row["left_bp"], "200")
        self.assertEqual(row["both_usable"], "no")
        self.assertNotIn("e99_0001_L", recs)         # too little to select on
        self.assertIn("e99_0001_R", recs)


class SelectReferences(unittest.TestCase):
    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())
        self.flank = write(self.tmp / "ft.tsv",
            "element\tspecies\tseq_name\tbin\tcontig\tflank_from\tcore_len\tleft_bp\tright_bp\tboth_usable\n"
            "e99_0001\tEnterococcus faecalis\tx\tb1\tc1\tatt_core\t19\t2000\t2000\tyes\n")

    def hits(self, lines, species="Enterococcus_faecalis"):
        return write(self.tmp / ("%s.tsv" % species), "".join(lines))

    def hit(self, q, subj, pident, length, qlen=2000):
        return "%s\t%s\t%s\t%d\t%d\t3000000\t1\t%d\t1\t%d\t0.0\t%d\tsome strain\n" % (
            q, subj, pident, length, qlen, length, length, length)

    def select(self, hits, cap=50):
        o, acc = self.tmp / "p.tsv", self.tmp / "a.txt"
        run("select_references.py", "--hits", hits, "--flank-table", self.flank,
            "--max-per-element", cap, "--out", o, "--out-accessions", acc)
        return tsv(o), pathlib.Path(acc).read_text().split()

    def test_one_sided_hit_is_not_a_panel_member(self):
        # With one flank there is no gap, and the gap is what says whether the element is there.
        h = self.hits([self.hit("e99_0001_L", "CP000001.1", "99.9", 2000)])
        panel, acc = self.select(h)
        self.assertEqual(panel[0]["both_flanks"], "no")
        self.assertEqual(panel[0]["selected"], "no")
        self.assertEqual(acc, [])

    def test_both_flanks_selects_and_ranks_on_the_weaker_side(self):
        h = self.hits([
            self.hit("e99_0001_L", "CP000001.1", "100.0", 2000),
            self.hit("e99_0001_R", "CP000001.1", "96.0", 2000),
            self.hit("e99_0001_L", "CP000002.1", "99.0", 2000),
            self.hit("e99_0001_R", "CP000002.1", "99.0", 2000),
        ])
        panel, acc = self.select(h)
        sel = sorted([r for r in panel if r["selected"] == "yes"], key=lambda r: int(r["rank"]))
        # CP000002 comes first: its weaker side is 99.0 against CP000001's 96.0, though
        # CP000001 has a perfect left flank. Averaging would have put CP000001 first.
        self.assertEqual([r["subject"] for r in sel], ["CP000002.1", "CP000001.1"])
        self.assertEqual(sorted(acc), ["CP000001.1", "CP000002.1"])
        self.assertEqual({r["n_candidates"] for r in sel}, {"2"})

    def test_cap_keeps_the_denominator(self):
        lines = []
        for i in range(1, 6):
            lines.append(self.hit("e99_0001_L", "CP00000%d.1" % i, "99.0", 2000))
            lines.append(self.hit("e99_0001_R", "CP00000%d.1" % i, "99.0", 2000))
        panel, acc = self.select(self.hits(lines), cap=2)
        sel = [r for r in panel if r["selected"] == "yes"]
        self.assertEqual(len(sel), 2)
        self.assertEqual({r["n_candidates"] for r in sel}, {"5"})

    def test_cap_spans_the_identity_range_instead_of_its_top(self):
        # Not because close matches are likelier carriers -- measured, they are not -- but
        # because the top of a list where almost everything sits at 100 per cent is a clonal
        # slice rather than a sample of the species. On one real element 172 sequences carried
        # both flanks and nearly all were at 100 per cent.
        lines = []
        for i in range(10):
            pid = "%.1f" % (100.0 - i * 0.4)
            lines.append(self.hit("e99_0001_L", "CP0000%02d.1" % i, pid, 2000))
            lines.append(self.hit("e99_0001_R", "CP0000%02d.1" % i, pid, 2000))
        panel, _ = self.select(self.hits(lines), cap=3)
        sel = sorted([r for r in panel if r["selected"] == "yes"],
                     key=lambda r: int(r["rank"]))
        self.assertEqual([r["identity_rank"] for r in sel], ["1", "5", "10"])
        self.assertEqual([r["min_pident"] for r in sel], ["100.0", "98.4", "96.4"])

    def test_weak_alignment_is_dropped_before_ranking(self):
        h = self.hits([
            self.hit("e99_0001_L", "CP000001.1", "99.0", 2000),
            self.hit("e99_0001_R", "CP000001.1", "99.0", 800),    # 40 % of the flank
        ])
        panel, acc = self.select(h)
        self.assertEqual(panel[0]["both_flanks"], "no")
        self.assertEqual(acc, [])


class ReferenceSites(unittest.TestCase):
    """Occupied or empty, and the gap of an empty site is the rejoined junction."""

    CORE = "AATTTCAGATGGGGAGTGG"

    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())
        self.members = write(self.tmp / "m.tsv",
            "element\tseq_name\tbin\tsample\tcontig\tstart\tend\tlength_bp\thost_species\tis_representative\n"
            "e99_0001\tb1~c1|provirus_1_37207\tb1\tA\tc1\t1\t37207\t37207\tEnterococcus faecalis\tyes\n")
        self.att = write(self.tmp / "a.tsv",
            "element\tcopies\tcopies_searched\tcore_len\tcore\tcopies_agreeing\tmedian_boundary_error_bp\tabove_chance_floor\n"
            "e99_0001\t8\t8\t19\t%s\t4\t436\tyes\n" % self.CORE)

    def panel(self, rows):
        head = ("element\tspecies\tsubject\tsides_hit\tboth_flanks\tmin_pident\tmin_qcov\t"
                "rank\tidentity_rank\tn_candidates\tselected\tleft_sstart\tleft_send\t"
                "right_sstart\tright_send\tstitle\n")
        return write(self.tmp / "p.tsv", head + "".join(rows))

    def row(self, subj, ls, le, rs, re_):
        return ("e99_0001\tEnterococcus faecalis\t%s\tLR\tyes\t99.5\t100.0\t1\t1\t10\tyes\t"
                "%d\t%d\t%d\t%d\tstrain x\n" % (subj, ls, le, rs, re_))

    def windows(self, recs):
        return write(self.tmp / "w.fna", "".join(">%s\n%s\n" % (n, s) for n, s in recs))

    def run_sites(self, panel, windows):
        wt = write(self.tmp / "wt.tsv",
                   "element\tsubject\twindow_start\twindow_stop\twindow_bp\tstatus\n")
        o, su = self.tmp / "s.tsv", self.tmp / "ss.tsv"
        run("reference_sites.py", "--panel", panel, "--windows", windows, "--window-table", wt,
            "--members", self.members, "--att-cores", self.att,
            "--out", o, "--out-summary", su)
        return tsv(o), tsv(su)

    def test_empty_site_carrier_and_other_occupant(self):
        p = self.panel([
            # flanks 19 bp apart: the element is gone and the core is what is left
            self.row("CP000001.1", 1000, 3000, 3020, 5020),
            # flanks one element length apart
            self.row("CP000002.1", 1000, 3000, 40208, 42208),
            # something else holds the site
            self.row("CP000003.1", 1000, 3000, 12000, 14000),
        ])
        import random
        random.seed(3)
        rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))
        # the fetched window starts at 1 here, so window offsets equal subject coordinates
        w = self.windows([("e99_0001|CP000001.1|1-6000",
                           rnd(3000) + self.CORE + rnd(3000))])
        sites, summary = self.run_sites(p, w)
        cls = {r["subject"]: r["class"] for r in sites}
        self.assertEqual(cls["CP000001.1"], "empty_site")
        self.assertEqual(cls["CP000002.1"], "carrier")
        self.assertEqual(cls["CP000003.1"], "other_occupant")
        empty = [r for r in sites if r["class"] == "empty_site"][0]
        self.assertEqual(empty["gap_seq"], self.CORE)
        self.assertEqual(empty["core_in_gap"], "yes")
        self.assertEqual(summary[0]["n_empty_site"], "1")
        self.assertEqual(summary[0]["n_carrier"], "1")
        self.assertEqual(summary[0]["core_confirmed"], "yes")

    def test_opposite_strands_are_rearranged_not_a_gap(self):
        # One flank forward and one reverse: the locus exists but is not collinear with ours, so
        # the distance between them is not a gap and must not be read as one.
        p = self.panel([self.row("CP000004.1", 1000, 3000, 5020, 3020)])
        sites, _ = self.run_sites(p, self.windows([]))
        self.assertEqual(sites[0]["class"], "rearranged")
        self.assertEqual(sites[0]["gap_bp"], "")

    def test_minus_strand_site_is_read_in_the_right_order(self):
        # Both flanks on the minus strand: the right flank comes first along the subject, and the
        # gap is between them all the same.
        p = self.panel([self.row("CP000005.1", 5020, 3020, 3000, 1000)])
        import random
        random.seed(4)
        rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))
        core_rc = self.CORE.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        w = self.windows([("e99_0001|CP000005.1|1-6000", rnd(3000) + core_rc + rnd(3000))])
        sites, _ = self.run_sites(p, w)
        self.assertEqual(sites[0]["class"], "empty_site")
        self.assertEqual(sites[0]["strand"], "same")
        # reported on our own orientation, so it can be compared with the core directly
        self.assertEqual(sites[0]["gap_seq"], self.CORE)
        self.assertEqual(sites[0]["core_in_gap"], "yes")

    def test_gap_without_the_core_is_reported_as_such(self):
        p = self.panel([self.row("CP000006.1", 1000, 3000, 3020, 5020)])
        import random
        random.seed(9)
        rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))
        w = self.windows([("e99_0001|CP000006.1|1-6000", rnd(3000) + "GGGGGGGGGGGGGGGGGGG" + rnd(3000))])
        sites, summary = self.run_sites(p, w)
        self.assertEqual(sites[0]["class"], "empty_site")
        self.assertEqual(sites[0]["core_in_gap"], "no")
        self.assertEqual(summary[0]["core_confirmed"], "no")


class Constructs(unittest.TestCase):
    """The four contigs, and the core counted once in the circle and twice in the element."""

    CORE = "AATTTCAGATGGGGAGTGG"

    def setUp(self):
        import random
        random.seed(21)
        rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))
        self.tmp = pathlib.Path(tempfile.mkdtemp())
        # host | attL core | element body | attR core | host, with room for a host region
        self.body = rnd(8000)
        self.left_host, self.right_host = rnd(3000), rnd(3000)
        self.far_host = rnd(20000)
        contig = (self.left_host + self.CORE + self.body + self.CORE + self.right_host
                  + self.far_host)
        self.contig = contig
        self.start = len(self.left_host) + 1                       # 1-based, first core base
        self.end = len(self.left_host) + len(self.CORE) + len(self.body) + len(self.CORE)
        # wrapped at 60, as a real FASTA is, so the index arithmetic is actually exercised
        self.genomes = write(self.tmp / "g.fna", ">b1~c1\n%s\n" % "\n".join(
            contig[i:i + 60] for i in range(0, len(contig), 60)))
        # the caller's edges are wrong by design: inside the element on the left, past it on the
        # right, which is what the att core snap has to correct
        self.members = write(self.tmp / "m.tsv",
            "element\tseq_name\tbin\tsample\tcontig\tstart\tend\tlength_bp\t"
            "host_species\tis_representative\n"
            "e99_0001\tb1~c1|provirus_%d_%d\tb1\tA\tc1\t%d\t%d\t%d\t"
            "Enterococcus faecalis\tyes\n"
            % (self.start + 74, self.end - 362, self.start + 74, self.end - 362,
               self.end - 362 - self.start - 74 + 1))
        self.att = write(self.tmp / "a.tsv",
            "element\tcopies\tcopies_searched\tcore_len\tcore\tcopies_agreeing\t"
            "median_boundary_error_bp\tabove_chance_floor\n"
            "e99_0001\t1\t1\t19\t%s\t1\t74\tyes\n" % self.CORE)

    def build(self, *extra):
        out, meta = self.tmp / "refs", self.tmp / "cm.tsv"
        run("build_constructs.py", "--genomes", self.genomes, "--members", self.members,
            "--outdir", out, "--meta", meta, *extra)
        seqs = {}
        for f in sorted(out.glob("*.fna")):
            name = None
            for line in open(f):
                if line.startswith(">"):
                    name = line[1:].strip()
                    seqs[name] = ""
                else:
                    seqs[name] += line.strip()
        return seqs, tsv(meta)

    def test_core_snap_and_circle_carries_one_copy(self):
        seqs, meta = self.build("--att-cores", self.att)
        m = meta[0]
        self.assertEqual(m["att_core"], self.CORE)
        self.assertEqual(int(m["core_len"]), 19)
        # the snap moved both edges back onto the cores
        self.assertEqual(int(m["start"]), self.start)
        self.assertEqual(int(m["end"]), self.end)
        self.assertEqual(int(m["called_start"]), self.start + 74)
        self.assertEqual(int(m["called_end"]), self.end - 362)
        # the integrated element holds the core twice
        integrated = seqs["e99_0001|integrated"]
        self.assertEqual(integrated.count(self.CORE), 2)
        # the circle holds it once: joining the element's end to its own start without dropping a
        # copy would put it in twice, a sequence that exists nowhere
        circ = seqs["e99_0001|circular"]
        self.assertEqual(circ.count(self.CORE), 1)
        # and the empty site keeps the single copy the chromosome retains
        self.assertEqual(seqs["e99_0001|empty"].count(self.CORE), 1)
        self.assertEqual(len(seqs["e99_0001|host"]), 5000)

    def test_without_a_core_the_called_edges_are_kept(self):
        seqs, meta = self.build()
        self.assertEqual(meta[0]["att_core"], "")
        self.assertEqual(int(meta[0]["start"]), self.start + 74)
        # no core to drop, so the circle is the element joined end to start
        self.assertIn("e99_0001|circular", seqs)
        self.assertEqual(meta[0]["has_empty"], "yes")

    def test_one_reference_per_element_by_default(self):
        out = self.tmp / "split"
        run("build_constructs.py", "--genomes", self.genomes, "--members", self.members,
            "--outdir", out, "--meta", self.tmp / "s.tsv")
        self.assertEqual([f.name for f in sorted(out.glob("*.fna"))], ["e99_0001.fna"])
        out2 = self.tmp / "comb"
        run("build_constructs.py", "--genomes", self.genomes, "--members", self.members,
            "--outdir", out2, "--meta", self.tmp / "c.tsv", "--combined")
        self.assertEqual([f.name for f in sorted(out2.glob("*.fna"))], ["constructs.fna"])


class ExcisionSummary(unittest.TestCase):
    """One library is not an answer, and a count without element depth is not a count."""

    HEAD = ("library\telement\thost_species\tsource_sample\telement_kb\tflank_l_r\t"
            "core_len\tj_left\tj_right\te_site\tcirc\tH_span\tP_depth\tH_depth\t"
            "f_int\tf_empty\tf_circ\tr_tot\tratio\tnote\n")

    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())

    def row(self, lib, circ, p_depth, note=""):
        return ("%s\te99_0001\tEnterococcus faecalis\tA\t8.0\t2000/2000\t19\t"
                "40\t42\t0\t%s\t50\t%s\t48\t0.820\t0.000\t0.100\t0.900\t0.100\t%s\n"
                % (lib, circ, p_depth, note))

    def summarise(self, rows):
        c = write(self.tmp / "c.tsv", self.HEAD + "".join(rows))
        out = self.tmp / "s.tsv"
        run("excision_summary.py", "--counts", c, "--out", out)
        return tsv(out)[0]

    def test_two_libraries_with_circles_is_yes_one_is_not(self):
        two = self.summarise([self.row("L1", 12, 40), self.row("L2", 3, 38)])
        self.assertEqual(two["excises"], "yes")
        self.assertEqual(two["n_with_circles"], "2")
        one = self.summarise([self.row("L1", 12, 40), self.row("L2", 0, 38)])
        self.assertEqual(one["excises"], "one library only")

    def test_counts_without_element_depth_are_excluded(self):
        rows = [self.row("L1", 34, 0, "NO DEPTH INSIDE THE ELEMENT (P_depth=0): these junction "
                                      "and circle counts are artefacts, not this element"),
                self.row("L2", 0, 38)]
        s = self.summarise(rows)
        self.assertEqual(s["artefact_libraries"], "1")
        self.assertEqual(s["n_measurable"], "1")
        self.assertEqual(s["n_with_circles"], "0")
        self.assertEqual(s["max_circles"], "0")
        self.assertEqual(s["excises"], "no")


class ScreenCollect(unittest.TestCase):
    """Collecting per-run screen tables, and calling carriage on breadth."""

    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())

    def collect(self, breadth_rows, sub_rows=None, min_breadth=50.0):
        bp = write(self.tmp / "a.breadth.tsv",
                   "run\telement\tbreadth_pct\tmean_depth\n"
                   + "".join("\t".join(map(str, r)) + "\n" for r in breadth_rows))
        sp = write(self.tmp / "a.breadth_sub.tsv",
                   "run\telement\tbreadth_pct\tmean_depth\tsub_pairs\tstride\n"
                   + "".join("\t".join(map(str, r)) + "\n" for r in (sub_rows or [])))
        run("screen_collect.py", "--breadth", bp, "--breadth-sub", sp,
            "--min-breadth", min_breadth, "--prefix", self.tmp / "s")

    def test_carriage_called_on_breadth_not_depth(self):
        # A short element with one repeated gene gives high mean depth over little of its
        # length. Breadth says it is not there; depth would have said it was.
        self.collect([("r1", "e1", "9.0", "180.0"), ("r1", "e2", "88.0", "4.0")])
        got = {r["element"]: r["carried"] for r in tsv(self.tmp / "s.breadth.tsv")}
        self.assertEqual(got, {"e1": "no", "e2": "yes"})

    def test_zero_rows_are_kept(self):
        # An element the sample does not carry stays in the table: a zero is a measurement, and
        # dropping it makes absence indistinguishable from an element never tried.
        self.collect([("r1", "e1", "0.0", "0.0")])
        rows = tsv(self.tmp / "s.breadth.tsv")
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["carried"], "no")

    def test_summary_carries_the_denominator(self):
        self.collect(
            [("r1", "e1", "90", "5"), ("r1", "e2", "10", "1"),
             ("r2", "e1", "95", "8"), ("r2", "e2", "70", "3")],
            [("r1", "e1", "55", "2", "1000", "3"), ("r1", "e2", "4", "0.1", "1000", "3"),
             ("r2", "e1", "60", "2", "1000", "3"), ("r2", "e2", "30", "1", "1000", "3")])
        rows = {r["run"]: r for r in tsv(self.tmp / "s.carriage_summary.tsv")}
        self.assertEqual(rows["r1"]["breadth_carried"], "1")
        self.assertEqual(rows["r1"]["breadth_elements_tried"], "2")
        self.assertEqual(rows["r2"]["breadth_carried"], "2")
        # Subsampled breadth is lower at the same carriage, which is why only it may be set
        # beside another cohort.
        self.assertEqual(rows["r2"]["breadth_sub_carried"], "1")

    def test_mismatched_columns_fail_rather_than_merge(self):
        a = write(self.tmp / "a.tsv", "run\telement\tbreadth_pct\tmean_depth\nr1\te1\t90\t5\n")
        b = write(self.tmp / "b.tsv", "run\telement\tbreadth\nr2\te1\t90\n")
        with self.assertRaises(AssertionError):
            run("screen_collect.py", "--breadth", a, b, "--prefix", self.tmp / "s")


if __name__ == "__main__":
    unittest.main()
