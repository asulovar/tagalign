#!/usr/bin/env python3
"""Regression tests for TagAlign Python auditors, analysis tools, and cloud safety hooks."""

import gzip
import os
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import analyze_wgs_rescued_variants as rescue
import extract_bubble_locus as bubble


def write_gz(path: Path, text: str) -> None:
    with gzip.open(path, "wt") as fh:
        fh.write(text)


class TestAuditSam(unittest.TestCase):
    def _run_audit(self, sam_text: str, ref_text: str, extra_args=()):
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            sam_p = tdp / "in.sam"
            ref_p = tdp / "ref.fa"
            sam_p.write_text(sam_text)
            ref_p.write_text(ref_text)
            return subprocess.run(
                [sys.executable, str(REPO_ROOT / "bench" / "audit_sam.py"),
                 "--sam", str(sam_p), "--ref", str(ref_p), *extra_args],
                capture_output=True, text=True,
            )

    def test_clean_primary_passes(self):
        res = self._run_audit(
            "@SQ\tSN:chr1\tLN:4\n"
            "r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\tMD:Z:4\n",
            ">chr1\nACGT\n",
            extra_args=("--require-md",),
        )
        self.assertEqual(res.returncode, 0, res.stderr + res.stdout)

    def test_wrong_nm_rejected(self):
        res = self._run_audit(
            "@SQ\tSN:chr1\tLN:4\n"
            "r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACCT\tIIII\tNM:i:0\tMD:Z:4\n",
            ">chr1\nACGT\n",
        )
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("bad_nm=1", res.stdout)

    def test_unknown_rname_rejected_on_single_contig_fasta(self):
        res = self._run_audit(
            "@SQ\tSN:chrUn\tLN:4\n"
            "r1\t0\tchrUn\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n",
            ">chr1\nACGT\n",
        )
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("bad_ref=1", res.stdout)

    def test_supplementary_wrong_nm_and_missing_reciprocal_sa_rejected(self):
        res = self._run_audit(
            "@SQ\tSN:chr1\tLN:8\n"
            "r1\t0\tchr1\t1\t60\t4M4S\t*\t0\t0\tACGTACGT\tIIIIIIII\tNM:i:0\tSA:Z:chr1,5,+,4S4M,60,0;\n"
            "r1\t2048\tchr1\t5\t60\t4S4M\t*\t0\t0\tACGTACCT\tIIIIIIII\tNM:i:0\tSA:Z:chr1,1,+,4M4S,60,0;\n",
            ">chr1\nACGTACGT\n",
        )
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("bad_nm=1", res.stdout)

    def test_secondary_with_star_seq_audited_from_primary(self):
        res = self._run_audit(
            "@SQ\tSN:chr1\tLN:8\n"
            "r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n"
            "r1\t256\tchr1\t5\t0\t4M\t*\t0\t0\t*\t*\tNM:i:0\n",
            ">chr1\nACGTACCT\n",
        )
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("bad_nm=1", res.stdout)

    def test_zero_checked_records_fails_closed(self):
        res = self._run_audit(
            "@SQ\tSN:chr1\tLN:4\n"
            "r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n",
            ">chr1\nACGT\n",
        )
        self.assertNotEqual(res.returncode, 0)


class TestBubbleSelector(unittest.TestCase):
    def test_selects_only_target_contig_and_svtype(self):
        with tempfile.TemporaryDirectory() as td:
            vcf = Path(td) / "calls.vcf.gz"
            write_gz(
                vcf,
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                "chr1\t25544091\tdel1\tACGT\tA\t60\tPASS\tSVTYPE=DEL;SVLEN=-65\tGT\t0/1\n"
                "chr20\t25544091\tins1\tA\t" + ("A" * 66) + "\t60\tPASS\tSVTYPE=INS;SVLEN=65;PRECISE\tGT\t0/1\n",
            )
            call = bubble.extract_sniffles(str(vcf), chrom="chr20", pos_lo=25543500, pos_hi=25544700, svtype="INS")
            self.assertEqual(call["chrom"], "chr20")
            self.assertEqual(call["id"], "ins1")
            self.assertEqual(call["svtype"], "INS")
            self.assertEqual(call["svlen"], 65)

    def test_fails_on_ambiguous_candidates(self):
        with tempfile.TemporaryDirectory() as td:
            vcf = Path(td) / "ambig.vcf.gz"
            write_gz(
                vcf,
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                "chr20\t25544091\tins1\tA\t" + ("A" * 66) + "\t60\tPASS\tSVTYPE=INS;SVLEN=65\tGT\t0/1\n"
                "chr20\t25544100\tins2\tA\t" + ("C" * 70) + "\t60\tPASS\tSVTYPE=INS;SVLEN=69\tGT\t0/1\n",
            )
            with self.assertRaises(ValueError):
                bubble.extract_sniffles(str(vcf), chrom="chr20", pos_lo=25543500, pos_hi=25544700, svtype="INS")


class TestRescueAnalyzer(unittest.TestCase):
    def test_two_distinct_same_pos_same_len_insertions_preserved(self):
        with tempfile.TemporaryDirectory() as td:
            vcf = Path(td) / "tp-base.vcf.gz"
            write_gz(
                vcf,
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
                "chr1\t1000\tid1\tA\tA" + ("C" * 65) + "\t.\tPASS\tSVTYPE=INS;SVLEN=65\tGT\t0|1\n"
                "chr1\t1000\tid2\tA\tA" + ("G" * 65) + "\t.\tPASS\tSVTYPE=INS;SVLEN=65\tGT\t1|0\n",
            )
            d = rescue.parse_truvari_vcf(str(vcf))
            self.assertEqual(len(d), 2)

    def test_insertion_immediately_upstream_of_gene_does_not_overlap(self):
        # Gene occupies 0-based [1000, 2000). A 500 bp INS anchored at 1-based POS=999
        # (REF="A", ref_len=1) occupies 0-based [998, 999) and must NOT overlap [1000, 2000).
        s, e = rescue.sv_ref_interval(999, "INS", ref_len=1, svlen=500)
        self.assertEqual((s, e), (998, 999))
        genes = rescue.IntervalIndex()
        genes.add("chr1", 1000, 2000, "TESTGENE")
        genes.finalize()
        self.assertEqual(genes.query("chr1", s, e), [])
        # Whereas a 500 bp DEL anchored at 1-based POS=999 DOES span [998, 1499) and overlaps.
        ds, de = rescue.sv_ref_interval(999, "DEL", ref_len=501, svlen=500)
        self.assertEqual(genes.query("chr1", ds, de), ["TESTGENE"])


class TestCloudSafetyHook(unittest.TestCase):
    def _run_hook(self, *, script_rc: int, gcs_out: str, include_reads: int,
                  allow_poweroff: int, gcloud_rc: int = 0):
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            stub_bin = tdp / "bin"
            stub_bin.mkdir()
            log_file = tdp / "stub.log"
            for tool, rc in [("gcloud", gcloud_rc), ("sudo", 0)]:
                p = stub_bin / tool
                p.write_text(
                    f"#!/usr/bin/env bash\n"
                    f"echo \"{tool} $*\" >> \"{log_file}\"\n"
                    f"exit {rc}\n"
                )
                p.chmod(p.stat().st_mode | stat.S_IEXEC)

            work = tdp / "work"
            out = work / "benchmarks_wgs_full"
            out.mkdir(parents=True)
            (out / "summary.json").write_text("{}\n")
            (work / "wgs_vcfs.tar.gz").write_bytes(b"vcf")
            (work / "igv_slices.tar.gz").write_bytes(b"igv")

            env = os.environ.copy()
            env["PATH"] = f"{stub_bin}:{env['PATH']}"
            env["TAGALIGN_POWEROFF_DELAY"] = "0"
            cmd = (
                f"source \"{REPO_ROOT}/scripts/cloud_safety_lib.sh\" && "
                f"tagalign_safe_exit_hook {script_rc} TEST \"{work}\" \"{out}\" "
                f"\"{gcs_out}\" {include_reads} {allow_poweroff}"
            )
            res = subprocess.run(["bash", "-c", cmd], env=env, capture_output=True, text=True)
            calls = log_file.read_text().splitlines() if log_file.exists() else []
            return res, calls

    def test_default_no_upload_no_poweroff_preserves_exit_code(self):
        res, calls = self._run_hook(script_rc=42, gcs_out="", include_reads=0, allow_poweroff=0)
        self.assertEqual(res.returncode, 42)
        self.assertEqual(calls, [])

    def test_explicit_gcs_without_include_reads_skips_vcf_and_igv(self):
        res, calls = self._run_hook(script_rc=0, gcs_out="gs://demo/run", include_reads=0, allow_poweroff=0)
        self.assertEqual(res.returncode, 0)
        self.assertTrue(any("wgs_full_benchmarks.tar.gz" in c for c in calls))
        self.assertFalse(any("wgs_vcfs.tar.gz" in c for c in calls))
        self.assertFalse(any("igv_slices.tar.gz" in c for c in calls))
        self.assertFalse(any(c.startswith("sudo ") for c in calls))

    def test_upload_failure_propagates_nonzero_exit(self):
        res, calls = self._run_hook(script_rc=0, gcs_out="gs://demo/run", include_reads=1,
                                    allow_poweroff=0, gcloud_rc=1)
        self.assertNotEqual(res.returncode, 0)
        self.assertTrue(any("wgs_vcfs.tar.gz" in c for c in calls))

    def test_poweroff_only_when_explicitly_opted_in(self):
        res, calls = self._run_hook(script_rc=0, gcs_out="", include_reads=0, allow_poweroff=1)
        self.assertEqual(res.returncode, 0)
        self.assertEqual(calls, ["sudo poweroff"])


if __name__ == "__main__":
    unittest.main()
