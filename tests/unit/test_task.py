import shlex
import unittest
from pathlib import Path

from gwflow_hmftools_sage import BamSample, SageReference, sage

REF = SageReference("ref.fa", "ref.fai", "ref.dict", "panel.bed", "high.bed", "hot.vcf")
BUDGET = dict(cores=2, memory="4g", walltime="00:20:00")
DRIVER = dict(driver_panel=Path("drivers.tsv"), gene_data="genes.csv", trans_exon_data="exons.csv")


def build(mode="somatic", **changes):
    args = dict(tumor=BamSample("T", "a.bam", "a.idx"), normal=BamSample("N", "b.bam", "b.idx"),
                reference=REF, resources=BUDGET, image="/test.sif")
    return sage(mode=mode, **(args | changes))


class SageTests(unittest.TestCase):
    def test_driver_panel_stages_only_the_required_reference_files(self):
        for mode in ("somatic", "germline"):
            reference = SageReference("ref.fa", "ref.fai", "ref.dict", high_confidence="high.bed",
                                      hotspots=f"{mode}.vcf.gz", **DRIVER)
            task = build(mode, reference=reference)
            target = task.targets["process"]
            expected = {
                "tumor.bam": "a.bam", "tumor.bam.bai": "a.idx",
                "normal.bam": "b.bam", "normal.bam.bai": "b.idx",
                "reference.fa": "ref.fa", "reference.fa.fai": "ref.fai", "reference.dict": "ref.dict",
                "high_confidence.bed": "high.bed", "hotspots.vcf.gz": f"{mode}.vcf.gz",
                "DriverGenePanel.38.tsv": Path("drivers.tsv"),
                "ensembl_data/ensembl_gene_data.csv": "genes.csv",
                "ensembl_data/ensembl_trans_exon_data.csv": "exons.csv",
            }
            self.assertEqual(target.stage_as, expected)
            self.assertCountEqual(task.inputs, expected.values())
            self.assertCountEqual(target.inputs, expected.values())
            cmd = shlex.split(target.spec)
            self.assertEqual(cmd[cmd.index("-hotspots"):cmd.index("-sequencing_type")], [
                "-hotspots", "hotspots.vcf.gz", "-driver_gene_panel", "DriverGenePanel.38.tsv",
                "-ensembl_data_dir", "ensembl_data", "-high_confidence_bed", "high_confidence.bed",
            ])
            self.assertNotIn("-panel_bed", cmd)
            self.assertEqual(cmd.count("-panel_only"), int(mode == "germline"))
            self.assertEqual(cmd.count("-germline"), int(mode == "germline"))

    def test_reference_requires_one_complete_panel_and_both_mode_inputs(self):
        common = dict(high_confidence="high.bed", hotspots="hot.vcf")
        for field in (*DRIVER, *common):
            for value in (None, "", "   ", Path("."), 42):
                with self.subTest(field=field, value=value), self.assertRaisesRegex(ValueError, field):
                    SageReference("fa", "fai", "dict", **(common | DRIVER | {field: value}))
        with self.assertRaisesRegex(ValueError, "panel"):
            SageReference("fa", "fai", "dict", **common)
        with self.assertRaisesRegex(ValueError, "panel"):
            SageReference("fa", "fai", "dict", panel="", **common)
        for extra in (DRIVER, {"gene_data": "genes"}, {"driver_panel": "drivers"}):
            with self.subTest(extra=extra), self.assertRaisesRegex(ValueError, "panel"):
                SageReference("fa", "fai", "dict", panel="panel.bed", **common, **extra)

    def test_calibration_requires_paired_tables(self):
        tumor = dict(bqr="a", jitter_params="b", ms_table="c")
        normal = dict(bqr="d", jitter_params="e", ms_table="f")
        for mode in ("somatic", "germline"):
            target = build(mode, tumor_redux=tumor, normal_redux=normal).targets["process"]
            self.assertNotIn("-skip_bqr", target.spec)
            self.assertNotIn("-skip_msi_jitter", target.spec)
            self.assertIn("-jitter_bqr_dir redux/", target.spec)
            self.assertTrue(set("abcdef") <= set(target.inputs))
        with self.assertRaisesRegex(ValueError, "ms_table"):
            build(tumor_redux=tumor, normal_redux={"bqr": "d", "jitter_params": "e"})

    def test_paired_calls(self):
        for mode, first, second, count in (("somatic", "T", "N", "1"), ("germline", "N", "T", "0")):
            task = build(mode)
            target = task.targets["process"]
            self.assertCountEqual(target.inputs, ["a.bam", "b.bam", "a.idx", "b.idx", "ref.fa",
                                                   "ref.fai", "ref.dict", "panel.bed", "high.bed", "hot.vcf"])
            cmd = shlex.split(target.spec)
            self.assertEqual(cmd[cmd.index("-panel_bed")+1], "panel.bed")
            self.assertEqual(target.stage_as["panel.bed"], "panel.bed")
            self.assertNotIn("-driver_gene_panel", cmd)
            self.assertNotIn("-ensembl_data_dir", cmd)
            self.assertEqual(cmd[cmd.index("-tumor")+1], first)
            self.assertEqual(cmd[cmd.index("-reference")+1], second)
            self.assertEqual(cmd[cmd.index("-ref_sample_count")+1], count)
            self.assertEqual("-panel_only" in cmd, mode == "germline")
            self.assertEqual("-germline" in cmd, mode == "germline")
            self.assertEqual(set(task.retained), {"vcf", "tbi"})
            self.assertCountEqual(target.outputs, [f"T.sage.{mode}.vcf.gz{s}" for s in ("", ".tbi")])

    def test_invalid_pair_and_mode(self):
        for args in (dict(mode="other"), dict(normal=BamSample("T", "c", "i")),
                     dict(tumor=None), dict(reference=None), dict(image="relative"),
                     dict(tumor=BamSample("X"*250, "a", "i"))):
            with self.subTest(args=args), self.assertRaises((ValueError, TypeError)):
                build(**args)
