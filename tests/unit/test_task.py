import shlex
import unittest

from gwflow_hmftools_sage import BamSample, SageReference, sage

REF = SageReference("ref.fa", "ref.fai", "ref.dict", "panel.bed", "high.bed", "hot.vcf")
BUDGET = dict(cores=2, memory="4g", walltime="00:20:00")


def build(mode="somatic", **changes):
    args = dict(tumor=BamSample("T", "a.bam", "a.idx"), normal=BamSample("N", "b.bam", "b.idx"),
                reference=REF, resources=BUDGET, image="/test.sif")
    return sage(mode=mode, **(args | changes))


class SageTests(unittest.TestCase):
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
