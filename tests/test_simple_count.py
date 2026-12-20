#! /usr/bin/env python

import unittest
import os, tempfile, shutil, filecmp
import intron_retention_utils

# hg38 test data created by make_hg38_test_data.py, run with the default settings (hg38, gencode)
class TestSimpleCount(unittest.TestCase):

    def setUp(self):
        self.parser = intron_retention_utils.parser.create_parser()
        self.data_dir = os.path.dirname(os.path.abspath(__file__)) + "/data/hg38"
        self.tmp_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp_dir)


    def test1(self):

        for sample in ["HCC1954_BREAST", "NCIH2009_LUNG", "COLO829_SKIN"]:
            output_file = self.tmp_dir + "/" + sample + ".ir_simple_count.txt"
            args = self.parser.parse_args(["simple_count", self.data_dir + "/" + sample + ".bam", output_file])
            args.func(args)

            self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/" + sample + ".ir_simple_count.txt", shallow=False))


if __name__ == "__main__":
    unittest.main()
