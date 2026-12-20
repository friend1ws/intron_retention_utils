#! /usr/bin/env python

import unittest
import os, tempfile, shutil, filecmp
import intron_retention_utils

# hg38 test data created by make_hg38_test_data.py, run with the default settings (hg38, gencode).
# reference.masked.fa.gz keeps the sequences only around the mutations and their splicing junctions.
class TestAlleleCount(unittest.TestCase):

    def setUp(self):
        self.parser = intron_retention_utils.parser.create_parser()
        self.data_dir = os.path.dirname(os.path.abspath(__file__)) + "/data/hg38"
        self.tmp_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp_dir)


    def test1(self):

        output_file = self.tmp_dir + "/HCC1954_BREAST.ir_allele_count.txt"
        args = self.parser.parse_args(["allele_count", self.data_dir + "/HCC1954_BREAST.bam",
                                       self.data_dir + "/HCC1954_BREAST.mutation.txt", output_file,
                                       "--reference", self.data_dir + "/reference.masked.fa.gz"])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/HCC1954_BREAST.ir_allele_count.txt", shallow=False))


if __name__ == "__main__":
    unittest.main()
