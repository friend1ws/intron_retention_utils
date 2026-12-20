#! /usr/bin/env python

import unittest
import os, tempfile, shutil, filecmp
import intron_retention_utils

# hg38 test data created by make_hg38_test_data.py (mutations) and make_hg38_sv_test_data.py (synthetic SVs)
class TestAssociate(unittest.TestCase):

    def setUp(self):
        self.parser = intron_retention_utils.parser.create_parser()
        self.data_dir = os.path.dirname(os.path.abspath(__file__)) + "/data/hg38"
        self.tmp_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp_dir)


    # annovar format, where the reference genome is used for the indels
    def test1(self):

        output_file = self.tmp_dir + "/HCC1954_BREAST.ir_simple_count.associate.txt"
        args = self.parser.parse_args(["associate", self.data_dir + "/HCC1954_BREAST.ir_simple_count.txt",
                                       self.data_dir + "/HCC1954_BREAST.mutation.txt", output_file,
                                       "--reference", self.data_dir + "/reference.masked.fa.gz"])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/HCC1954_BREAST.ir_simple_count.associate.txt", shallow=False))


    # vcf format, which gives the same result as test1
    def test2(self):

        output_file = self.tmp_dir + "/HCC1954_BREAST.ir_simple_count.associate.txt"
        args = self.parser.parse_args(["associate", self.data_dir + "/HCC1954_BREAST.ir_simple_count.txt",
                                       self.data_dir + "/HCC1954_BREAST.mutation.vcf", output_file])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/HCC1954_BREAST.ir_simple_count.associate.txt", shallow=False))


    def test3(self):

        output_file = self.tmp_dir + "/HCC1954_BREAST.ir_simple_count.associate_sv.txt"
        args = self.parser.parse_args(["associate", "--sv", self.data_dir + "/HCC1954_BREAST.ir_simple_count.txt",
                                       self.data_dir + "/synthetic.genomonSV.txt", output_file])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/HCC1954_BREAST.ir_simple_count.associate_sv.txt", shallow=False))


if __name__ == "__main__":
    unittest.main()
