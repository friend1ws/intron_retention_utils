#! /usr/bin/env python

from __future__ import print_function
import unittest
import os, gzip, tempfile, shutil
import intron_retention_utils

class TestMergeControl(unittest.TestCase):

    def setUp(self):
        self.parser = intron_retention_utils.parser.create_parser()
        self.data_dir = os.path.dirname(os.path.abspath(__file__)) + "/data/hg38"
        self.tmp_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp_dir)


    def run_merge_control(self, options, answer_file):

        input_list_file = self.tmp_dir + "/ir_simple_count_list.txt"
        with open(input_list_file, 'w') as hout:
            for sample in ["COLO829_SKIN", "HCC1954_BREAST", "NCIH2009_LUNG"]:
                print(self.data_dir + "/" + sample + ".ir_simple_count.txt", file = hout)

        output_file = self.tmp_dir + "/merge_control.bed.gz"
        args = self.parser.parse_args(["merge_control", input_list_file, output_file] + options)
        args.func(args)

        # compare the decompressed content, because the bytes of bgzip output depend on the htslib build
        with gzip.open(output_file, 'rb') as hin1, gzip.open(self.data_dir + "/" + answer_file, 'rb') as hin2:
            self.assertTrue(hin1.read() == hin2.read())


    def test1(self):
        self.run_merge_control([], "merge_control.bed.gz")


    # the last boundary in the sorted order (NOTCH1) passes the threshold only with this option
    def test2(self):
        self.run_merge_control(["--sample_num_thres", "1"], "merge_control.sample_num_thres_1.bed.gz")


if __name__ == "__main__":
    unittest.main()
