#! /usr/bin/env python

import unittest
import os, tempfile, shutil, filecmp
import intron_retention_utils

class TestFilter(unittest.TestCase):

    def setUp(self):
        self.parser = intron_retention_utils.parser.create_parser()
        self.data_dir = os.path.dirname(os.path.abspath(__file__)) + "/data/hg38"
        self.tmp_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp_dir)


    def test1(self):

        output_file = self.tmp_dir + "/HCC1954_BREAST.ir_simple_count.filter.txt"
        args = self.parser.parse_args(["filter", self.data_dir + "/HCC1954_BREAST.ir_simple_count.txt", output_file])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/HCC1954_BREAST.ir_simple_count.filter.txt", shallow=False))


if __name__ == "__main__":
    unittest.main()
