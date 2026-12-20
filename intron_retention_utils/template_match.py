#! /usr/bin/env python

import re
import pysam
import parasail

def count_reads(read_file, template_file, min_score, match = 2, mismatch = 2, gap_open = 3, gap_extend = 1):
    """
    Assign each read to the template type with the highest Smith-Waterman score.
    A read is counted only when the highest score is above min_score and no other type has the same score.
    """

    # bases other than ACGT add nothing to the score (the same as the former implementation with libssw)
    matrix = parasail.matrix_create("ACGTN", match, -mismatch)
    for i in range(5):
        matrix.set_value(4, i, 0)
        matrix.set_value(i, 4, 0)

    def clean(seq):
        return re.sub(r'[^ACGT]', 'N', seq.upper())

    templates = [(re.sub(r'_\d+$', '', template.name), clean(template.sequence)) for template in pysam.FastxFile(template_file)]

    type2count = {"splice_junction_positive": 0, "splice_junction_negative": 0,
                  "intron_retention_positive": 0, "intron_retention_negative": 0}
    intron_retention_positive_supporting_reads = []

    for read in pysam.FastxFile(read_file):

        read_seq = clean(read.sequence)
        type2max_score = {ttype: 0 for ttype in type2count}
        for ttype, template_seq in templates:
            score = parasail.sw_striped_16(read_seq, template_seq, gap_open, gap_extend, matrix).score
            if score > type2max_score[ttype]: type2max_score[ttype] = score

        sorted_scores = sorted(type2max_score.items(), key = lambda x: x[1], reverse = True)
        max_type, max_score = sorted_scores[0]
        second_max_score = sorted_scores[1][1]
        if max_score <= min_score or max_score == second_max_score: continue

        type2count[max_type] = type2count[max_type] + 1
        if max_type == "intron_retention_positive":
            intron_retention_positive_supporting_reads.append(read.name)

    return type2count, intron_retention_positive_supporting_reads
