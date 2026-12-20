# intron_retention_utils

[![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![test](https://github.com/friend1ws/intron_retention_utils/actions/workflows/test.yml/badge.svg)](https://github.com/friend1ws/intron_retention_utils/actions/workflows/test.yml)

A software for calculating intron retention events genome-wide from RNA sequencing data.

## Dependency

### Python

`pysam>=0.9.0`, [`annot_utils>=0.4.1`](https://github.com/friend1ws/annot_utils), [`parasail`](https://github.com/jeffdaily/parasail-python) packages.

### Software

[bedtools](http://bedtools.readthedocs.io/en/latest/), [htslib](http://www.htslib.org)

## Install 

```
pip install intron_retention_utils
```

Alternatively, you can install from the source code.
```
git clone https://github.com/friend1ws/intron_retention_utils.git
cd intron_retention_utils
pip install .
```

This package is tested on Python 3.11, 3.12, 3.13 and 3.14.

## Commands

### simple_count

Simple intron retention count program.
Calculate the number of reads covering each exon-intron boundary and
putative intron retention reads (reads covering the region extended by `--intron_retention_check_size` on both sides of that boundary).

```
intron_retention_utils simple_count [-h]
                                    [--genome_id {hg19,hg38,mm10}]
                                    [--intron_retention_check_size intron_retention_check_size]
                                    [--mapping_qual_thres mapping_qual_thres]
                                    [--keep_improper_pair] [--pass_bam_filt] [--debug]
                                    sequence.bam output_file
```

#### About result

* **Chr**: chromosome of the exon-intron boundary
* **Boundary_Pos**: coordinate of the exon-intron boundary (the last exonic base)
* **Gene_Symbol**: gene symbol of the GENCODE gene model stored in `annot_utils`
* **Motif_Type**: splicing donor or acceptor
* **Strand**: transcription strand of the gene
* **Junction_List**: canonical splicing junction list from that exon-intron boundary
* **Gene_ID_List**: transcript ID list with that exon-intron boundary
* **Exon_Num_List**: exon numbers for each transcript IDs
* **Edge_Read_Count**: the number of reads covering each exon-intron boundary
* **Intron_Retention_Read_Count**: the number of putative intron retention reads



### allele_count

```
intron_retention_utils allele_count [-h]
                                    --reference reference.fa
                                    [--genome_id {hg19,hg38,mm10}]
                                    [--donor_size donor_size]
                                    [--acceptor_size acceptor_size]
                                    [--template_size template_size]
                                    [--template_score_margin template_score_margin]
                                    [--read_search_margin read_search_margin]
                                    [--debug]
                                    sequence.bam mutation.txt output.txt
```

#### About result

* **Gene_Symbol**: gene symbol
* **Chr_Mut**: chromosome of the mutation
* **Start_Mut**: start coordinate of the mutation
* **End_Mut**: end coordinate of the mutation
* **Ref_Mut**: reference allele of the mutation
* **Alt_Mut**: alternative allele of the mutation
* **Chr_Motif**: chromosome of the splicing motif
* **Start_Motif**: start coordinate of the splicing motif
* **End_Motif**: end coordinate of the splicing motif
* **Type_Motif**: donor or acceptor
* **Strand_Motif**: transcription strand of the gene 
* **Splice_Junction_Negative**: the number of normally spliced reads without the alternative allele
* **Splice_Junction_Positive**: the number of normally spliced reads with the alternative allele
* **Intron_Retention_Negative**: the number of putative intron retention reads without the alternative allele
* **Intron_Retention_Positive**: the number of putative intron retention reads with the alternative allele
* **IR_Positive_Max_Overhang**: the maximum length by which the putative intron retention reads with the alternative allele extend into the intron

### merge_control

Merge the intron retention file of control data (typically) for later filtering.

```
intron_retention_utils merge_control [-h] 
                                     [--ratio_thres RATIO_THRES]
                                     [--sample_num_thres SAMPLE_NUM_THRES]
                                     intron_retention_list.txt
                                     merge_control.bed.gz
```

### filter

Filter out intron retentions that do not satisfy specified conditions
```
intron_retention_utils filter [-h] 
                              [--num_thres NUM_THRES]
                              [--ratio_thres RATIO_THRES]
                              [--pooled_control_file POOLED_CONTROL_FILE]
                              intron_retention.txt output.txt
```

### associate

Associate intron retention counts (typically output of simple_count commands) with mutations
```
intron_retention_utils associate [-h] [--donor_size donor_size]
                                        [--acceptor_size acceptor_size]
                                        [--reference reference.fa] [--sv]
                                        [--intron_margin intron_margin]
                                        [--debug]
                                        intron_retention.txt mutation.txt
                                        output_file
```

#### About result
The following columns are added to the input files:

* **Mutation_Key**: vcf format mutation aggregated by commas
* **Motif_Pos**: coordinate of motif positions
* **Mutation_Type**: `Donor disruption` or `Acceptor disruption`
* **Is_Canonical**: whether the mutation is disrupting canonical splicing motifs (GT-AG) or not (`Canonical` or `Non-canonical`)
* **Intron_Retention_Type**: `Direct impact` or `Opposite side impact`

With `--sv`, the **SV_Key** column (the breakpoints of the SV aggregated by commas) is added instead.

## Changes in v0.7.0

- `annot_utils>=0.4.1` is required.
- The default of `--genome_id` is `hg38` (it was `hg19`), following `annot_utils` v0.4.1.
- Exon-intron boundaries are taken from the GENCODE gene model (it was refGene), following `annot_utils` v0.4.0, so `Gene_ID_List` shows Ensembl transcript IDs (e.g., `ENST00000623236.1_4`).
- `--ratio_thres` of `filter` accepts decimal values (it was parsed as an integer).
- The defaults of `--donor_size` and `--acceptor_size` of `allele_count` are `3,6` and `6,1` (they were `2,6` and `8,1`), the same as `associate`, `junc_utils` and `SAVNet`.
- `associate` processes a mutation file whose name ends with `.vcf` (or `.vcf.gz`) as vcf (it was always processed as annovar format, which gave the same result for usual vcf files).
- `merge_control` outputs the last boundary in the sorted order when it passes the thresholds (it was always dropped).
- `--grc` of `simple_count` and `allele_count`, and `--mutation_format` of `associate` are removed (they had been ignored). Chromosome names and mutation file formats are detected from the input files.
- The last column of `allele_count` is renamed from `IR_Posivite_Max_Overhang` to `IR_Positive_Max_Overhang`.
- `allele_count` and `associate` work with `pysam` 0.24, where `pysam.faidx` no longer returns the sequence.
- `allele_count` uses `parasail` for the Smith-Waterman alignment, so the shared library of [SSW](https://github.com/mengyao/Complete-Striped-Smith-Waterman-Library) (`libssw.so` in `LD_LIBRARY_PATH`) is no longer needed. The alignment scores are the same.
- All the tests use small hg38 data in `tests/data/hg38` and need no download: subsets of CCLE RNA-seq aligned by STAR, mutations lifted over from hg19, and a reference genome masked except around the mutations (`tests/make_hg38_test_data.py`), and synthetic SVs for `associate --sv` (`tests/make_hg38_sv_test_data.py`).
