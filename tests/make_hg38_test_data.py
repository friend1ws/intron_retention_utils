# Usage: python make_hg38_test_data.py <cram_dir> <Homo_sapiens_assembly38.fasta> <hg19ToHg38.over.chain.gz> <output_dir>
#   cram_dir: CCLE RNA-seq CRAM files aligned to hg38 by STAR (<cram_dir>/<sample>/*.cram)
# Creates the hg38 input files of the tests: small BAM files, mutation files (annovar format and vcf) and a masked reference genome.
# The synthetic SV file is created by make_hg38_sv_test_data.py from the simple_count result of these data.
# liftOver, bedtools and bgzip have to be in PATH.
import sys, os, glob, zlib, subprocess
import pysam
import annot_utils.boundary

cram_dir, ref_file, chain_file, out_dir = sys.argv[1:5]
cur_dir = os.path.dirname(os.path.abspath(__file__))
hg19_mutation_file = cur_dir + "/data/mutation/CCLE-HCC1954-DNA-08.genomon_mutation.result.txt"
mutation_sample = "HCC1954_BREAST"
samples = ["HCC1954_BREAST", "NCIH2009_LUNG", "COLO829_SKIN"]
region_chr, region_start, region_end = "chr22", 24000000, 25000000
tmp_dir = out_dir + "/tmp"
os.makedirs(tmp_dir, exist_ok = True)

def cram_file(sample):
    return glob.glob(cram_dir + "/" + sample + "/*.cram")[0]

fasta = pysam.FastaFile(ref_file)


# 1. lift over the HCC1954 mutations (hg19, annovar format) to hg38
with open(hg19_mutation_file) as hin, open(tmp_dir + "/mutation.hg19.bed", "w") as hout:
    for line in hin:
        F = line.rstrip("\n").split("\t")
        if F[0].startswith("#") or F[0] == "Chr": continue
        print("\t".join(["chr" + F[0], str(int(F[1]) - 1), F[2], F[3] + "," + F[4]]), file = hout)

subprocess.check_call(["liftOver", tmp_dir + "/mutation.hg19.bed", chain_file,
                       tmp_dir + "/mutation.hg38.bed", tmp_dir + "/mutation.unmapped.bed"])

mutations = []
with open(tmp_dir + "/mutation.hg38.bed") as hin:
    for line in hin:
        chr, start, end, alleles = line.rstrip("\n").split("\t")
        ref, alt = alleles.split(",")
        # the reference bases sometimes differ between hg19 and hg38
        if ref != "-" and fasta.fetch(chr, int(start), int(end)).upper() != ref.upper(): continue
        mutations.append((chr, int(start), int(end), ref, alt))


# 2. keep the mutations on splicing motifs (the default sizes of allele_count) covered by a moderate number of reads
annot_utils.boundary.make_boundary_info(tmp_dir + "/motif.bed.gz", "hg38", False, "3,6", "6,1")

with open(tmp_dir + "/mutation.hg38.sorted.bed", "w") as hout:
    for chr, start, end, ref, alt in sorted(mutations):
        print("\t".join([chr, str(start), str(end), ref, alt]), file = hout)

with open(tmp_dir + "/mutation.motif.bed", "w") as hout:
    subprocess.check_call(["bedtools", "intersect", "-a", tmp_dir + "/mutation.hg38.sorted.bed",
                           "-b", tmp_dir + "/motif.bed.gz", "-wa", "-wb"], stdout = hout)

cram = pysam.AlignmentFile(cram_file(mutation_sample), reference_filename = ref_file)
selected_mutations, motifs = set(), []
with open(tmp_dir + "/mutation.motif.bed") as hin:
    for line in hin:
        F = line.rstrip("\n").split("\t")
        read_num = cram.count(F[5], int(F[6]), int(F[7]))
        if read_num < 30 or read_num > 400: continue
        selected_mutations.add(tuple(F[0:5]))
        motifs.append((F[5], int(F[6]), int(F[7]), F[11]))

with open(out_dir + "/" + mutation_sample + ".mutation.txt", "w") as hout:
    print("\t".join(["Chr", "Start", "End", "Ref", "Alt"]), file = hout)
    for chr, start, end, ref, alt in sorted(selected_mutations, key = lambda x: (x[0], int(x[1]))):
        print("\t".join([chr, str(int(start) + 1), end, ref, alt]), file = hout)

# the same mutations in vcf, with the same indel representation as mutation.anno2vcf
with open(out_dir + "/" + mutation_sample + ".mutation.vcf", "w") as hout:
    print("##fileformat=VCFv4.1", file = hout)
    print("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]), file = hout)
    for chr, start, end, ref, alt in sorted(selected_mutations, key = lambda x: (x[0], int(x[1]))):
        pos = int(start) + 1
        if ref == "-":
            base = fasta.fetch(chr, pos - 1, pos)
            ref, alt = base, base + alt
        elif alt == "-":
            pos = pos - 1
            base = fasta.fetch(chr, pos - 1, pos)
            ref, alt = base + ref, base
        print("\t".join([chr, str(pos), ".", ref, alt, "60", "PASS", "SOMATIC"]), file = hout)


# 3. BAM files: 20% of the read pairs in a 1Mb region of chr22, and all the reads around the selected motifs
def write_bam(sample, output_file, with_motifs):

    cram = pysam.AlignmentFile(cram_file(sample), reference_filename = ref_file)
    # @PG and @CO have the paths of the original environment
    header = cram.header.to_dict()
    header.pop("PG", None)
    header.pop("CO", None)

    reads = {}
    for read in cram.fetch(region_chr, region_start, region_end):
        if zlib.crc32(read.query_name.encode()) % 5 != 0: continue
        reads[(read.query_name, read.flag, read.reference_start)] = read
    if with_motifs:
        for chr, start, end, junc_list in motifs:
            for read in cram.fetch(chr, start - 100, end + 100):
                reads[(read.query_name, read.flag, read.reference_start)] = read

    with pysam.AlignmentFile(tmp_dir + "/unsorted.bam", "wb", header = header) as hout:
        for read in reads.values():
            hout.write(read)
    # without @PG, so that the BAM files do not depend on where this script is run
    pysam.sort("--no-PG", "-o", output_file, tmp_dir + "/unsorted.bam")
    pysam.index(output_file)

for sample in samples:
    write_bam(sample, out_dir + "/" + sample + ".bam", sample == mutation_sample)


# 4. reference genome masked with N except around the selected motifs and their splicing junctions,
#    so that allele_count can be tested without downloading the whole genome
margin = 1000
chr2windows = {}
for chr, start, end, junc_list in motifs:
    chr2windows.setdefault(chr, []).append((start - margin, end + margin))
    for junc in junc_list.split(","):
        junc_start, junc_end = [int(x) for x in junc.split(":")[1].split("-")]
        chr2windows[chr].append((junc_start - margin, junc_start + margin))
        chr2windows[chr].append((junc_end - margin, junc_end + margin))

with open(tmp_dir + "/reference.fa", "w") as hout:
    for chr in fasta.references:
        if chr not in chr2windows: continue
        seq = bytearray(b"N" * fasta.get_reference_length(chr))
        for start, end in chr2windows[chr]:
            seq[start:end] = fasta.fetch(chr, start, end).encode()
        print(">" + chr, file = hout)
        for i in range(0, len(seq), 60):
            print(seq[i:(i + 60)].decode(), file = hout)

with open(out_dir + "/reference.masked.fa.gz", "wb") as hout:
    subprocess.check_call(["bgzip", "-c", "-l", "9", tmp_dir + "/reference.fa"], stdout = hout)
pysam.faidx(out_dir + "/reference.masked.fa.gz")

subprocess.check_call(["rm", "-rf", tmp_dir])
