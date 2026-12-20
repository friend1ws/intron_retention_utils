# Usage: python make_hg38_sv_test_data.py <HCC1954_BREAST.ir_simple_count.txt> <output.genomonSV.txt>
# Creates synthetic SVs (GenomonSV format) for the associate --sv test from the junctions in a simple_count result,
# because no hg38 SV calls are available for the samples of the hg38 test data.
# associate links an SV to a boundary when a breakpoint is within one of its junctions extended by intron_margin
# (default 10), i.e., junction_start - 9 <= breakpoint <= junction_end + 10.
import sys, csv

input_file, output_file = sys.argv[1:3]
margin = 10

junctions = set()
with open(input_file) as hin:
    for row in csv.DictReader(hin, delimiter = '\t'):
        for junc in row["Junction_List"].split(","):
            chr, pos = junc.split(":")
            start, end = pos.split("-")
            junctions.add((chr, int(start), int(end)))
junctions = sorted(junctions)

def is_covered(chr, pos):
    return any(c == chr and s - margin < pos <= e + margin for c, s, e in junctions)

def mid(junc):
    return (junc[1] + junc[2]) // 2

# junctions within the region of chr22 extracted for the test BAM files (some reads span outside it)
chr22 = [j for j in junctions if j[0] == "chr22" and j[1] >= 24000000 and j[2] <= 25000000]
chr22_long = [j for j in chr22 if j[2] - j[1] >= 2000]
other_long = [j for j in junctions if j[0] != "chr22" and j[2] - j[1] >= 2000]
intergenic = [p for p in range(24000000, 25000000, 1000) if not is_covered("chr22", p)]
# a junction whose start - margin is not covered by any other junction, for checking the edge of intron_margin
edge_junc = [j for j in chr22 if not is_covered("chr22", j[1] - margin)][0]
dup_pair = (chr22_long[1], [j for j in chr22_long if j[1] > chr22_long[1][2]][0])

svs = [
    # deletion within an intron
    ("chr22", chr22_long[0][1] + 500, "+", "chr22", chr22_long[0][2] - 500, "-", "---", "deletion"),
    # tandem duplication between two introns, with an inserted sequence
    ("chr22", mid(dup_pair[0]), "-", "chr22", mid(dup_pair[1]), "+", "ACGT", "tandem_duplication"),
    # translocation between introns of two chromosomes
    (other_long[0][0], mid(other_long[0]), "+", "chr22", mid(chr22_long[-1]), "-", "---", "translocation"),
    # the first breakpoint is intergenic, and the second one is just inside intron_margin
    ("chr22", intergenic[0], "+", "chr22", edge_junc[1] - margin + 1, "+", "---", "inversion"),
    # the second breakpoint is just outside intron_margin, so this SV is not linked to any boundary
    ("chr22", intergenic[1], "-", "chr22", edge_junc[1] - margin, "-", "---", "inversion"),
]

with open(output_file, "w") as hout:
    print("\t".join(["Chr_1", "Pos_1", "Dir_1", "Chr_2", "Pos_2", "Dir_2", "Inserted_Seq", "Variant_Type"]), file = hout)
    for sv in svs:
        print("\t".join([str(x) for x in sv]), file = hout)
