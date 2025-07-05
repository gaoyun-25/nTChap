import os
import sys
import argparse
import subprocess
import time

from . import nTChap_prepare as prepare
from . import nTChap_algorithm as clustering
from .__version__ import __version__

def pipeline(args):
    # Create folder
    all_paths=[]
    out_dir = os.path.join(args.output_dir, args.out_name)
    phased_path = os.path.join(out_dir, "Phased")
    variants_long_read_path = os.path.join(out_dir, "Variants", "Reads")
    variants_path = os.path.join(out_dir, "Variants", "VCF")

    all_paths += [out_dir, phased_path, variants_long_read_path, variants_path]

    for path in all_paths:
        os.makedirs(path, exist_ok=True)

    # reference is indexed
    # if not os.path.isfile(args.ref_file+".fai"):
    #     p=subprocess.run(["samtools","faidx",args.ref_file],stderr=subprocess.PIPE,stdout=subprocess.PIPE, universal_newlines=True)

    # if not os.path.isfile(args.ref_file+".bwt"):
    #     p=subprocess.run(["bwa","index",args.ref_file],stderr=subprocess.PIPE,stdout=subprocess.PIPE, universal_newlines=True)

    if not os.path.isfile(args.ref_file+".dict"):
        p=subprocess.run(["gatk","CreateSequenceDictionary","-R",args.ref_file],stderr=subprocess.PIPE,stdout=subprocess.PIPE, universal_newlines=True)

    # only extract snps
    if "SNPs" in args.vcf_file:
        variants_snp_vcf_file = args.vcf_file
    else:
        variants_snp_vcf_file = os.path.join(variants_path, args.out_name+".SNPs.vcf")
        # gatk SelectVariants only can run with vcf generated with GATK
        p = subprocess.run(["gatk","SelectVariants","-R",args.ref_file,"--variant",args.vcf_file,"-O",variants_snp_vcf_file,"--select-type-to-include","SNP"],stderr=subprocess.PIPE,stdout=subprocess.PIPE,universal_newlines=True)
    if not os.path.isfile(variants_snp_vcf_file):
        variants_snp_vcf_file = args.vcf_file
    # variants_snp_vcf_file = args.vcf_file

    # Extract heterozygous positions from VCF file
    variants_het_snp_vcf_file = os.path.join(variants_path, args.out_name+".hetSNPs.vcf")
    hetSNPS_vcf_write = ""
    firstFormat = True
    with open(variants_snp_vcf_file, "r") as f:
        for line in f:
            if "#" in line:
                hetSNPS_vcf_write += line
            else:
                if firstFormat:
                    # 判断GT在第几个
                    format = line.split("\t")[8].split(":")
                    if "GT" in format:
                        GT_index = format.index("GT")
                        firstFormat = False
                    else:
                        print("GT not found, cannot identify heterozygous SNPs")
                        exit(0)
                GT_base = line.split("\t")[9].split(":")[GT_index]
                nHaplotypes = len(set(GT_base).difference({"|", "/"}))
                if nHaplotypes > 1:
                    hetSNPS_vcf_write += line

    with open(variants_het_snp_vcf_file, "w") as f:
        f.write(hetSNPS_vcf_write)

    hetSNPS_vcf_write = ""

    # Extract heterozygous positions (vcf sam 1-index)
    variants_positions_file = os.path.join(variants_path, args.out_name+".hetSNPs.positions.vcf.tsv")
    prepare.get_variants_positions(variants_het_snp_vcf_file, variants_positions_file)

    # #Reduce long reads to their heterozygous SNPs
    reduced_long_reads_file = os.path.join(variants_long_read_path, args.out_name+".hetPositions.SNPxLongReads.vcf.chr.tsv")
    prepare.reduce_long_reads_to_SNPS(args.bam_file, variants_positions_file, reduced_long_reads_file, args.use_supplementary, args.min_mapq)

    clustering.phasing(reduced_long_reads_file, args.threads, out_dir, args.out_name, args.max_ID, args.min_len, args.min_ovl, args.min_sim, args.min_overlap, args.min_ovl_len)

    return "pipeline 结束"

def _version():
    return __version__

def main():
    parser = argparse.ArgumentParser(prog='ntchap', description='polyploid haplotype phasing')
    parser.add_argument("-v", "--version", action="version", version=_version())

    # required
    parser.add_argument('--bam', required=True, dest='bam_file', help='BAM or SAM with long reads.')
    parser.add_argument('--vcf', required=True, dest='vcf_file', help='VCF file with variants to be phased.')
    parser.add_argument('--reference', '-r', required=True, dest='ref_file', help='Reference file.')
    parser.add_argument('--output', '-o', required=True, dest='output_dir', help='Output folder path.')

    # optional
    parser.add_argument('--threads', '-t', dest='threads', nargs="?", default=4, type=int, help='Maximum number of CPU threads (default: %(default)s).')
    parser.add_argument('--sample', dest='out_name', default='phased', type=str, help='Name of sample to phase and the output name (default: %(default)s).')
    parser.add_argument('--maxID', dest='max_ID', nargs="?", default=0.05, type=float, help='Maximum identity parameter, determines how different two nodes must be to prevent them from merging (default: %(default)s).')
    parser.add_argument('--minLen', dest='min_len', nargs="?", default=0, type=int, help='Minimum number of reads each cluster must have (default: %(default)s).')
    parser.add_argument('--minOverlap', dest='min_overlap', nargs="?", default=30, type=int, help='Minimum length of overlap between two reads to build an overlap graph (default: %(default)s).')
    parser.add_argument('--minOvl', dest='min_ovl', nargs="?", default=0.3, type=float, help='Minimum percentage of overlap between two reads that have fewer than MIN_OVERLAP heterozygous SNPs in common (default: %(default)s).')
    parser.add_argument('--minOvlLen', dest='min_ovl_len', nargs="?", default=5, type=int, help='Minimum number of common heterozygous SNPs between two reads that have fewer than MIN_OVERLAP heterozygous SNPs in common (default: %(default)s).')
    parser.add_argument('--minSim', dest='min_sim', nargs="?", default=0.3, type=float, help='Minimum similarity between two reads to build an overlap graph (default: %(default)s).')
    parser.add_argument('--use-supplementary', dest='use_supplementary', nargs="?", default=False,help='Use also supplementary alignments (default: ignore supplementary alignments).')
    parser.add_argument('--min_mapq', dest='min_mapq', nargs="?", default=20, type=int, help='Minimum mapping quality (default: %(default)s)')

    args = parser.parse_args()

    # run nTChap
    pipeline(args)

if __name__ == "__main__":

    main()
    exit(0)

