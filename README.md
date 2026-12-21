# nTChap
nTChap is a reference-based polyploid phasing algorithm for long reads.

# Installation
### Dependencies:
python >= 3.8  
samtools  
gatk  
bwa mem  

You can now install nTChap:  
```
conda create -n ntchap python==3.8
conda activate ntchap
cd nTChap
pip install .
```

# Usage  
Running nTChap  
```
ntchap --bam BAM/SAM --vcf VCF --reference reference.fasta --output outdir
```
```
required arguments:
  --bam BAM_FILE                             BAM or SAM with long reads.
  --vcf VCF_FILE                             VCF file with variants to be phased.
  --reference REF_FILE, -r REF_FILE          Reference file.
  --output OUTPUT_DIR, -o OUTPUT_DIR         Output folder path.

optional arguments:
  -h, --help                                 show this help message and exit
  -v, --version                              show program's version number and exit

  --threads [THREADS], -t [THREADS]          Maximum number of CPU threads (default: 4).
  --sample OUT_NAME                          Name of sample to phase and the output name (default: phased).
  --maxID [MAX_ID]                           Maximum identity parameter, determines how different two nodes must be to prevent them from merging (default: 0.05).
  --minLen [MIN_LEN]                         Minimum number of reads each clusters must have (default: 0).
  --minOverlap [MIN_OVERLAP]                 Minimum length of overlap between two reads to build an overlap graph (default: 30).
  --minOvl [MIN_OVL]                         Minimum percentage of overlap between two reads that have fewer than MIN_OVERLAP heterozygous SNPs in common (default: 0.3).
  --minOvlLen [MIN_OVL_LEN]                  Minimum number of common heterozygous SNPs between two reads that have fewer than MIN_OVERLAP heterozygous SNPs in common (default: 5).
  --minSim [MIN_SIM]                         Minimum similarity between two reads to build an overlap graph (default: 0.3).
  --use-supplementary [USE_SUPPLEMENTARY]    Use also supplementary alignments (default: ignore supplementary alignments).
  --min_mapq [MIN_MAPQ]                      Minimum mapping quality (default: 20)
```

# Output Results
Two tab-separated value (.tsv) files are in OUTPUT_DIR/Phased:  
+ "*_variants.tsv": predicted haplotype name, chromosome, position, base.  
+ "*_clustered_read_name.tsv": predicted haplotype name, read name.  

# Citation
Yun Gao, Junhai Qi, Ting Yu, Guojun Li. nTChap: an accurate method for polyploid haplotype reconstruction. BMC Genomics, 2026. doi: 10.1186/s12864-025-12440-w.
        
        
        
        

# Any questions
With any questions. Please contact: gaoyun3304@163.com
