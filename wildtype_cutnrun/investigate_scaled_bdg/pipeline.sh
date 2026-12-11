module load Bioinformatics bamtools/2.5.2-uxnqzbt

bamtools split -in bam.bam -reference
mv full.bam full
mv full.REF_chr10.bam chr10
rm *.bam

module load bedtools2/2.30.0-svcfwbm
bedtools genomecov -bg -split -ibam chr10 > chr10.bdg

# this worked. the time lines was...
# Nov 6 I pushed edits using the paired ends flags in genomecov on 
# Nov 7 I ran the foxp1 pipeline
# Feb 23 I reverted the paired ends flags, citing the same issue in the Mll atac-like pipeline
# conclusion - just rerun the foxp1 pipeline with new code