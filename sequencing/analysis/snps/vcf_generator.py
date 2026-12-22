# __author__ = 'veronika'

import plumbum

from misc.utils import unique_file_cm

bcftools = plumbum.local["bcftools"]


def mpileup(sort_bam_file, ref_fasta):
    """
    Per position genotype likelihoods of the aligned reads, as an uncompressed
    VCF. Variants are not called here, see _parse_vcf_file.
    """
    with unique_file_cm(ext='vcf') as vcf_mpileup_file:
        # Replaces "samtools mpileup -uvA -d 10000000 -t DP", which current
        # samtools no longer supports. min-BQ and full-BAQ restore its
        # defaults. Not identical: where both mates of a pair cover a base,
        # newer htslib picks differently which of the two to count.
        bcftools(
            "mpileup",
            "--count-orphans",
            "--max-depth", "10000000",
            "--min-BQ", "13",
            "--full-BAQ",
            "--annotate", "FORMAT/DP",
            "--output-type", "v",
            "--output", vcf_mpileup_file,
            "--fasta-ref", ref_fasta,
            sort_bam_file,
        )
        return vcf_mpileup_file
