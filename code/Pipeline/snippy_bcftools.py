import subprocess
import argparse

def snippy_bcftools():

    parser = argparse.ArgumentParser(description='Map Illumina reads and call two variant callers, snippy and bcftools') #Defines the inputs, Reference and two fastq files
    parser.add_argument('ref', help='Reference Genome')
    parser.add_argument('fq1', help='First fastq file')
    parser.add_argument('fq2', nargs='?',default=None,help='Second fastq file')
    args = parser.parse_args()

    bam_output = args.ref.replace('.fasta', '_part2_mapped_reads.bam') #Used for naming output files based on input reference
    bcftools_output = args.ref.replace('.fasta', '_part2_bcftools_variants.vcf')
    snippy_directory = args.ref.replace('.fasta', '_part2_snippy')
    snippy_prefix = args.ref.replace('.fasta', '_part2_snippy')

    if args.fq2 is None: #Allows for single-end reads analysis
        
        mapping = subprocess.Popen(
        ['minimap2', '-a', '-x', 'sr', '-R',f'@RG\\tID:{snippy_prefix}\\tSM:{snippy_prefix}', args.ref, args.fq1],
        stdout = subprocess.PIPE,
    ) #Map single-end reads to reference
        
    else:
        mapping = subprocess.Popen(
        ['minimap2', '-a', '-x', 'sr', '-R',f'@RG\\tID:{snippy_prefix}\\tSM:{snippy_prefix}', args.ref, args.fq1, args.fq2],
        stdout = subprocess.PIPE,
    ) #Map paired-end reads to reference
    

    samtools_1 = subprocess.Popen(
        ['samtools','view','-h','-F','0x900'],
        stdin = mapping.stdout,
        stdout = subprocess.PIPE,
    ) #Takes piped output from mapping (minimap 2) and runs samtools

    samtools_2 = subprocess.run(
        ['samtools','sort','-O','bam', '-o', bam_output],
        stdin = samtools_1.stdout
    ) #Takes piped output from samtools_1, run samtools to sort and saves output to a BAM file

    mapping.wait() #Waits for mapping and alignment to happen before proceding
    samtools_1.wait()
    
    subprocess.run(
        ['samtools', 'index', bam_output],
        check = True
    ) #Index BAM file

    subprocess.run(
        ['samtools', 'faidx', args.ref],
        check = True
    ) #Index the reference fasta file
    

    bcftools_1 = subprocess.Popen(
        ['bcftools','mpileup','-Ou','-f', args.ref, bam_output],
        stdout = subprocess.PIPE
    ) #Takes mapped sequence reads and creates a pileup

    bcftools_2 = subprocess.run(
        ['bcftools','call','-vc','-Ov','-o', bcftools_output],
        stdin = bcftools_1.stdout
    ) #Run bcftools variant caller 

    snippy_1 = subprocess.run(
        ['snippy','--ref',args.ref, '--bam',bam_output, '--outdir',snippy_directory, '--prefix', snippy_prefix, '--rgid', snippy_prefix, '--basequal','0', '--force'], check=True
    ) #Run snippy variant caller, basequal is 0 to allow analysis of simulated reads

    bcftools_1.wait()


    bcftools_vcf = set() #Stores variants detected by bcftools

    with open(bcftools_output) as f:
        for line in f:
            if line.startswith('#'): #Reads the column headers
                continue
            columns = line.strip().split('\t') #Seperate each column
            position = int(columns[1]) #Extarcts the genome position, ref and alt columns
            ref = columns[3]
            alt = columns[4]

            bcftools_vcf.add((position,ref,alt)) #Stores these columns


    snippy_vcf = set() #Stores avriants detected by snippy

    with open(f'{snippy_directory}/{snippy_prefix}.vcf') as f:
        for line in f:
            if line.startswith('#'):
                continue
            columns = line.strip().split('\t')
            position = int(columns[1])
            ref = columns[3]
            alt = columns[4]

            snippy_vcf.add((position,ref,alt))


    combined_variants = bcftools_vcf | snippy_vcf #All variants
    shared_variants = bcftools_vcf &  snippy_vcf #Variants detected by both
    bcftools_variants = bcftools_vcf -  snippy_vcf #Variants detected by bcftools only
    snippy_variants = snippy_vcf - bcftools_vcf #Variants detected by snippy only

    combined_vcf = args.ref.replace('.fasta','_combined.vcf')

    with open(combined_vcf, 'w') as f:
        f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tTRUST\n') #Column headings plus Trust score column

        for variant in sorted(combined_variants): 
            position, ref, alt = variant
            if variant in shared_variants: #Gives trust score of 2 if detected by both callers
                trust = '2 - BOTH'
            elif variant in bcftools_variants: #Trust score of 1 if only detected by one caller
                trust = '1 - BCFTOOLS ONLY'
            else: #Trust score of 1 if only detected by one caller
                trust = '1 - SNIPPY ONLY'
            f.write(f'.\t{position}\t.\t{ref}\t{alt}\t.\t.\t.\t{trust}\n')
            

    
if __name__ == '__main__':
    snippy_bcftools()
    

    

    

    