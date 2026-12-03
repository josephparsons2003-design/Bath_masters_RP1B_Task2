Simulation:

Mutations:

mutations.py was applied to two genomes, NC_037282.1.fasta and Ecolik12-MG1655.fasta, via command terminal. As Ecolik12-MG1655.fasta is used again in the pipeline, for this exercise it was renamed to Ecolik12-MG1655_simulated.fasta for ease in differentiating them.

The code used was:

python mutations.py EcoliK12-MG1655_simulated.fasta

&

python mutations.py NC_037282.1.fasta

Tests:

To confirm 300 SNPs and 20 Indels were added to the genomes the output files reference_SNP.txt and reference_Indel.txt were analysied using the commands below to measure the length in lines.

wc -l EcoliK12-MG1655_simulated_SNP.txt

wc -l EcoliK12-MG1655_simulated_Indel.txt

wc -l NC_037282.1_SNP.txt

wc -l NC_037282.1_Indel.txt

Counts of 301 for the SNPs text files and 21 for the indel files was the outputs, lining up with the number of expected SNPs and Indels plus a header.

This confirms the mutations are present in there respective text files but not necessarily in the mutated_genome.fasta. To assess whether the indels had been incorporated into the genome a simple calculation was done on the mutated genome fasta, Mutated genome length = Original genome length + Insertion - Deletions. 

Running in command line:

grep -v '^>' EcoliK12-MG1655_simulated.fasta | tr -d '\n' | wc -c

grep -v '^>' NC_037282.1.fasta | tr -d '\n' | wc -c

On the original genomes gave lengths of:

NC_037282.1: 2038340

Ecolik12-MG1655: 4641652


Running:

awk '$2 == "insertion" {sum += length($4)} END {print sum}' EcoliK12-MG1655_simulated_Indel.txt

awk '$2 == "insertion" {sum += length($4)} END {print sum}' NC_037282.1_Indel.txt

and 

awk '$2 == "deletion" {sum += length($3)} END {print sum}' EcoliK12-MG1655_simulated_Indel.txt

awk '$2 == "deletion" {sum += length($3)} END {print sum}' NC_037282.1_Indel.txt

On the Indel text files game the length of the insertions and deletions

NC_037282.1:

Insertion Length: 54 /
Deletion Length: 47

Ecolik12-MG1655:

Insertion Length: 62 /
Deletion Length: 58

Upon doing the above calculation the expected mutated genome lengths are:

NC_037282.1: 2038347

Ecolik12-MG1655: 4641656

Using:

grep -v '^>' reference_mutated.fasta | tr -d '\n' | wc -c

On the mutated genomes gave lengths of:

NC_037282.1: 2038347

Ecolik12-MG1655: 4641656

Matching the expected outcome.

To confirm indels were no longer than 10 base pairs long the Indel.txt files were visually inspected, due to the low number of them present. Upon inspection there is no Indel longer than 10 base pairs aligning with what was expected.

To confirm SNPs are different from the reference, e.g. no A to A mutations, the code below was ran:

awk 'NR > 1 && $2 == $3' NC_037282.1_SNP.txt

awk 'NR > 1 && $2 == $3' EcoliK12-MG1655_simulated_SNP.txt

Producing no outputs showing no SNPs where the reference base is the same as the mutated base.

This testing confirms the indels are within the correct length boundaries and have been incorporated into the new mutated genome. It also confirms all the SNPs are different from the reference base.


Depth:

After producing the two mutated.fasta files, depth.py was used to generate perfect 100 bp reads at 30x depth. This was done with the following code 

python depth.py EcoliK12-MG1655_simulated.fasta

python depth.py NC_037282.1.fasta

This produces the output files reference_mutated_30x_reads.fasta

A couple of key parameters were then tested on these fasta files to confirm the code was succesfull.

Firstly a confirmation of the amount of read generated.

To determine the expected number of reads the calculation genome length multiplied by 30 and then divided by 100 was done giving:

Expected reads:

NC_037282.1: 611505

EcoliK12-MG1655: 1392497

Then as each read has a unique header the number of headers was counted using the code:

grep -c '^>' NC_037282.1_mutated_30x_reads.fasta

grep -c '^>' EcoliK12-MG1655_simulated_mutated_30x_reads.fasta

Giving the observed reads as:

NC_037282.1: 611505

EcoliK12-MG1655: 1392497

As this calculation takes into account the reads being 100 base pairs long the observed matching the excepted also confirms all reads are prefect 100 base pair reads.

Potnetial issue is whilst it does take random reads it doesnt confirm each base is going to have 30 reads, aka one my have 35 and the other 25. Can confirm with mapping (expand more on this)


Mapping:

Once the 30x depth reads were generated they were then mapped to the original reference genome and the variant caller bcftools was used to detect variants using the following code:

minimap2 -a -x sr NC_037282.1.fasta NC_037282.1_mutated_30x_reads.fasta | samtools view -h -F 0x900 - | samtools sort -O bam > NC_037282.1_mapped_reads.bam

bcftools mpileup -Ou -f NC_037282.1.fasta NC_037282.1_mapped_reads.bam | bcftools call -vc -Ov > NC_037282.1_variants.vcf

minimap2 -a -x sr EcoliK12-MG1655_simulated.fasta EcoliK12-MG1655_simulated_mutated_30x_reads.fasta | samtools view -h -F 0x900 - | samtools sort -O bam > EcoliK12-MG1655_simulated_mapped_reads.bam

bcftools mpileup -Ou -f EcoliK12-MG1655_simulated.fasta EcoliK12-MG1655_simulated_mapped_reads.bam | bcftools call -vc -Ov > EcoliK12-MG1655_simulated_variants.vcf

The variants.vcf files were then compared to the Indel.txt and SNP.txt files to determine the precision and recall of bcftools.
Firstly the SNPs were compared. To do this the SNP.txt files and variant.vcf files were converted into text files with the same format using the code:

awk 'NR > 1 {print $1+1, $2, $3}' NC_037282.1_SNP.txt | > NC_037282.1_simulated_snps.txt

awk 'NR > 1 {print $1+1, $2, $3}' EcoliK12-MG1655_simulated_SNP.txt > EcoliK12-MG1655_simulated_snps.txt

This removes the header, adds 1 to the genomic positions as the original dictionary stored the position with a zero based approach, and retains the reference base and alternative base.
The same principle was applied to the VCF files using the code:

bcftools view -v snps -H NC_037282.1_variants.vcf | awk '{print $2, $4, $5}' > NC_037282.1_called_snps.txt

bcftools view -v snps -H EcoliK12-MG1655_simulated_variants.vcf | awk '{print $2, $4, $5}' > EcoliK12-MG1655_simulated_called_snps.txt

resulting in same formatted text files, these files were then sorted alphabetically and compared using the command comm, to detect correctly identified SNPs, missed SNPs and false positive SNPs:

comm -12 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_called_snps.txt) | wc -l

comm -23 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_called_snps.txt) | wc -l

comm -13 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_called_snps.txt) | wc -l

comm -12 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_called_snps.txt) | wc -l

comm -23 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_called_snps.txt) | wc -l

comm -13 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_called_snps.txt) | wc -l

For NC_037282.1 the results were as followed:

Correctly Identified SNPs: 300

Missed SNPs: 0

False Positive SNPs: 3

For EcoliK12-MG1655 the results were:

Correctly Identified SNPs: 294

Missed SNPs: 6

False Positive SNPs: 8

For indels a different approach was used, as there was only 20 expected per mutated genome. The approach used was manual comparison using tview, Indel.txt files and variant.vcf files. To do this the BAM files were first indexed and then tview was ran:

samtools index NC_037282.1_mapped_reads.bam

samtools tview NC_037282.1_mapped_reads.bam NC_037282.1.fasta

samtools index EcoliK12-MG1655_simulated_mapped_reads.bam

samtools tview EcoliK12-MG1655_simulated_mapped_reads.bam EcoliK12-MG1655_simulated.fasta

Each indel position in the respective Indel.txt folder was identified and then viewed using tview to confirm if the correct insertion and deletion was present. 19 of 20 indels were identified in NC_037282.1, with the one missing insertion being present in 10 of the 31 reads mapped at the expected position. This may be down to the relative repetitive region it is located in. The remaining 19 indels were correctly identified as insertion and deletions and there lengths and bases invloved were also called correctly.

Shifting to EcoliK12-MG1655, here all 20 indels were successfully called. In all the called indels in both sequences they were identified at the expected position containing the correct nucleotide sequences.


Pipeline:

After this a pipeline was created snippy_bcftools.py. This pipeline maps reads to a reference genome and runs two variant callers, snippy and bcftools. The outputs of these is combined into a vcf file with a added trust score based on if the variant is detected by one or both callers. Snippy runs with fastq data meaning the pipeline needs a the read data to be in fastq format. 
First the simulated data was converted into a fastq format with the command:

seqtk seq -F 'I' NC_037282.1_mutated_30x_reads.fasta > NC_037282.1_mutated_30x_reads.fastq

seqtk seq -F 'I' EcoliK12-MG1655_simulated_mutated_30x_reads.fasta > EcoliK12-MG1655_simulated_mutated_30x_reads.fastq

This assigns every read a Phred quality score of 40.
After this the new fastq files were then run through the pipeline using the commands:

python snippy_bcftools.py NC_037282.1.fasta NC_037282.1_mutated_30x_reads.fastq

python snippy_bcftools.py EcoliK12-MG1655_simulated.fasta EcoliK12-MG1655_simulated_mutated_30x_reads.fastq

This produces a new snippy directories and BAM files, more importantly it produces VCF files and a combined VCF file with trust scores.

The combined VCF files were then analysed to see if they provided better precision and accuracy than using one alone.

Looking first at NC_037282.1_combined.vcf one of the first places to look is if the missing indel from using bcftools alone was identified this time round and if both callers still identifed the fale positve SNPs. Once again this indel was not identiofed by eithert caller. Both callers infact called all of the variants correctly, looking at the combined vcf file a few positions both callers identifying a variant but outputting it in a different way. After analysing this data it is clear this is not due to different variants being called but difference in the output, to stop this with future code normalisation steps should be taken for both these variant callers. There are a few variants which only bcftools identifies, upon comparison with the indel and snp.txt files these variants are expeceted. This means snippy missed some variants (code to get exact numbers) and called the same false positive SNP bcftools called. This implys the combined vcf is no better than using bcftools alone and using snippy alone is worse.

The same applies for the simulated EcoliK12-MG1655 data, same variants not combining due to the differences in how they are displayed. This data has more missing SNPs than the NC_037282.1 data when ran with just bcftools however using this combined pipeline did not improve thew precison with snippy not calling any of the missed variants and all of the false positve ones. snippy also failed to idenfify one of the indels ligning up with the previous conclusion that the combined vcf is not better than just using bcftools.

Looking at the real EcoliK12-MG1655 data next. The same issues arrise in the combined vcf of each caller callig a 'different' variant at the same position but infact its the same variants just displayed differently. (Does snippy belive these are indels?). With this real data the issue is much worse due to the larger number of differences between the two callers making the combined vcf much harder to understand than just looking at them individually. The real data also appear to emphasise what was seen on the simulated data of bcftools finding many more variants compared to snippy.





