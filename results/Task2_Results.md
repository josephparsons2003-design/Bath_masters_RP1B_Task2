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

Once the 30x depth reads were generated they were then mapped to the original reference genome and the variant caller bcftools was used to detect variants.

minimap2 -a -x sr NC_037282.1.fasta NC_037282.1_mutated_30x_reads.fasta | samtools view -h -F 0x900 - | samtools sort -O bam > NC_037282.1_mapped_reads.bam

bcftools mpileup -Ou -f NC_037282.1.fasta NC_037282.1_mapped_reads.bam | bcftools call -vc -Ov > NC_037282.1_variants.vcf

samtools index NC_037282.1_mapped_reads.bam

samtools tview NC_037282.1_mapped_reads.bam NC_037282.1.fasta



minimap2 -a -x sr EcoliK12-MG1655_simulated.fasta EcoliK12-MG1655_simulated_mutated_30x_reads.fasta | samtools view -h -F 0x900 - | samtools sort -O bam > EcoliK12-MG1655_simulated_mapped_reads.bam

bcftools mpileup -Ou -f EcoliK12-MG1655_simulated.fasta EcoliK12-MG1655_simulated_mapped_reads.bam | bcftools call -vc -Ov > EcoliK12-MG1655_simulated_variants.vcf

samtools index EcoliK12-MG1655_simulated_mapped_reads.bam

samtools tview EcoliK12-MG1655_simulated_mapped_reads.bam EcoliK12-MG1655_simulated.fasta

