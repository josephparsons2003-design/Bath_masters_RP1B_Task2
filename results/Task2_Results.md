# Task 2 - Simulation and Pipeline Results and Evaluation:

## Versions

| Software | Version 
|---|---|
| Python | 3.12.3 | 
| Minimap2 | 2.28 | 
| SAMtools | 1.20 | 
| BCFtools | 1.21 | 
| Snippy | 4.6.0 | 
| Seqtk | 1.4 | 

## 1. Simulation

### Mutations:

The Python script mutations.py was applied to two genomes, NC_037282.1.fasta and Ecolik12-MG1655.fasta, to simulate genetic mutations. Because the Ecolik12-MG1655 genome is used again in the real-world data analysis, a copy was renamed Ecolik12-MG1655_simulated.fasta to distinguish the simulated and real datasets.

The purpose of mutations.py was to add 300 SNPs and 20 random insertions or deletions of lengths of 1-10 base pairs.

The code used was:

```bash
python mutations.py EcoliK12-MG1655_simulated.fasta

python mutations.py NC_037282.1.fasta
```

For each genome, a mutated FASTA file and two text files were generated containing SNP and indel information, including genomic positions, nucleotides, and type. 



### Mutation Validation:

To confirm the correct number of mutations were added to the genomes, the number of lines in the output SNP and Indel text files was counted using these commands:

```bash
wc -l EcoliK12-MG1655_simulated_SNP.txt

wc -l EcoliK12-MG1655_simulated_Indel.txt

wc -l NC_037282.1_SNP.txt

wc -l NC_037282.1_Indel.txt
```

The SNP files contained 301 lines, whilst both indel files contained 21 lines. This aligns with the expectation of 300 SNPs and 20 indels plus a header.

This confirmed the expected number of mutations had been recorded, but not whether they had been incorporated into the mutated genome FASTA files.

To do this, indel incorporation was assessed based on the length of the mutated genome using the following equation:

Mutated genome length = Original genome length + Total inserted bases - Total deleted bases

The lengths of the original reference genome bases were calculated with the following commands:

```bash
grep -v '^>' EcoliK12-MG1655_simulated.fasta | tr -d '\n' | wc -c

grep -v '^>' NC_037282.1.fasta | tr -d '\n' | wc -c
```

The grep command removes the FASTA headers, tr removes newline characters, and then the total number of nucleotides is counted with wc -c.

This gave lengths of 2,038,340 bp for NC_037282.1 and 4,641,652 bp for Ecolik12-MG1655.

The total number of bases inserted was then counted from the indel text files:

```bash
awk '$2 == "insertion" {sum += length($4)} END {print sum}' EcoliK12-MG1655_simulated_Indel.txt

awk '$2 == "insertion" {sum += length($4)} END {print sum}' NC_037282.1_Indel.txt
```

And then similarly, the total number of deleted bases is calculated with:

```bash
awk '$2 == "deletion" {sum += length($3)} END {print sum}' EcoliK12-MG1655_simulated_Indel.txt

awk '$2 == "deletion" {sum += length($3)} END {print sum}' NC_037282.1_Indel.txt
```

The results showed EcoliK12-MG1655 had 62 inserted bases and 58 deleted bases, whereas NC_037282.1 had 54 inserted bases and 47 deleted bases.

These values were then used to calculate the expected mutated genome length, giving 4,641,656 bp for EcoliK12-MG1655 and 2,038,347 bp for NC_037282.1. The actual lengths were then calculated using:

```bash
grep -v '^>' NC_037282.1_mutated.fasta | tr -d '\n' | wc -c

grep -v '^>' EcoliK12-MG1655_simulated_mutated.fasta | tr -d '\n' | wc -c
```

For both genomes, the observed lengths matched the expected lengths, showing that the change in genome length was consistent with the added indels.

To confirm indels were no longer than 10 base pairs, the indel text files were visually inspected, given the low number present. Upon inspection, no indels were longer than 10 base pairs, as expected.

Finally, to ensure SNPs were different from the reference, e.g. no A-to-A mutations, the code below was run:

```bash
awk 'NR > 1 && $2 == $3' NC_037282.1_SNP.txt

awk 'NR > 1 && $2 == $3' EcoliK12-MG1655_simulated_SNP.txt
```

These commands ignored the header and compared the reference base with the alternative base. Both sections of code produced no output, confirming that no SNPs had identical reference and alternative nucleotides.

These tests validated that the mutation script generated the expected number of mutations, that these mutations aligned with the brief requirements, and that the change in genome length was consistent with the simulated indels. What was not validated here was the correct incorporation of these mutations at their recorded genomic positions, as well as the incorporation of SNPs. This was because later mapping and variant-calling steps were used to align reads and then identify whether these mutations had been incorporated. One limitation of this validation method, however, is that if not all mutations are detected, it would be unclear whether this is due to poor alignment and variant calling or to missing simulated mutations that were not incorporated into their respective mutated genomes. A potential improvement would be to separately reconstruct the mutated genome from the reference genome; comparison would then determine whether all simulated mutations were successfully added to the new genome without using alignment or variant-calling algorithms.


### Depth:

After adding the genetic mutations, the Python script depth.py was used to generate perfect, single-end reads of 100 bp at an approximate depth of 30x. This script used the mutated FASTA files generated by mutations.py as input:

```bash
python depth.py EcoliK12-MG1655_simulated_mutated.fasta

python depth.py NC_037282.1_mutated.fasta
```

This produced output FASTA files containing the simulated reads and a header for each one.

### Depth Validation:

To determine if the correct number of reads had been generated, first the expected number of reads was calculated with the following equation:

Expected number of reads = (Genome length * Sequence Depth) / Read length

This gave expected reads of 611,505 for NC_037282.1 and 1,392,497 for EcoliK12-MG1655, assuming all reads are 100 bp long and an average sequencing depth of 30x.

To confirm the expected reads matched the observed reads, the number of headers in each FASTA file was counted, as each one represented a single read:

```bash
grep -c '^>' NC_037282.1_mutated_30x_reads.fasta

grep -c '^>' EcoliK12-MG1655_simulated_mutated_30x_reads.fasta
```

For both genomes, the number of reads matched the expected number. To then confirm independently if the length of the reads matched the expected length, the following code was used:

```bash
grep -v '^>' NC_037282.1_mutated_30x_reads.fasta | awk '{print length($0)}' | sort -u

grep -v '^>' EcoliK12-MG1655_simulated_mutated_30x_reads.fasta | awk '{print length($0)}' | sort -u
```

This returned a length of 100 for both, confirming all reads were the correct 100 bp length.

One important potential limitation of this code is the random start points of reads. This was done to simulate real sequencing data, which makes it a 'better' simulation of real data. However, if perfect 30x depth is needed across the entire genome, this code most likely will not achieve it; the random nature will result in genomic positions having coverage higher or lower than the 30x target. Another issue, if the goal is to make the simulation as realistic as possible, is the lack of sequencing errors, paired-end reads, and base quality scores. However, for use as a ground truth to compare two variant callers, it is more than viable.

### Table 1. Validation of simulated genomes

| Measurement | NC_037282.1 | EcoliK12-MG1655 |
|---|---:|---:|
| Original genome length (bp) | 2038340 | 4641652 |
| Simulated SNPs | 300 | 300 |
| Simulated indels | 20 | 20 |
| Inserted bases | 54 | 62 |
| Deleted bases | 47 | 58 |
| Expected mutated length | 2038347 | 4641656 |
| Observed mutated length | 2038347 | 4641656 |
| Expected reads | 611505 | 1392497 |
| Observed reads | 611505 | 1392497 |

### Mapping:

After simulating the reads, the mutated reads were aligned to the original reference genomes using Minimap2. SAMtools was then used to generate sorted BAM files, which BCFtools could then use to identify variants. This was done with the following code:

```bash
minimap2 -a -x sr NC_037282.1.fasta NC_037282.1_mutated_30x_reads.fasta | samtools view -h -F 0x900 - | samtools sort -O bam > NC_037282.1_mapped_reads.bam

bcftools mpileup -Ou -f NC_037282.1.fasta NC_037282.1_mapped_reads.bam | bcftools call -vc -Ov > NC_037282.1_variants.vcf

minimap2 -a -x sr EcoliK12-MG1655_simulated.fasta EcoliK12-MG1655_simulated_mutated_30x_reads.fasta | samtools view -h -F 0x900 - | samtools sort -O bam > EcoliK12-MG1655_simulated_mapped_reads.bam

bcftools mpileup -Ou -f EcoliK12-MG1655_simulated.fasta EcoliK12-MG1655_simulated_mapped_reads.bam | bcftools call -vc -Ov > EcoliK12-MG1655_simulated_variants.vcf
```

The output VCF files were compared against the simulated SNP and indel text files to assess the quality of the called variants.

### BCFtools Evaluation:

To compare the SNP text files and the VCF files, both were converted into new text files with consistent formatting containing position, reference base and alternative base. This made downstream Unix analysis significantly easier.

To do this, the positions in the SNP text files had to be shifted by one, as the mutation script recorded genome positions starting at 0 whereas VCF positions start at 1. This was done with the following code:

```bash
awk 'NR > 1 {print $1+1, $2, $3}' NC_037282.1_SNP.txt > NC_037282.1_simulated_snps.txt

awk 'NR > 1 {print $1+1, $2, $3}' EcoliK12-MG1655_simulated_SNP.txt > EcoliK12-MG1655_simulated_snps.txt
```

After this, the SNP variants were extracted from the VCF files:

```bash
bcftools view -v snps -H NC_037282.1_variants.vcf | awk '{print $2, $4, $5}' > NC_037282.1_called_snps.txt

bcftools view -v snps -H EcoliK12-MG1655_simulated_variants.vcf | awk '{print $2, $4, $5}' > EcoliK12-MG1655_simulated_called_snps.txt
```

The new text files were then compared using the comm command to calculate the number of correctly identified SNPs, any SNPs missed, and any detected SNPs not added by the simulation (False Positive):

```bash
comm -12 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_called_snps.txt) | wc -l

comm -23 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_called_snps.txt) | wc -l

comm -13 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_called_snps.txt) | wc -l

comm -12 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_called_snps.txt) | wc -l

comm -23 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_called_snps.txt) | wc -l

comm -13 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_called_snps.txt) | wc -l
```

For NC_037282.1, the results were 300 correctly identified SNPs, 0 missed SNPs and 3 false positives. EcoliK12-MG1655, on the other hand, had 294 correctly identified SNPs, 6 missed SNPs and 8 false positives. From this data, the precision and recall can be calculated for BCFtools on both genomes with the following calculations:

Recall = (Correct SNPs / (Correct SNPs + Missed SNPs)) * 100

Precision = (Correct SNPs / (Correct SNPs + False Positives)) * 100

This gives 99.01% precision and 100% recall on NC_037282.1 vs 97.35% precision and 98.00% recall on EcoliK12-MG1655. Making for an average precision of 98.18% and an average recall of 99%. This shows BCFtools has very high precision and recall; however, there is variation between the datasets. This variation may be explained by more repetitive regions or poor sequencing coverage.

Because the number of simulated indels was small, manual comparison of the indels using the index text files and VCF files, and alignment with tview, was done. To start, the BAM files generated from SAMtools were indexed:

```bash
samtools index NC_037282.1_mapped_reads.bam

samtools index EcoliK12-MG1655_simulated_mapped_reads.bam
```

The aligned reads were then visualised using:

```bash
samtools tview NC_037282.1_mapped_reads.bam NC_037282.1.fasta

samtools tview EcoliK12-MG1655_simulated_mapped_reads.bam EcoliK12-MG1655_simulated.fasta
```

The position of each indel was then investigated to determine whether the correct insertion or deletion had been identified and whether it matched the correct nucleotide sequence and length.

In NC_037282.1, BCFtools successfully called 19 out of 20 indels, giving a 95% recall rate. Using tview to investigate the position of the unidentified indel, an insertion at position 97063, revealed that 10 of the 31 mapped reads did show the correct insertion; however, this was not enough for BCFtools to call it as a variant. As demonstrated earlier, it is unusual for only 10 of 31 reads to support this insertion, since the reads are simulated with no error. One explanation is that the indel lies in a highly repetitive region, leading to ambiguity about where the read belongs. In the simulated E.coliK12-MG1655 data, all 20 indels were successfully identified; this shows that whilst BCFtools has a lower SNP recall, it demonstrated higher indel recall on this data. Overall, this shows BCFtools' performance on simulated data, but further analysis should compare its performance on much larger, more computationally complex datasets and clarify differences in SNP vs indel recall and precision.

## 2. Pipeline:

### Pipeline Validation

After initial use and analysis of BCFtools on the simulated dataset, a dedicated Python pipeline, snippy_bcftools.py, was developed to automatically map reads to a reference, call variants using two variant callers, and combine the results.

The pipeline aligns sequencing reads with Minimap2, then processes them with SAMtools. The resulting BAM files are then run through the variant callers BCFtools and Snippy. The output VCFs are then combined by position, reference, and alternative bases, and each record is given a trust score based on whether it was identified by both callers or only one. This scoring system was designed to investigate whether combining results from two variant callers increases variant confidence.

The first major roadblock came when trying to run the simulated data generated through this pipeline using FASTA files. The pipeline successfully runs; however, Snippy detects no variants. The solution to this issue appears to be the file format, so the simulation data was converted into FASTQ, giving artificial Phred scores of 40 with the following commands: 

```bash
seqtk seq -F 'I' NC_037282.1_mutated_30x_reads.fasta > NC_037282.1_mutated_30x_reads.fastq

seqtk seq -F 'I' EcoliK12-MG1655_simulated_mutated_30x_reads.fasta > EcoliK12-MG1655_simulated_mutated_30x_reads.fastq
```

This assigns every base a Phred quality score of 40. This high quality score was selected because the data was simulated with no sequencing errors. This change did not alter the nucleotide sequence; it only added base quality scores.

After this, the new simulated FASTQ files were then run through the pipeline using the commands:

```bash
python snippy_bcftools.py NC_037282.1.fasta NC_037282.1_mutated_30x_reads.fastq

python snippy_bcftools.py EcoliK12-MG1655_simulated.fasta EcoliK12-MG1655_simulated_mutated_30x_reads.fastq
```

After conversion to FASTQ, Snippy ran with no issues. 

Due to the conversion to FASTQ format, the decision was made to reassess the performance of BCFtools to see if the quality scores play a role in variant calling. This was done using the following: 

```bash
bcftools view -v snps -H NC_037282.1_part2_bcftools_variants.vcf | awk '{print $2, $4, $5}' > NC_037282.1_part2_called_bcftools_snps.txt

bcftools view -v snps -H EcoliK12-MG1655_simulated_part2_bcftools_variants.vcf | awk '{print $2, $4, $5}' > EcoliK12-MG1655_simulated_part2_called_bcftools_snps.txt

comm -12 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_part2_called_bcftools_snps.txt) | wc -l

comm -23 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_part2_called_bcftools_snps.txt) | wc -l

comm -13 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_part2_called_bcftools_snps.txt) | wc -l

comm -12 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_part2_called_bcftools_snps.txt) | wc -l

comm -23 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_part2_called_bcftools_snps.txt) | wc -l

comm -13 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_part2_called_bcftools_snps.txt) | wc -l
```

Adding artificial quality scores improved SNP-calling precision in both genomes. In NC_037282.1, the 3 false-positive SNPs seen in the FASTA data were no longer detected, and the same applied to the 8 seen in the EcoliK12-MG1655 dataset, raising BCFtools SNP precision to 100%. However, the recall stayed the same, with the 6 missing SNPs in EcoliK12-MG1655 still not being identified. Regarding indel detection, there were no observed changes between the FASTA and FASTQ analyses.

Because the mutated genome sequence remained the same, we assume that adding base quality scores is affecting variant calling. However, because the FASTQ files were analysed via the pipeline while the FASTA files were analysed independently, the pipeline may be causing these differences. To confirm the validity of this, the NC_037282.1 FASTQ file was run independently in the same workflow as the FASTA using the following code:

```bash
minimap2 -a -x sr NC_037282.1.fasta NC_037282.1_mutated_30x_reads.fastq | samtools view -h -F 0x900 - | samtools sort -O bam > NC_037282.1_fastq_test_mapped_reads.bam

bcftools mpileup -Ou -f NC_037282.1.fasta NC_037282.1_fastq_test_mapped_reads.bam | bcftools call -vc -Ov > NC_037282.1_fastq_variants.vcf
```

The VCF file was then investigated using:

```bash
bcftools view -v snps -H NC_037282.1_fastq_variants.vcf | awk '{print $2, $4, $5}' > NC_037282.1_fastq_called_bcftools_snps.txt

comm -12 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_fastq_called_bcftools_snps.txt) | wc -l

comm -23 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_fastq_called_bcftools_snps.txt) | wc -l

comm -13 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_fastq_called_bcftools_snps.txt) | wc -l
```

This produced the same results as the pipeline for NC_037282.1, showing more evidence that adding Phred base quality scores affected the variant callers, not the automated pipeline.

### Table 2. BCFtools performance using FASTA and FASTQ reads

| Measurement | NC_037282.1 FASTA | NC_037282.1 FASTQ | E. coli FASTA | E. coli FASTQ |
|---|---:|---:|---:|---:|
| True positives | 300 | 300 | 294 | 294 |
| False positives | 3 | 0 | 8 | 0 |
| False negatives | 0 | 0 | 6 | 6 |
| SNP precision (%) | 99.01 | 100 | 97.35 | 100 |
| SNP recall (%) | 100 | 100 | 98 | 98 |
| Indel recall (%) | 95 | 95 | 100 | 100 |

### Snippy Evaluation

Moving on from this, the performance of Snippy was then analysed using the same techniques as BCFtools; firstly, SNPs were extracted using:

```bash
bcftools view -v snps -H NC_037282.1_part2_snippy/NC_037282.1_part2_snippy.vcf | awk '{print $2, $4, $5}' > NC_037282.1_snippy_snps.txt

bcftools view -v snps -H EcoliK12-MG1655_simulated_part2_snippy/EcoliK12-MG1655_simulated_part2_snippy.vcf | awk '{print $2, $4, $5}' > EcoliK12-MG1655_simulated_snippy_snps.txt
```

After this, the SNPs were then compared to the original reformatted SNP text files using:

```bash
comm -12 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_snippy_snps.txt) | wc -l

comm -23 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_snippy_snps.txt) | wc -l

comm -13 <(sort NC_037282.1_simulated_snps.txt) <(sort NC_037282.1_snippy_snps.txt) | wc -l

comm -12 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_snippy_snps.txt) | wc -l

comm -23 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_snippy_snps.txt) | wc -l

comm -13 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_snippy_snps.txt) | wc -l
```

Snippy, like BCFtools, showed 100% SNP precision on both FASTQ datasets. However, because Snippy could not successfully run FASTA data, the effects of simulated Phred base quality scores could not be determined. Snippy showed lower SNP recall than BCFtools, identifying 299 SNPs in NC_037282.1 and 291 in EcoliK12-MG1655. The same applied to indel detection, finding 17 of 20 in NC_037282.1 and 19 of 20 in EcoliK12-MG1655. Overall, BCFtools achieved higher recall than Snippy while maintaining the same precision. However, this may reflect differences in how each caller displays variants, which is discussed further in the evaluation of the combined results. 

### Combined Evaluation

After independent testing, the combined VCF files were assessed to determine whether combining data from both callers is better than relying on one. To begin the analysis, the new trust scores were assessed using:

```bash
grep -c '2 - BOTH' NC_037282.1_combined.vcf

grep -c '1 - BCFTOOLS ONLY' NC_037282.1_combined.vcf

grep -c '1 - SNIPPY ONLY' NC_037282.1_combined.vcf

grep -c '2 - BOTH' EcoliK12-MG1655_simulated_combined.vcf

grep -c '1 - BCFTOOLS ONLY' EcoliK12-MG1655_simulated_combined.vcf

grep -c '1 - SNIPPY ONLY' EcoliK12-MG1655_simulated_combined.vcf
```

The combined VCF for EcoliK12-MG1655 had 320 variants, exactly the number simulated. In contrast, NC_037282.1 contained 328 variants, more than expected. Based on the independent analysis of each variant caller's VCF, no false-positive SNPs or additional indels were identified; so while EcoliK12-MG1655 having 320 first appears to be a good sign, NC_037282.1 having 8 more variants than expected makes no logical sense based on the previous data. To test this further, visual inspection of both VCF files was done. Upon inspection, it is clear that Snippy can display indels and SNPs in different formats but lead to the same genomic sequence; for example, BCFtools identified a deletion as:

ref = TGCTGAAAAG 

alt = TG 

Whereas Snippy shows the exact same deletion as:

ref = TGCTGAAAA

alt = T

Although the reference and alternative sequences differ between records, both represent the same deletion at the same position. Because the pipeline combined records based on position, reference, and alternative bases, different representations can cause equivalent mutations to be assigned separate records in the combined VCF; therefore, they receive a trust score of 1 rather than a shared score of 2. To investigate this further, rather than looking at the number of records, the number of unique positions in the combined VCFs was analysed:

```bash
tail -n +2 NC_037282.1_combined.vcf | cut -f2 | sort -u | wc -l

tail -n +2 EcoliK12-MG1655_simulated_combined.vcf | cut -f2 | sort -u | wc -l
```

This gave 319 for NC_037282.1 and 314 for EcoliK12-MG1655; this interestingly matched the numbers seen when looking only at the BCFtools VCF files, indicating that Snippy did not add any variants that BCFtools missed. To confirm if this was true, the missed SNPs in EcoliK12-MG1655 were identified using:

```bash
comm -23 <(sort EcoliK12-MG1655_simulated_snps.txt) <(sort EcoliK12-MG1655_simulated_part2_called_bcftools_snps.txt)
```

This gave the genomic positions of the SNPs BCFtools did not call. These positions were then checked against the Snippy VCF file and found no matches, indicating that Snippy provided no additional SNP variants. The same was done manually for the indels: the single indel missed by bcftools for NC_037282.1 was also missed by Snippy. This shows the combined VCF file provides no better precision or recall than just using BCFtools alone. This was run only on two simulated datasets, so more data would be needed to confirm this statement. The VCF comparisons also showed a need for data normalisation, as the same variants were detected but displayed differently, as shown below. This directly affects the trust scores, which rely on the genome position and the ref and alt bases being the same. The trust score also does not account for enough of the other variables affecting variant calling; true simulated variants will appear as 1 because the callers don't agree on them, making it more of a caller-agreement score than a score on biological truth.

An example of a difference in SNP representation is Snippy combining multiple SNPs into one record. It shows GCCA to ACCC, whereas BCFtools represents this as two records: G to A and A to C. As a result, this may have affected SNP recall, as combined SNPs would be discarded. Future pipelines need improved variant normalisation to enable better comparisons between callers.


### Table 3. Comparison of individual and combined variant-caller performance

| Measurement | BCFtools | Snippy | Combined |
|---|---:|---:|---:|
| **NC_037282.1** | | | |
| Correctly identified SNPs | 300 | 299 | 300 |
| Correctly identified indels | 19 | 17 | 19 |
| SNP precision (%) | 100 | 100 | 100 |
| SNP recall (%) | 100 | 99.67 | 100 |
| Indel recall (%) | 95 | 85 | 95 |
| Overall recall (%) | 99.69 | 98.75 | 99.69 |
| **EcoliK12-MG1655** | | | |
| Correctly identified SNPs | 294 | 291 | 294 |
| Correctly identified indels | 20 | 19 | 20 |
| SNP precision (%) | 100 | 100 | 100 |
| SNP recall (%) | 98 | 97 | 98 |
| Indel recall (%) | 100 | 95 | 100 |
| Overall recall (%) | 98.13 | 96.88 | 98.13 |

### Real Data

After analysing the pipeline using the simulated data, it was applied to real data. This data was paired-end Illumina sequencing data for EcoliK12-MG1655 and was run using the command: 

```bash
python snippy_bcftools.py EcoliK12-MG1655.fasta SRR25083113_1.fastq.gz SRR25083113_2.fastq.gz
```

This produced VCF files from BCFtools and Snippy, as well as a combined VCF file with trust scores. As the real-world data does not have information on genuine variants, precision and recall cannot be determined; the analysis focuses on agreement between the two callers, the number of variants identified, and the evidence supporting selected variants.

Firstly, the number of variants detected by both callers individually was measured:

```bash
grep -vc '^#' EcoliK12-MG1655_part2_bcftools_variants.vcf

grep -vc '^#' EcoliK12-MG1655_part2_snippy/EcoliK12-MG1655_part2_snippy.vcf
```

BCFtools called 69,924 variants, whereas Snippy only identified 54,417.

This appears to be consistent with what the simulated data showed, with BCFtools detecting more variants than Snippy. Detecting more variants does not necessarily mean better-quality detection as additional variants may have lower-threshold quality parameters, be false positives, or, as shown in the simulated data, reflect different variant representation.

After this, the number of trust scores in the combined VCF was counted using:

```bash
grep -c '2 - BOTH' EcoliK12-MG1655_combined.vcf

grep -c '1 - BCFTOOLS ONLY' EcoliK12-MG1655_combined.vcf

grep -c '1 - SNIPPY ONLY' EcoliK12-MG1655_combined.vcf
```

Based on these results, caller agreement was calculated:

Agreement = (Shared Variants / Total variants) * 100 

Based on this, agreement was 59.5%, much lower than the +90% seen in the simulated data. This may be down to a handful of reasons, such as sequencing errors, varying base quality scores, differences in quality thresholds and more complex genetic variation in real-life data, all of which were not present in the simulated data. However, as identified in the simulated data, part of the disagreement was due to differences in how the variants were represented. To partially correct this, the number of unique variant genomic positions was measured using:

```bash
tail -n +2 EcoliK12-MG1655_combined.vcf | cut -f2 | sort -u | wc -l
```

This found 70,062 unique positions, then identified the number of unique positions shared between both callers using:

```bash
comm -12 <(grep -v '^#' EcoliK12-MG1655_part2_bcftools_variants.vcf | cut -f2 | sort -u) <(grep -v '^#' EcoliK12-MG1655_part2_snippy/EcoliK12-MG1655_part2_snippy.vcf | cut -f2 | sort -u) | wc -l
```

This found 54,268 shared genomic positions and then calculated position-based agreement. Using this value, the caller agreement rises to 77.5%. This suggests that differences in how the variants are represented can contribute to this disagreement. However, comparing by genomic position introduces several limitations. Firstly, different mutations may have been called at the same position; measuring this way assumes they are the same variant, which may not be true. Secondly, the same indels may be called at different positions; therefore, genomic position alone cannot determine caller equivalence. As a result, variant equivalence cannot be determined, but this provides further evidence for improved normalisation within the pipeline before combining the VCF files.

### Table 4. Caller agreement across simulated and real datasets

| Measurement | NC_037282.1 | Simulated E. coli | Real E. coli |
|---|---:|---:|---:|
| BCFtools records | 319 | 314 | 69924 |
| Snippy records | 316 | 310 | 54417 |
| BCFtools only | 12 | 10 | 23539 |
| Snippy only | 9 | 6 | 8032 |
| Both callers | 307 | 304 | 46385 |
| Combined records | 328 | 320 | 77956 |
| Unique genomic positions | 319 | 314 | 70062 |
| Exact caller agreement (%) | 93.60 | 95.00 | 59.50 |

To determine the quality of the trust scores on the real data, variants unique to BCFtools and Snippy were identified and then visualised with tview to investigate the evidence supporting the trust scores:

```bash
samtools tview EcoliK12-MG1655_part2_mapped_reads.bam EcoliK12-MG1655.fasta
```

One genomic position examined was 734921. Here, a G-to-A mutation was called by BCFtools. Visual inspection of the alignment found a depth of 119 reads, all showing this alternative nucleotide. Despite the high sequencing depth at this position, its trust score is 1 because only BCFtools identified it. Visual inspection of the Snippy VCF file shows no mutations near or around this variant, indicating that the lack of a record is not due to differences in variant representation. This may be due to Snippy's higher quality thresholds compared with BCFtools. For a variant called by Snippy but not BCFtools, an insertion at position 2383531 was used. Inspecting this location with tview, shows 38 reads covering it, with 25 supporting the insertion. Once again, because only one caller reported it, it receives a score of 1. So, despite differences in sequence depth and the percentage of reads supporting this variant, they both receive the same score. This shows that the current trust score is more of a caller-agreement score than evidence that a mutation is accurate. 

Focusing on positions with a score of 2, position 539020 was selected from the combined VCF. At position 539020, a large deletion was called; 100% of reads (56) agreed, and it has a high trust score, indicating high confidence in the called variant. However, as seen at position 734921, 100% of reads supported the called variant, but it received a trust score of 1. This shows that trust score alone is not enough to determine confidence in a variant; additional variables, such as mapping quality and sequencing depth, need to be considered. 

### Table 5. Evaluation of trust scores using selected variants

| Measurement | Position 734921 | Position 2383531 | Position 539020 |
|---|---|---|---|
| Variant type | SNP | Insertion | Deletion |
| Variant caller | BCFtools | Snippy | Both |
| Observed sequencing depth | 119 | 38 | 56 |
| Variant supporting reads | 119 | 25 | 56 |
| Variant support (%) | 100 | 65.79 | 100 |
| Assigned trust score | 1 | 1 | 2 |

## 3. Limitations and Future Work

In conclusion, the pipeline successfully aligned sequencing reads to a reference genome, identified variants using BCFtools and Snippy, and combined their outputs into one file with trust scores. Evaluation of the two simulated genomes showed that both callers achieve high SNP precision and recall, with BCFtools having a slight advantage. Combining the VCF files did not appear to improve precision or recall compared to using BCFtools alone. One of the main limitations of the pipeline was differences in how the two callers represent variants, which led to duplicate records in the combined VCF file and could affect the calculated recall and precision. Future pipelines should normalise the two output VCFs before combining them to counteract this.

The simulated datasets also cannot capture the complexity of real data, such as sequencing error, variable base quality scores, and paired-end reads. This may explain why, when the pipeline was applied to real data, there was a large drop-off in the percentage of caller agreement. Future simulation code could add more realistic variables to enable a more realistic comparison of the different variant callers.

Another important avenue for future work is to test different mapping software. Here, only minimap2 was used, so missing SNPs and indels may be due to mapping errors rather than variant-calling errors. For example, include the mapping software BWA, which is built into Snippy, to not only analyse the quality of variant callers but also mappers.

Analysis of trust scores on real-world data further showed that this scoring system represents caller agreement, not variant accuracy. To improve this system, incorporate additional factors, such as sequencing depth and base quality scores.

Overall, while combining the two variant caller outputs did not improve variant detection, it provided value for comparing the two variant callers. To confirm whether combining the two truly does not improve data analysis, the pipeline should be applied to more datasets with increasing complexity and variation in key factors such as read length and sequencing depth. 












