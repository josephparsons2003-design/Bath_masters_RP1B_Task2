def mutations(genome):

    with open(genome) as f:
        f.readline() #Skips first header line
        genome_list = list(''.join(line.strip() for line in f)) #Converts sequence into list of bases

    mutated_genome = [] #Where the mutated genome output goes
    
    import random 
    
    num_indels = 20 #Amount of indels going to be added
    indels = len(genome_list) // (num_indels + 1) #Where in the genome they will be added
    indels_interval = indels
    indel_dict = {} #Stores position and type of indel

    num_snps = 300 #Amount of SNPs going to be added
    snp = len(genome_list) // (num_snps + 1) #Where in the genome SNPs will be added
    snp_interval = snp #Used to keep track of the interval
    snp_dict = {} #Empty Dictionary to store ref --> alt mutations and genome position
    deleting_bases = 0
    
    base_list = ['A','C','T','G'] 
    
    for position, base in enumerate(genome_list):

        if indels_interval == snp_interval: #Insures indels and SNP are not put at the same base
            indels_interval += 1
        
        if deleting_bases > 0: #A counter that skips over n amount of bases == a deletion
            deleting_bases -= 1
            continue
        
        if position == indels_interval and len(indel_dict) < num_indels: #Stops adding indels when 20 has been reached 
            indel_length = random.randint(1,10) #Random length between 1 and 10
            indel_type = random.randint(1,2) #1 = insertion, 2 = deletion
            
            if indel_type == 1:
                insertion = [random.choice(base_list) for n in range(indel_length)] #Picks random bases for the insertion
                mutated_genome.append(base) #Adds original base to the mutated genome
                mutated_genome.extend(insertion) #Adds insertion to mutated genome
                indel_dict[position] = ('insertion', base, ''.join(insertion)) #Stores type of indel, the base before the insertion and the insertion its self
                
            else:

                distance = snp_interval - position
                indel_length = min(indel_length, distance) #Ensures a deletion wont reach the next SNP
                
                deletion = genome_list[position : position + indel_length] #The length of the deletion
                deleting_bases = len(deletion) - 1 #Used as the counter, minus 1 here to account for the base deleted on this loop
                indel_dict[position] = ('deletion', ''.join(deletion,),'')
                
            indels_interval += indels
                          
        elif position == snp_interval and len(snp_dict) < num_snps:
            ref = base
            alt = random.choice([b for b in base_list if b != ref]) #Insures mutated base isnt the same as ref, eg A --> A
            mutated_genome.append(alt)
            snp_interval += snp #Adds the interval to the next mutation
            snp_dict[position] = (ref,alt) #Stores changes into dictionary

        else:
            mutated_genome.append(base)

    New_Genome = "".join(mutated_genome) #Convert list of bases in to a single nucleotide sequence
    
    Output = genome.replace('.fasta','_mutated.fasta') #Used to create file names based on original reference inputed
    SNP_Output = genome.replace('.fasta','_SNP.txt')
    Indel_Output = genome.replace('.fasta','_Indel.txt')
    
    with open(Output, 'w') as out: #Writes mutated sequence in fasta format
        out.write('>Mutated_Genome\n')
        out.write(New_Genome + '\n')

    with open(SNP_Output, 'w') as out: #Saves SNP dictionary to text file
        out.write('Position\tRef\tAlt\n')
        for position, (ref, alt) in snp_dict.items():
            out.write(f'{position}\t{ref}\t{alt}\n')

    with open(Indel_Output, 'w') as out: #Saves Indel dictionary to text file
        out.write('Position\tType\tRef\tAlt\n')
        for position, (indel_type, ref, alt) in indel_dict.items():
            out.write(f'{position}\t{indel_type}\t{ref}\t{alt}\n')


import sys
if __name__ == "__main__":
    mutations(sys.argv[1])
       
 
    
 
    
                
            
        
        
  
        
          