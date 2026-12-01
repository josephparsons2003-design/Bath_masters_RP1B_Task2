def depth(genome):
    
    import random

    with open(genome) as f: #Reads fasta file exluding header
        f.readline()
        sequence = ''.join(line.strip() for line in f)
    
    depth = len(sequence)*30 #Total number of bases for 30x depth
    length = 0 #Tracks number of bases in reads
    reads = {} #Stores reads and starting positions
    
    while length < depth: #Loop to ensure reads are generated until 30x depth is achieved
        
        read_start = random.randint(0,len(sequence)) #Random starting position in the genome
        read_end = read_start + 100 #Reads are perfectly 100bp long
        
        if read_end > len(sequence): #Check if the read goes beyond the length og the genome
            
            difference = read_end - len(sequence) #How many bases beyond the end of the genome it goes
            read_start = read_start - difference #Moves the start and end positions back by the overhang of the genome length
            read_end = read_end - difference
            
        read = sequence[read_start:read_end] #Slice out the bases between the start and the end
        length += 100 #Update length tracker by new read (100bp)
        reads[len(reads)+1] = (read_start, read) #Stores read and starting position with unique id

    Output = genome.replace('.fasta', '_30x_reads.fasta') #Used to generate output file with name based on input
    
    with open(Output, 'w') as f: #Outputs fasta file of reads
        for read_number, (read_start, read) in reads.items():
            f.write(f">read_{read_number}\n{read}\n")
            
    return reads

import sys
if __name__ == "__main__":
    depth(sys.argv[1])