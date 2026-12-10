from Bio import SeqIO

record = SeqIO.read("sequence.fasta", "fasta")


print(record.seq)
print(record.id)
print(record.description)
print(record.features)
print(record.name)

dna_seq = record.seq

bases = ["A", "T", "G", "C"]

for base in bases:
    print(base, "bases:", dna_seq.count(base))

    
    #  GC content calculation
    
g_count = dna_seq.count("G")
c_count = dna_seq.count("C")
    
gc_content = ((g_count + c_count) / len(dna_seq)) * 100
    
print("GC content" , gc_content, "%")
    
print("GC content" , round(gc_content,2), "%")
    
print("GC content" , round(gc_content,4), "%")
    
    
    
    #  A content
    
a_count = dna_seq.count("A")
a_percentage =(a_count /len(dna_seq)) * 100
print("A percentage" , round(a_percentage,2), "%")
    
for base in ["A" , "T" , "G" , "C"]:
        count = dna_seq.count(base)
        percentage = (count / len(dna_seq)) * 100
        print(base, "percentage", round(percentage,2), "%")

    
    # Count nucleotide bases

for base in ["A", "T", "G", "C" ,"N"]:
    print(base, "bases:", dna_seq.count(base))
    

# Check for ambiguous nucleotides

if "N" in dna_seq:
    n_count = dna_seq.count("N")
    print("The seq contains ambiguous nucleotides")
    print("Number of N bases:" , n_count)
    
else:
    print("No N bases were formed")