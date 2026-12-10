# Step 3 - Read The FASTA file

from Bio import SeqIO

record = SeqIO.read("sequence.fasta2", "fasta")

print(record.id)

print(record.description)

from Bio import SeqIO

record = SeqIO.read("sequence.fasta2", "fasta")


print(record.seq)
print(record.id)
print(record.description)
print(record.features)
print(record.name)

from Bio import SeqIO
from pathlib import Path

# Locate the FASTA file in the same folder as this script
fasta_file = Path(__file__).with_name("sequence.fasta2")

# # Read the FASTA file
record = SeqIO.read(fasta_file, "fasta")

# Display sequence information

print(record.id)

print(record.description)

print(record.seq)
print(record.id)
print(record.description)
print(record.features)
print(record.name)

# Step 4 - Inspect the sequence

dna_seq = record.seq

print("First 20 bases:", dna_seq[0:20])

print("Sequence length:", len(dna_seq))
dna_seq = record.seq

bases = ["A", "T", "G", "C"]

for base in bases: print(base, "bases:", dna_seq.count(base))


# Step 5 - Count nucleotides and calculate percentages

dna_seq = record.seq

bases = ["A", "T", "G", "C"]

for base in bases: print(base, "bases:", dna_seq.count(base))

print("A bases:", dna_seq.count("A"))
print("A bases:", dna_seq.count("T"))
print("A bases:", dna_seq.count("G"))
print("A bases:", dna_seq.count("C"))
    
n_count = dna_seq.count("N")

print("N count:", n_count)  

#  A content
    
a_count = dna_seq.count("A")
a_percentage =(a_count /len(dna_seq)) * 100
print("A percentage" , round(a_percentage,2), "%")
    
for base in ["A" , "T" , "G" , "C"]:
        count = dna_seq.count(base)
        percentage = (count / len(dna_seq)) * 100
        print(base, "percentage", round(percentage,2), "%")
        
        
        #  C content
            
c_count = dna_seq.count("C")
c_percentage =(c_count /len(dna_seq)) * 100
print("C percentage" , round(c_percentage,2), "%")

#  G content
                
g_count = dna_seq.count("A")
g_percentage =(g_count /len(dna_seq)) * 100
                
print("G percentage" , round(g_percentage,2), "%")
                
for base in ["A" , "T" , "G" , "C"]:
    count = dna_seq.count(base)
    percentage = (count / len(dna_seq)) * 100
    print(base, "percentage", round(percentage,2), "%")
                
                
#  T content
                    
t_count = dna_seq.count("T")
t_percentage =(t_count /len(dna_seq)) * 100
print("T percentage" , round(t_percentage,2), "%")
                    
for base in ["A" , "T" , "G" , "C"]:
    count = dna_seq.count(base)
    percentage = (count / len(dna_seq)) * 100
    print(base, "percentage", round(percentage,2), "%")
                    

#  G content
                        
g_count = dna_seq.count("G")
g_percentage =(g_count /len(dna_seq)) * 100
print("G percentage" , round(g_percentage,2), "%")
                        
for base in ["A" , "T" , "G" , "C"]:
    count = dna_seq.count(base)
    percentage = (count / len(dna_seq)) * 100
    print(base, "percentage", round(percentage,2), "%")


# Step 6 - GC content

#  GC content
    
g_count = dna_seq.count("G")
c_count = dna_seq.count("C")
    
gc_content = ((g_count + c_count) / len(dna_seq)) * 100
    
print("GC content" , gc_content, "%")
    
print("GC content" , round(gc_content,2), "%")
    
print("GC content" , round(gc_content,4), "%")


# Step 7 - Generate related sequences   


# Transcription

rna_seq = dna_seq.transcribe()
print("dna seq:", dna_seq)
print("======================")
print("rna seq:", rna_seq)

# Complement sequence

complement_seq = dna_seq.complement()
reverse_complement = dna_seq.reverse_complement()


print("Complementary DNA:")
print(complement_seq[:50])

print("dna  seq:", dna_seq)
print("=================================")
print("complement seq:" , complement_seq)
print("=================================")
print("reverse complement:" , reverse_complement)


# Transalation

rna_seq = dna_seq.transcribe()
protein_seq = rna_seq.translate()
print("rna seq:" , rna_seq)
print("protein seq:" , protein_seq)


with open("rna_seq.txt", "w") as f:
    f.write(str(rna_seq))
    
print("Rna seq saved!") 

# SeqRecord using Biopython (Saving Biological Sequence in FASTS format)


from Bio.SeqRecord import SeqRecord
from Bio import SeqIO

from pathlib import Path

fasta_file = Path(__file__).with_name("sequence.fasta2")

record = SeqIO.read(fasta_file, "fasta")

dna_seq = record.seq

print(dna_seq)


rna_seq = dna_seq.transcribe()

print(rna_seq)


from Bio.SeqRecord import SeqRecord

rna_record = SeqRecord(
    rna_seq,
    id="RNA_seq",
    description="my rna sequence"
)

SeqIO.write(rna_record, "rna_seq.fasta", "fasta")
print("file created successfully!")

# Translate DNA into an amino acid sequence
protein_seq = dna_seq.translate()

print(protein_seq)

protein_record =SeqRecord(
    protein_seq,
    id= "Protein_seq",
description= "there is one stop codon",
features= ["0 features"],
seq="MMA")

SeqIO.write(protein_record, "protein_seq.fasta", "fasta")

from Bio.SeqRecord import SeqRecord
from Bio import SeqIO

protein_record = SeqRecord(
    protein_seq,
    id="Protein_seq",
    description="Protein translation"
)

SeqIO.write(protein_record, "protein_seq.fasta", "fasta")

print("Protein sequence saved successfully!")

seq_records = [rna_record, protein_record]
SeqIO.write(seq_records, "all seq.fasta", "fasta")