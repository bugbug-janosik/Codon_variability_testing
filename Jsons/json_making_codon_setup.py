from Bio.Data import CodonTable
table = CodonTable.unambiguous_dna_by_name["Standard"]
from Bio.Data import IUPACData

# Create dictionary: amino acid -> set of codons
aa_to_codons = {}

# Add codons for amino acids
for codon, aa in table.forward_table.items():
    if aa not in aa_to_codons:
        aa_to_codons[aa] = dict()
    aa_to_codons[aa][codon] = 0

# Add stop codons using '*' as the key
aa_to_codons['*'] = dict()
for codon in table.stop_codons:        
    aa_to_codons['*'][codon] = 0

aa_amount = int()
codon_amount = int()
for aa,codons in aa_to_codons.items():
    aa_amount += 1
    for codon in codons:
        codon_amount += 1
    print(f"{aa}: {codons}")


import json
with open("codon_setup.json", "w") as f:
    json.dump(aa_to_codons, f, indent=2)
