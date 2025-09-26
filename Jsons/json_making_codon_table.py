from Bio.Data import CodonTable
table = CodonTable.unambiguous_dna_by_name["Standard"]
from Bio.Data import IUPACData
def one_to_three(aa):
    if aa == '*':
        return 'Ter'
    else:
        return IUPACData.protein_letters_1to3[aa]

# Create dictionary: amino acid -> set of codons
aa_to_codons = {}

# Add codons for amino acids
for codon, aa in table.forward_table.items():
    if aa not in aa_to_codons:
        aa_to_codons[aa] = list()
    aa_to_codons[aa].append(codon)

# Add stop codons using '*' as the key
aa_to_codons['*'] = list(table.stop_codons)

# Optional: print all


aa_to_codons_listed = dict()

# for aa,codons in aa_to_codons.items():
#     print(f"{aa}: {codons}")
#     for i,codon in enumerate(codons):
#         aa_to_codons_listed[codon] = [aa, one_to_three(aa), i+1]


import json
with open("codon_table.json", "w") as f:
    json.dump(aa_to_codons_listed, f, indent=2)
