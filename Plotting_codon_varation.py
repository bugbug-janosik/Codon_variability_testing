import matplotlib.pyplot as plt
import numpy as np
from codon_variability import Codon_variability_data 

def test_is_codon_same_as_nucleotide(data_list, sequence):
    length_of_sequence=len(sequence)
    legth_of_codons = 0
    for data in data_list:
        for aa,codons in data.items():
            for codon,amount in codons.items():
                legth_of_codons += (amount*3)
    if legth_of_codons != length_of_sequence:
        print(f"Length of codons {legth_of_codons} is not same as length of nucleotides {length_of_sequence}")
        return False
    print(f"Length of codons {legth_of_codons} is same as length of nucleotides {length_of_sequence}")
    return True
def test_nucleotide_same_as_sequence(list_of_sequencs, sequence):
    length_of_nucleotides = 0
    length_of_sequence = len(sequence)
    for seq in list_of_sequencs:
        length_of_nucleotides += len(seq)
    if length_of_nucleotides != length_of_sequence:
        print(f"Length of nucleotides {length_of_nucleotides} is not same as length of sequence {length_of_sequence}")
        return False
    else:
        print(f"Length of nucleotides {length_of_nucleotides} is same as length of sequence {length_of_sequence}")
        return True
def Plotting_codon_variation_averages(sequence, chunk_size):
    data_list = list()
    sequence_list = []
    biggest_codons_average = []

    for i in range(0, len(sequence), chunk_size):
        sequence_list.append(sequence[i:i+chunk_size])
    biggest_codons = list()
    for i, seq in enumerate(sequence_list):
        data_cod,unnecesery = Codon_variability_data(seq)
        biggest_codons.append(unnecesery["biggest_codons"].keys())
        data_list.append(data_cod)
    for codon in biggest_codons[0]:
        biggest_codon_apperance = 0
        for codon_list in biggest_codons[1:]:
            if codon in codon_list:
                biggest_codon_apperance += 1
        if biggest_codon_apperance>=8:
            biggest_codons_average.append(codon)
    fig, ax = plt.subplots(figsize=(12, 8))  
    colors=["#f54242",'#66b3ff',"#4ef14e","#f78b20","#a142f5","#f542d4","#42f5e0","#f5e642"]
    for aa,codons in data_list[0].items():
        bottom = 0
        for i, (codon,amount) in enumerate(codons.items()):
            average_codon_amount = int()
            minimal_codon_amount = float('inf')
            maximal_codon_amount = 0
            codon_amounts = list()
            for data in data_list:            
                codon_amounts.append(data[aa][codon])
                if data[aa][codon] > maximal_codon_amount:
                    maximal_codon_amount = data[aa][codon]
                if data[aa][codon] < minimal_codon_amount:
                    minimal_codon_amount = data[aa][codon]
            average_codon_amount = sum(codon_amounts)/len(codon_amounts)
            ax.bar(aa, average_codon_amount, color=colors[i], bottom=bottom)
            if codon in biggest_codons_average:
                ax.text(aa, bottom + (average_codon_amount)/2, str(codon), ha='center', color='white', fontsize=8)
            else:
                ax.text(aa, bottom + (average_codon_amount)/2, str(codon), ha='center', color='black', fontsize=8)
            minimal = int(average_codon_amount-minimal_codon_amount)
            maximal = int(maximal_codon_amount-average_codon_amount)
            if aa != "X":
                ax.errorbar(aa, average_codon_amount + bottom, yerr=[[minimal], [maximal]], fmt=".", capsize=4, color="black")
            bottom += average_codon_amount
    ax.set_xlabel("Amino Acids")
    ax.set_ylabel("Amount of Codons")
    ax.set_title("Codon Usage and Variance in Sequence")
    return fig, ax

def Plotting_codon_variation(sequnce:str):
    data,additional_data = Codon_variability_data(sequnce)
    fig, ax = plt.subplots(figsize=(12, 8))  
    colors=["#f54242",'#66b3ff',"#4ef14e","#f78b20","#a142f5","#f542d4","#42f5e0","#f5e642"]
    for aa,codons in data.items():
        bottom = 0
        for i, (codon,amount) in enumerate(codons.items()):
            ax.bar(aa, amount, color=colors[i], bottom=bottom)
            if codon in additional_data["biggest_codons"]:
                ax.text(aa, bottom + (amount)/2, str(codon), ha='center', color='white', fontsize=8)
            else:
                ax.text(aa, bottom + (amount)/2, str(codon), ha='center', color='black', fontsize=8)
            bottom += amount
    ax.set_xlabel("Amino Acids")
    ax.set_ylabel("Amount of Codons")
    ax.set_title("Codon Usage and Variance in Sequence")
    return fig, ax
# plt.savefig('e.coli K-12 codon variability.jpg', format='jpg', dpi=300)  # dpi sets resolution
