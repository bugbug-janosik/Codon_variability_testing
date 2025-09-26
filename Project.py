from Bio import SeqIO
import os
from Plotting_codon_varation import Plotting_codon_variation
from Plotting_codon_varation import Plotting_codon_variation_averages
from codon_variability import Codon_variability_data
import matplotlib.pyplot as plt
import numpy as np
# from codon_variability import Codon_variability_data 
folder_images = "Codon_varation_images"
folder_sequences = 'Sequences'
os.makedirs(folder_images, exist_ok=True) 
files_sequences = os.listdir(folder_sequences)
for file_name in files_sequences:
    sequence = str()
    sequence_parts = []
    print(file_name)
    with open(os.path.join(folder_sequences, file_name), "r") as f:
        for record in SeqIO.parse(f, "fasta"):
            sequence_parts.append(str(record.seq))
    sequence = ''.join(sequence_parts)
    fig_1, ax_1 = Plotting_codon_variation(sequence)
    fig_2, ax_2 = Plotting_codon_variation_averages(sequence, 1000002)
    fig_1.savefig(os.path.join(folder_images, f"{file_name[:-6]} codon variation plot.jpg"),dpi=300)
    fig_2.savefig(os.path.join(folder_images, f"{file_name[:-6]} codon average variation plot.jpg"),dpi=300)
