import json
import os
from typing import Tuple, Dict, Any

# region of additional functions
def aa_amount(aa,data):
    amount = 0
    if aa not in data:
        return 0
    else:
        for codon,codon_amount in data[aa].items():
            amount += codon_amount
    return amount
def aa_numebrs(data):
    aa_numbers = int()
    for aa in data:
        aa_numbers += 1
    return aa_numbers
def find_codon(codon,data):
    aa = codon_table[codon][0]
    amount = data[aa][codon] 
    return [codon, aa, amount]
# TESTS
def test_aa(data_1, data_2):
    aa_amount_1 = int()
    aa_amount_2 = int()
    for i in data_1:
        aa_amount_1 += 1
    for i in data_2:
        aa_amount_2 += 1
    if aa_amount_1 == aa_amount_2:
        print(f"AA amount test 1: {aa_amount_1}, AA amount test 2: {aa_amount_2} which is correct")
    elif aa_amount_1 != aa_amount_2:
        print(f"AA amount test 1: {aa_amount_1}, AA amount test 2: {aa_amount_2} which is NOT correct")
def test_codon(data_1,data_2):
    codon_amount_1 = int()
    codon_amount_2 = int()
    for aa in data_1:
        for codon,amount_1 in data_1[aa].items():
            if data_2[aa][codon] == amount_1:
                pass
            elif data_2[aa][codon] != amount_1:
                print(f"Codon amount test NOT correct for {codon} in {aa} in data_1: {amount_1}, in data_2: {data_2[aa][codon]}")
            codon_amount_1 += 1
def codon_amount_same_as_nucleotide(data, sequence):
    legth_of_codons = 0
    for aa,codons in data.items():
        for codon,amount in codons.items():
            legth_of_codons += (amount*3)
    if legth_of_codons != len(sequence):
        print(f"Length of codons {legth_of_codons} is not same as length of nucleotides {len(sequence)}")
        return False
    else:
        print(f"Length of codons {legth_of_codons} is same as length of nucleotides {len(sequence)}")
        return True
# endregion of additional functions
def Codon_variability_data(sequence: str) -> Tuple[Dict[str, Any], Dict[str, Any]]: #fasta file
    with open(os.path.join("Jsons", "codon_table.json"), "r") as f:
        codon_table = json.load(f)
    with open(os.path.join("Jsons", "codon_setup.json"), "r") as f:
        codon_setup = json.load(f)
# region of setting up data
    seq_length = len(sequence)
    if seq_length % 3 != 0:
        break_away = sequence[-(seq_length % 3):]
        seq_length -= seq_length % 3
    else:
        break_away = ""
    for i in range(0,seq_length,3):
        codon = f"{sequence[i:i+3]}"
        if 'N' not in codon:
            aa = codon_table[codon][0]
        elif "N" in codon:
            aa = "X"
            codon = "NNN"
        codon_setup[aa][codon] += 1
# endregion of setting up data
# region of shit
    aa_size = dict()
    codon_size = dict()
    codon_y_indexing = dict()
    codon_aa_xy_indexing = dict()
    aa_x_indexes = dict()
    biggest_codons = {f"item{i}": 0 for i in range(1, 11)}
    biggest_codon = ["none", 0]
    smallest_codon = ["none", float('inf')]
    for aa,codons in codon_setup.items():
        aa_size[aa] = aa_amount(aa,codon_setup)
        codon_size[aa] = dict()
        for codon,amount in codons.items():
            codon_size[aa][codon] = amount
            if amount < smallest_codon[1]:
                smallest_codon[0] = codon
                smallest_codon[1] = amount
            if amount > biggest_codon[1]:
                biggest_codon[0] = codon
                biggest_codon[1] = amount
            for key,value in biggest_codons.items():
                if amount > value:
                    biggest_codons.pop(key)
                    biggest_codons[codon] = amount
                    break
    aa_x_indexes = dict(sorted(aa_size.items(), key=lambda item: item[1], reverse=True))
    for aa,codon_dict in codon_size.items():
        codon_y_indexing[aa] = dict(sorted(codon_dict.items(), key=lambda item: item[1], reverse=True))
    for aa,amount in aa_x_indexes.items():
        codon_aa_xy_indexing[aa] = codon_y_indexing[aa]
    # time_organizing_data = time.perf_counter()
#endregion of shit
    additional_data = {
        "break_away_nucleotides": break_away,
        "biggest_codons": biggest_codons,
        "biggest_codon": biggest_codon,
        "smallest_codon": smallest_codon
    }
    return codon_aa_xy_indexing, additional_data
