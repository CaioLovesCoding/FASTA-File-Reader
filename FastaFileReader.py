
import sys
import textwrap

from Bio import SeqIO as A
from Bio.Seq import Seq as B


class DNASequence:

    def __init__(self, sequence_id, sequence):

        self.sequence_id = sequence_id
        self.sequence = sequence

    def get_length(self):

        return len(self.sequence)

    def get_gc_content(self):

        s = B(self.sequence)

        if len(s) == 0:
            return 0.0

        gc = ((s.count("G") + s.count("C")) / (len(s))) * 100

        return gc

    def get_reverse_complement(self):

        return str(B(self.sequence).reverse_complement())

    def count_nucleotides(self):
        s = B(self.sequence)

        return {
            "A": s.count("A"),
            "T": s.count("T"),
            "C": s.count("C"),
            "G": s.count("G")
        }

    def is_valid(self):
        return set(self.sequence).issubset({"A", "T", "G", "C"})


#Functions

def read_sequences(filename):


    dna_sequence = []

    for record in A.parse(f"Test Code/fasta files/{filename}", "fasta"):

        seq_obj = DNASequence(record.id, str(record.seq).strip().upper())

        dna_sequence.append(seq_obj)

    return dna_sequence




def find_longest_sequence(sequences):

    longest_sequence = sequences[0]

    for i in range(len(sequences)):
        if sequences[i].get_length() > longest_sequence.get_length():
            longest_sequence = sequences[i]
    
    return longest_sequence


def calculate_average_length(sequences):

    totalLen = 0

    for i in range(len(sequences)):

        totalLen += sequences[i].get_length()

    return totalLen / len(sequences)

def find_high_gc(sequences, threshold):

    id_list = []

    for i in range(len(sequences)):

        if sequences[i].get_gc_content() >= threshold:
            id_list.append(sequences[i].sequence_id)
    return id_list


def compare_sequences(sequence_1, sequence_2):
    return set(sequence_1.sequence) & set(sequence_2.sequence)


def write_report(filename, sequences, longest, average, high_gc):

    sequence_lengths = ""

    high_gc_str = ""

    sequence_details = ""

    for i in range(len(sequences)):
        sequence_lengths += f"{sequences[i].sequence_id}: {sequences[i].get_length()}\n"

    for i in range(len(high_gc)):
        high_gc_str += f"{high_gc[i]}\n"


    for i in range(len(sequences)):
        sequence_details +=(
            f"\n\n{sequences[i].sequence_id}:\n"
            f"Length: {sequences[i].get_length()}\n"
            f"GC content: {(float(sequences[i].get_gc_content())):.1f}%\n"
            f"Nucleotide counts: {sequences[i].count_nucleotides()}\n"
            f"Reverse complement: {sequences[i].get_reverse_complement()}")

    with open (filename, "w", encoding = "utf-8") as file:

        report = textwrap.dedent(f"""\
DNA SEQUENCE ANALYSIS
=====================

Total sequences: {len(sequences)}

Sequence lengths:

{sequence_lengths}

Average sequence length: {average}

Longest sequence:

{longest.get_length()}

High GC sequences:

{high_gc_str}

Sequence details:{sequence_details}""")

        file.write(report)
            

def edge_cases(sequences):
    warnings = []

    if not sequences:
        warnings.append("The file does not contain any sequences.")

        return warnings
    for seq in sequences:
        if seq.get_length() == 0:
            warnings.append(f"Sequence {seq.sequence_id} is empty.")
        elif not seq.is_valid():
            warnings.append(f"Sequence {seq.sequence_id} contains non 'ATGC' characters.")
    return warnings


def main():
    
    sequences = read_sequences(input("Enter the name of the FASTA file: "))

    warnings = edge_cases(sequences)

    if len(warnings) != 0:
        for i in range(len(warnings)):
            print(warnings[i], "\n")
        sys.exit(1)

    high_gc_str = ""

    longest = find_longest_sequence(sequences)

    average = calculate_average_length(sequences)

    high_gc = find_high_gc(sequences, 50)

    if len(sequences) >= 2:
        sequence_set = compare_sequences(sequences[0], sequences[1])
    else:
        sequence_set = set()

    write_report("dna_report.txt", sequences, longest, average, high_gc)


    for i in range(len(high_gc)):
        high_gc_str += f"{high_gc[i]}\n"

    print_statement =(
    f"Total Sequences: {len(sequences)}\n"
    f"Average Sequence Length: {average}\n"
    f"Longest Sequence ID: {longest.sequence_id}\n\n"
    f"High GC Content IDS:\n\n{high_gc_str}\n"
    f"Common Nucleotides between first 2 sequences: {", ".join(sorted(sequence_set))}")

    print(print_statement)



main()
