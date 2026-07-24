import re
import sys

from Bio.SeqIO.FastaIO import SimpleFastaParser

# Made using AI
CODON_TABLE = {
    "UUU": "Phe", "UUC": "Phe",
    "UUA": "Leu", "UUG": "Leu", "CUU": "Leu", "CUC": "Leu", "CUA": "Leu", "CUG": "Leu",
    "AUU": "Ile", "AUC": "Ile", "AUA": "Ile",
    "AUG": "Met",
    "GUU": "Val", "GUC": "Val", "GUA": "Val", "GUG": "Val",
    "UCU": "Ser", "UCC": "Ser", "UCA": "Ser", "UCG": "Ser",
    "AGU": "Ser", "AGC": "Ser",
    "CCU": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "ACU": "Thr", "ACC": "Thr", "ACA": "Thr", "ACG": "Thr",
    "GCU": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "UAU": "Tyr", "UAC": "Tyr",
    "CAU": "His", "CAC": "His",
    "CAA": "Gln", "CAG": "Gln",
    "AAU": "Asn", "AAC": "Asn",
    "AAA": "Lys", "AAG": "Lys",
    "GAU": "Asp", "GAC": "Asp",
    "GAA": "Glu", "GAG": "Glu",
    "UGU": "Cys", "UGC": "Cys",
    "UGG": "Trp",
    "CGU": "Arg", "CGC": "Arg", "CGA": "Arg", "CGG": "Arg",
    "AGA": "Arg", "AGG": "Arg",
    "GGU": "Gly", "GGC": "Gly", "GGA": "Gly", "GGG": "Gly",
    "UAA": "STOP", "UAG": "STOP", "UGA": "STOP"
}




def main():
    if len(sys.argv) != 3:
        sys.exit("Usage: python project.py [file.fasta] [analysis.txt]")

    data = []
    try:
        with open(sys.argv[1]) as file:
            for values in SimpleFastaParser(file):
                data.append(values) # List of tuples (sequence name, sequence)
    except FileNotFoundError:
        sys.exit("File cannot be opened")

    if not data:
        sys.exit("No DNA sequence found.")

    dna_seqs = [d[1] for d in data]
    for seq in dna_seqs:
        if not is_dna(seq):
            sys.exit("Invalid DNA sequence.")

    # Write output
    with open(sys.argv[2], "w") as f:
        for i, d in enumerate(data, start=1):
            dna = d[1]
            # Using coding strand, mRNA is the same except U instead of T
            mrna = dna.replace("T", "U")

            try:
                codons = get_codons(mrna)
            except ValueError:
                sys.exit("Invalid DNA Sequence(s).")

            f.writelines(f"Sequence #{i}: {d[0]}\n"
                         f"Length of DNA: {len(dna)} bp\n"
                         f"DNA Sequence (coding strand): {dna}\n"
                         f"DNA (template strand): {get_template_strand(mrna)}\n"
                         f"Transcript (mRNA): {mrna}\n"
                         f"Protein: {translate(codons)}\n"
                         f"Most Frequent Codon(s): {codon_count(codons)}\n"
                         f"GC Content (coding strand): {get_gc_content(dna):.2f}%\n\n")


def is_dna(dna):
    if re.fullmatch(r"[AGTC]{3,}", dna) and len(dna) % 3 == 0:
        return True
    else:
        return False


def is_mrna(mrna):
    if re.fullmatch(r"[AGUC]{3,}", mrna) and len(mrna) % 3 == 0:
        return True
    else:
        return False
    

def is_codon(codon):
    if codon not in CODON_TABLE:
        return False
    else:
        return True        

def get_template_strand(mrna):
    bases = {"U": "A", "C": "G", "A": "T", "G": "C"}
    template = ""
    if not is_mrna(mrna):
        raise ValueError
    
    for base in mrna:
        template += bases[base]
    return template


def translate(codons):
    protein = []
    for codon in codons:
        if not is_codon(codon):
            raise ValueError
        protein.append(CODON_TABLE[codon])

    return "-".join(protein)


def get_codons(mrna):
    if not is_mrna(mrna):
        raise ValueError
    # Split the mRNA every 3 bases
    # Returns list of codons
    codons = [mrna[i:i + 3] for i in range(0, len(mrna), 3)]
    return codons


def codon_count(codons):
    for codon in codons:
        if not is_codon(codon):
            raise ValueError
        
    sorted_codons = sorted(codons, key=lambda codon: codons.count(codon), reverse=True)
    sorted_codons_count = {codon: codons.count(codon) for codon in sorted_codons}

    highest_count = sorted_codons_count[next(iter(sorted_codons_count))]
    for codon in sorted_codons_count.copy():
        if sorted_codons_count[codon] != highest_count:
            sorted_codons_count.pop(codon)

    counted_codons = []
    for codon in sorted_codons_count:
        counted_codons.append(f"{codon} ({sorted_codons_count[codon]})")

    return ", ".join(counted_codons)


def get_gc_content(dna):
    if not is_dna(dna):
        raise ValueError
    
    count = 0
    for b in dna:
        if b in ["C", "G"]:
            count += 1

    gc_content = round(count / len(dna) * 100, 2)
    return gc_content


if __name__ == "__main__":
    main()
