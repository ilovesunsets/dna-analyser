# DNA Analyser
#### Video Demo: https://youtu.be/iQ2MDmKZeqs?si=5M-aojLmBM6pdbnR

This code is for analysing DNA sequences from ```.fasta``` files. It outputs the following for each sequence:
```
# Sequence # : name of DNA sequence
Length of DNA: # In bp
DNA Sequence (coding strand): # This is the input
DNA (template strand): # Complementary DNA strand
Transcript (mRNA): 
Protein: # Abbreviated sequence of amino acids, including START codon as Met (methionine) and STOP codon
Most Frequent Codon(s): # Including number of occurences
GC Content (coding strand): # Percentage
```

## `project.py`
### Main Function
It runs using ```python project.py dna_seq.fasta output.txt```. Command-line arguments are verified using `sys`. If everything is correct then the name of the DNA sequence and the DNA itself is stored in a list called `data`.

Since I learned `.fasta` files contain _**coding strands**_ (not template strands, as I was used to in A Level Biology), the messenger RNA (mRNA) is directly found by replacing T (thymine) bases with U (uracil).

The data from the `.fasta` file is stored in a list of tuples. Iterating over each of the DNA sequences in the input file, data is outputted via f-strings in a text file, as I thought it would be easier to go through compared to the terminal.

### Functions `is_dna` and `is_mrna`
This verifies, using regex, that all the characters are DNA bases in the sequences. It also ensures that there are no 'base addition/deletion mutations' by checking that the length of bases is divisible by three to give a whole number of codons (triplets of bases).

The same thing for verifying mRNA. This is used in the other functions relying on mRNA so they are independent in case I decide to use them in other biology-related projects.

### Function `get_template_strand`
Initially, this was the transcription function, but I changed it to instead get the template strand directly from the mRNA instead of going from coding strand -> mRNA -> template strand, it goes in the reverse order of the biological processes.

As the mRNA has complementary base pairing with the template strand, I made a dictionary to replace the relevant bases and iterated over them to form the template strand. 

### Functions `translate` and `get_codons`
Translation that happens in the ribosome is simulated by converting codons to amino acids using the global `CODON_TABLE`. I could've put `get_codons` in `translate`, however I prefer that it raises its error separately in `main()`. To keep the design simple, I chose the three letter abbreviations of the amino acids, connected by a `-`.

Codons are made and stored in a list using list comprehension to keep it short.

### Function `codon_count` and `get_gc_content`
By first sorting the codons according their count, I remove all the ones that don't have the highest count. They are displayed simply in the format `codon (number of its occurrences)`.

GC content is calculated for the inputted DNA sequence; simple maths. Returned as an integer and formatted to 2 d.p.

## `test_project.py`
Mostly concentrated on simple unit tests, including edge cases, to test all the functions individually.

## `requirements.txt`
This contains the pip-installable libraries for the programme to be able to run.