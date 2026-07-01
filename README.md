# DNA Analyser
#### Video Demo: 

This code is for analysing DNA sequences from ```.fasta``` files. It outputs the following:
```DNA Sequence (coding strand): # This is the input
DNA (template strand): # Complementary DNA strand
Transcript (mRNA): 
Protein: # Abbreviated sequence of amino acids, including STOP codon
Most Frequent Codon(s): 
```

### Features to be Added
1. GC content of the coding strand
2. Number of occurences of most frequent codon(s)
3. Length of DNA sequence that is being analysed

## Main Function
It runs using ```python project.py dna_seq.fasta output.txt```. Command-line arguments are verified using `sys`. If everything is correct then the name of the DNA sequence and the DNA itself is stored in a list called `data`.

Since I learned `.fasta` files contain _**coding strands**_ (not template strands, as I was used to in A Level Biology), the messenger RNA (mRNA) is directly found by replacing T (thymine) bases with U (uracil).

Iterating over each of the DNA sequences in the input file, data is outputted via f-strings in a text file, as I thought it would be easier to go through compared to the terminal.

## Functions `is_dna` and `is_mrna`
This verifies, using regex, that all the characters are DNA bases in the DNA sequences. It also ensures that there are no 'base addition/deletion mutations' by checking that the length of bases is divisible by three to give a whole number of codons (triplets of bases).

The same thing for mRNA, except not using regex—made more sense in my head. This is used in the other functions relying on mRNA so they are independent in case I decide to use them in other biology-related projects.

## Function `get_template_strand`
Initially, this was the transcription function, but I changed it to instead get the template strand directly from the mRNA instead of going from coding strand -> mRNA -> template strand; going in the reverse order of the biological processes.

As the mRNA has complementary base pairing with the template strand, I made a dictionary to replace the relevant bases and iterated over them to form the template strand. 

## Functions `translate` and `get_codons`
Translation that happens in the ribosome is simulated by converting codons to amino acids using the global `CODON_TABLE`. I could've put `get_codons` in `translate`, however I prefer that it raises its error separately in `main()`. To keep the design simple, I chose the three letter abbreviations of the amino acids.

Codons are made and stored in a list using list comprehension to keep it short.

## Function `codon_count`
...