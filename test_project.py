import pytest

from project import is_dna, is_mrna, is_codon, get_template_strand, translate, get_codons, codon_count, get_gc_content


def test_is_dna():
    assert is_dna("") == False
    assert is_dna("abc") == False
    assert is_dna("A") == False
    assert is_dna("ABC") == False
    assert is_dna("AUC") == False
    assert is_dna("AG") == False
    assert is_dna("AGCTA") == False
    assert is_dna("AGCCUU") == False
    assert is_dna("AGT") == True
    assert is_dna("ATGCAG") == True


def test_is_mrna():
    assert is_mrna("") == False
    assert is_mrna("abc") == False
    assert is_mrna("A") == False
    assert is_mrna("ABC") == False
    assert is_mrna("ATC") == False
    assert is_mrna("AG") == False
    assert is_mrna("AGUCA") == False
    assert is_mrna("AGCCUU") == True
    assert is_mrna("AGU") == True
    assert is_mrna("AUGCAG") == True


def test_is_codon():
    assert is_codon("") == False
    assert is_codon("ABC") == False
    assert is_codon("AAA") == True
    assert is_codon("ATC") == False
    assert is_codon("AUC") == True


def test_get_template_strand():
    assert get_template_strand("AUG") == "TAC"
    assert get_template_strand("CGGCGC") == "GCCGCG"

    with pytest.raises(ValueError):
        get_template_strand("ATG")


def test_translate():
    assert translate(["UAC", "CCG", "CCG", "UAC", "AUC", "UGA"]) == "Tyr-Pro-Pro-Tyr-Ile-STOP"


def test_get_codons():
    assert get_codons("AUU") == ["AUU"]
    assert get_codons("AUUGCG") == ["AUU", "GCG"]
    assert get_codons("UACCCGCCGUACAUC") == ["UAC", "CCG", "CCG", "UAC", "AUC"]


def test_codon_count():
    assert codon_count(["GCC"]) == "GCC (1)"
    assert codon_count(["GCC", "GCC"]) == "GCC (2)"
    assert codon_count(["GCC", "AUG"]) == "GCC (1), AUG (1)"
    assert codon_count(["AUG", "GCC", "CGC"]) == "AUG (1), GCC (1), CGC (1)"


def test_get_gc_content():
    assert get_gc_content("AAA") == 0.00
    assert get_gc_content("GGG") == 100.00
    assert get_gc_content("CCC") == 100.00
    assert get_gc_content("ATCGTT") == 33.33
    assert get_gc_content("GTATAT") == 16.67