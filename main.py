import random
from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis
#(can you skip this?)lib-imp cant skip, random is needed so mutations happen by luck like real nature
#Bio lib cant skip too or  you need to write whole codon table by hand


# Example input templates you can use:
# 1. dna: ATGGCCATGGCGCCCAGAACTGAGATCAATAGTACCCGTATTAACGGGTGA , gens: 8
# 2. dna: ATGGGCATTGTGGAACAATGCTGTACCAGCATCTGCTCCCTCTACCAGCTGGAGAACTACTGCAACTAG , gens: 10
# 3. dna: ATGGATGATGATGAGGAAGATGATGAGGATTGA , gens: 6

dna_text = input("enter starting dna: ").strip().upper()
#strip: removes extra spaces typed by user
#upper: converts lowercase (a) into uppercase (A)

gens = int(input("how many generations: ").strip())
bases = ["A", "T", "G", "C"]

first_seq = Seq(dna_text)
first_protein = str(first_seq.translate(to_stop=True))
#biology: Seq reads DNA in groups of 3 bases (codons) and turns them into amino acids

print("starting healthy protein:", first_protein)
print("-" * 50)

for g in range(1, gens + 1):
    roll = random.randint(1, 10)

    # Handle point mutation, frameshift deletion, or clean copy
    if roll <= 5:
        spot = random.randint(0, len(dna_text) - 1)
        old_base = dna_text[spot]
        new_base = random.choice(bases)
        dna_text = dna_text[:spot] + new_base + dna_text[spot + 1:]
        event = f"point swap at spot {spot} ({old_base}->{new_base})"
    elif roll == 6:
        spot = random.randint(0, len(dna_text) - 1)
        deleted = dna_text[spot]
        dna_text = dna_text[:spot] + dna_text[spot + 1:]
        event = f"FRAMESHIFT deletion at {spot} (lost {deleted})"
    else:
        event = "clean copy (no mutation)"

    seq_obj = Seq(dna_text)
    prot_str = str(seq_obj.translate(to_stop=True))

    # Evaluate mutation effect on the resulting protein
    if prot_str == first_protein:
        effect = "silent (protein is still exact same)"
    elif len(prot_str) < len(first_protein) // 2:
        effect = "BROKEN (early stop codon cut it short)"
    else:
        effect = "missense (protein shape/sequence changed)"

    print("Gen", g, "->", event)
    print("   result:", effect)
    print("   protein chain:", prot_str)

    if len(prot_str) > 0:
        analysed = ProteinAnalysis(prot_str)
        weight = analysed.molecular_weight()
        print("   molecular weight:", round(weight, 1), " Da")

    if len(prot_str) < 4:
        print("cell died at gen", g, "because the protein broke completely")
        break

#Under MIT license 2026