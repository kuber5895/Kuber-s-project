
s1 = input ("enter Reference DNA : ").upper()

s2 = int(input("how much samples you wanna compare : "))


with open('database.txt', 'w') as g:
    for i in range(s2):
        v1 = input(f"enter sample {i+1} : ").strip().upper()
        g.write(f"{v1}\n")  # Add newline so each strand is on its own line

l1 = []
l2 = []
l3 =[]
l4 = []
with open('database.txt', 'r') as a1 :
    for data in a1:
        words = data.split()
        for dna_sample in (words):
                if len(dna_sample) == len(s1):
                    for k in range(len(s1)):
                        if dna_sample[k] != s1[k]:
                            p1 = (f"mutation in {dna_sample} is at position{k} and codon mutated is {dna_sample[k]}")
                            print(p1)
                            l1.append(f"{k+1}, {dna_sample[k]}")
                            l3.append(f"{k+1}")
                            l4.append(f"{dna_sample[k]}")
                            l2.append(f"{dna_sample}")
                else:

                    print(f"Skipping {dna_sample}: Length mismatch ({len(dna_sample)} vs {len(s1)})")

print(l1)
l3=[]
for bc in l1:
    a = l1.count(bc)
    if a >1:
            print(bc)
            for dna in l2:
              if len(dna) == len(s1):
                  x1, x2 = bc.split(",")
                  x1 = int(x1)
                  x2 = x2.strip()
                  if dna[x1-1] == x2:
                      print(f"{dna} has common mutation at {x1}")
                  



for bc2 in l1:
    a2 = l1.count(bc2)
    if a2 == 1:
        for dna in l2:
            if len(dna) == len(s1):
                y1, y2 = bc2.split(",")
                y1 = int(y1)
                y2 = y2.strip()
                if dna[y1-1] == y2:
                    print(f"{dna} has unique mutation at {y1}")

 
            
            
        




