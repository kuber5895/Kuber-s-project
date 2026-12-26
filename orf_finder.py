import numpy as np
import csv

num_strains = int(input("how many strains you wanna sequence? "))
sequences = []

valid_bases = {"A", "T", "C", "G", "U"}

for i in range(num_strains):
    a1 = input(f"ENTER THE SEQUENCE #{i + 1}:\n").upper()
    
    # Check each character once
    for char in a1:
        if char in valid_bases:
            print(char, "is valid nucleotide")
        else:
            print(char, "is invalid nucleotide")
            
    sequences.append(a1)

print(sequences)
seq_2d = np.array([list(seq) for seq in sequences])
print(seq_2d)

with open('sequence.txt', 'w') as f:
    f.write("{a1}\n")

z1 = input("do you wanna find Nucleotide Analysis  ?").capitalize()
y2 = []
y3 =[]

if z1 == "Yes":
    for strain in sequences:
        z2 = strain.count("A")
        z3 = strain.count("T")
        z4 = strain.count("C")
        z5 = strain.count("G")
        z6 = strain.count("U")
        z9 = z2+z3+z4+z5+z6
        y2.append(z2)
        y2.append(z3)
        y2.append(z4)
        y2.append(z5)
        y2.append(z6)
        y2.append(z9)
        print(y2)
        if  y2[0] == z2:
            print("the most frequent repeating nucleotide  in strain {strain} is \"A\" ")
        elif y2[1] == z3:
            print("the most frequent repeating nucleotide  in strain {strain} is \"T\" ")
        elif y2[2] == z4:
                    print("the most frequent repeating nucleotide  in strain {strain} is \"C\" ")
        elif y2[3] == z5:
                    print("the most frequent repeating nucleotide  in strain {strain} is \"G\" ")
        elif y2[4] == z6:
                    print("the most frequent repeating nucleotide  in strain {strain} is \"U\" ")

        print("length of sequence {strain} is = ", len(strain), "and the nucleotide count in the starin {strain} is \n \"A\" = ", z2, " \n \"T\" =", z3, " \n \"C\" = ", z4, " \n \"G\" = ", z5, " \n \"U\" = ", z6)
        z8 = (z4+z5/z9)*100
        y1 = (z2+z3/z9)*100
        print("the GC content in {strain} is {z8}")
        print("the AT content in {strain} is {z8}")

else:
    raise TypeError("inappropiate input")

for strain2 in sequences:
      q1 = strain2[0:3]
      q2 = strain2[4:7]
      q3 = strain2[8:11]
 
print ("the first three frames of the strain are", q1, q2, q3)

for strain3 in sequences:
      b1 = strain3[-3:]
      b2 = strain3[-7:-4]
      b3 = strain3[-11:-8]
      print ("the last three frames of the strain are", b1, b2, b3)
 









    