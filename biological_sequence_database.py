b1 = input("enter the Sequence ID you wanna add to data base :  ")
c1 = input("enter your Sequence type — DNA/RNA/Protein: ").upper()
e2 = input("enter Organism you wanna study : ")
e3 = input("enter Gene name you wanna study: ")
e4 = input ("enter Researcher/Scientist name :  ")
match c1:
    case "DNA":
        a1 = input("enter the \"DNA\" sequence you wanna add to data base :  ").upper()
    case "RNA":
        d1  = input("enter the \"RNA\" sequence you wanna add to data base :  ").upper()
    case "PROTEIN":
        e1 = input("enter the \"PROTEIN\" sequence you wanna add to data base :  ").upper()

l1 = [b1]
l2 = [e2]
l3 = [e3]
l4 = [e4]

amino_acids = [
    "Alanine",
    "Cysteine",
    "Aspartic acid",
    "Glutamic acid",
    "Phenylalanine",
    "Glycine",
    "Histidine",
    "Isoleucine",
    "Lysine",
    "Leucine",
    "Methionine",
    "Asparagine",
    "Proline",
    "Glutamine",
    "Arginine",
    "Serine",
    "Threonine",
    "Valine",
    "Tryptophan",
    "Tyrosine"
]
for sequence in a1:
    if sequence == "A" or sequence == "T" or sequence == "C" or sequence == "G" :
        continue
    else:
        print("invalid input !!!")
        break
else:
    print("DNA submitted is valid !!!")
    with open('dna_database.txt', 'a') as f:
        f.write(f"{a1}\n")


for sequence2 in d1:
    if sequence2 == "A" or sequence2 == "U" or sequence2 == "C" or sequence2 == "G" :
        continue
    else:
        print("invalid input !!!")
        break
else:
    print("RNA submitted is valid !!!")
    with open('rna_database.txt', 'a') as f2:
        f2.write(f"{d1}\n")


for sequence3 in e1:
    if len(sequence3) >1 :
        for protein in amino_acids:
            if sequence3 in protein:
                with open('protein_database.txt', 'a') as f8:
                        f8.write(f"{d1}\n")
            else:
                raise TypeError("invalid input !!!")





for id in l1 :
    if id == " ":
        raise TypeError("invalid input !!!")
    with open('ID_database.txt', 'r') as r1:
        r2 = r1.read()
        for id2 in r2:
            if id != id2:
                print("valid ID  will enter in the file")
                with open('ID_database.txt', 'a') as wr1:
                    wr1.write(f"{b1}")
            else:
                raise TypeError("ID has already REGISTERED !! ")

for org in l2 :
    if org == " ":
        raise TypeError("invalid input !!!")
    with open('org_database.txt', 'r') as ro1:
        ro2 = ro1.read()
        for ro3 in ro2:
            if org != ro3:
                print("valid ID  will enter in the file")
                with open('org_database.txt', 'a') as wro1:
                    wro1.write(f"{e2}")
            else:
                raise TypeError("organinsm has already REGISTERED !! ")


for gn in l3 :
    if gn == " ":
        raise TypeError("invalid input !!!")
    with open('gn_database.txt', 'r') as go1:
        go2 = go1.read()
        for go3 in go2:
            if gn != go3:
                print("valid ID  will enter in the file")
                with open('gn_database.txt', 'a') as wgo1:
                    wgo1.write(f"{e3}")
            else:
                raise TypeError("gene has already REGISTERED !! ")

v1 = []

m1 = input("what you wanna search from database: ").upper()
m2 = int(input("enter index you wanna search about : "))

match m1:
    case "SEQUENCE ID":
        with open('ID_database.txt', 'r') as k1:
            k2 = k1.read()
            for data in k2:
                idx = k2.split()
                if len(idx) >1:
                    searched_id = idx[m2]
                    print(searched_id)
                    v1.append(searched_id)
    case "DNA":
        with open('dna_database.txt', 'r') as  k3:
            k4 = k3.read()
            for d in k4 :
                d2 = k4.split()
                if len(d2) > 1:
                    searched_dna = d2[m2]
                    print(searched_dna)
                    v1.append(searched_dna)
    case "RNA":
        with open('rna_database.txt', 'r') as  k31:
            k41 = k31.read()
            for d11 in k41 :
                d21 = k41.split()
                if len(d21) > 1:
                    searched_rna = d21[m2]
                    print(searched_rna)
                    v1.append(searched_rna)
    case "PROTEIN":
        with open('protein_database.txt', 'r') as  k32:
            k42 = k32.read()
            for d32 in k42 :
                d23 = k42.split()
                if len(d23) > 1:
                    searched_protein = d23[m2]
                    print(searched_protein)
                    v1.append(searched_protein)
    case "ORGANISM":
        with open('org_database.txt', 'r') as  k34:
            k44 = k34.read()
            for d42 in k44 :
                d42 = k44.split()
                if len(d42) > 1:
                    searched_organism = d42[m2]
                    print(searched_organism)
                    v1.append(searched_organism)
    case "GENE NAME":
        with open('gn_database.txt', 'r') as  k35:
            k45 = k35.read()
            for d25 in k45 :
                d25 = k45.split()
                if len(d25) > 1:
                    searched_gene_name = d25[m2]
                    print(searched_gene_name)
                    v1.append(searched_gene_name)
    case "ALL":
        print(v1)

i1 = input("for which thing you want Sequence statistics : " ).upper()
match i1:
    case "DNA":
        i2 = v1[1]
        print("the length of \"DNA\" is = ", len(i2))
        for i3 in i2 :
            i4 = i3.count("A")
            print(f"the count of \"A\" is = {i4}")
            i5 = i3.count("T")
            print(f"the count of \"T\" is = {i5}")
            i6 = i3.count("C")
            print(f"the count of \"C\" is = {i6}")
            i7 = i3.count("G")
            print(f"the count of \"G\" is = {i7}")
            print("the GC % OF  ", (((i6 + i7)/(i2))*100), "%")
            print("the AT % OF  ", (((i4 + i5)/(i2))*100), "%")
    case "RNA":
        i2 = v1[2]
        print("the length of \"RNA\" is = ", len(i2))
        for i3 in i2 :
            i4 = i3.count("A")
            print(f"the count of \"A\" is = {i4}")
            i5 = i3.count("U")
            print(f"the count of \"T\" is = {i5}")
            i6 = i3.count("C")
            print(f"the count of \"C\" is = {i6}")
            i7 = i3.count("G")
            print(f"the count of \"G\" is = {i7}")
            print("the GC % OF  ", (((i6 + i7)/(i2))*100), "%")
            print("the AU % OF  ", (((i4 + i5)/(i2))*100), "%")

with open('backup.txt', 'a') as y1:
    y1.write(f"sequence_id: {b1}, sequence: {c1}, organism: {e2}, gene_name: {e3}, researcher_name: {e4}\n")

y2 = input(" which file you wanna update :  ")
match y2:
    case"id":
        with open('ID_database.txt', 'r') as y3:
            y4 = y3.read()
            print(y4)
    case "dna":
        with open('dna_database.txt', 'r') as y5:
            y6 = y5.read()
            print(y6)
    case "rna":
        with open('rna_database.txt', 'r') as y7:
            y8 = y7.read()
            print(y8)
    case "protein":
        with open('protein_database.txt', 'r') as y9:
            y10 = y9.read()
            print(y10)
    case "organism":
        with open('org_database.txt', 'r') as y11:
            y12 = y11.read()
            print(y12)
    case "gene_name":
        with open('gn_database.txt', 'r')  as y13:
            y14 = y13.read
            print(y14)

g1 = input("enter the input you wanna update : ").upper()
s1 = input("enter the output you wanna update : ").upper()

match y2:
    case"id":
        with open('ID_database.txt', 'r') as y31:
            g2 = y31.read()
            for g3 in g2:
                g4 = g3.split()
                g5 = int(g4.find(g1))
            g2 = g4.replace(g1, s1, g5)
            with open("ID_database.txt", "w") as file:
                file.write(g2)
    case "dna":
        with open('dna_database.txt', 'r') as y51:
            g21 = y51.read()
            for g31 in g21:
                g41 = g31.split()
                g51 = int(g41.find(g1))
                with open("dna_database.txt", "w") as file1:
                    file1.write(g21)

            
    case "rna":
        with open('rna_database.txt', 'r') as y71:
            g22 = y71.read()
            for g32 in g22:
                g42 = g32.split()
                g52 = int(g42.find(g1))
                with open("rna_database.txt", "w") as file2:
                    file2.write(g22)

            
    case "protein":
        with open('protein_database.txt', 'r') as y91:
            g23 = y91.read()
            for g33 in g23:
                g43 = g33.split()
                g53 = int(g43.find(g1))
                with open("protein_database.txt", "w") as file3:
                    file3.write(g23)

            
    case "organism":
        with open('org_database.txt', 'r') as y111:
            g24 = y111.read()
            for g34 in g24:
                g44 = g34.split()
                g54 = int(g44.find(g1))
                with open("org_database.txt", "w") as file4:
                    file4.write(g24)




            
    case "gene_name":
        with open('gn_database.txt', 'r')  as y131:
            g25 = y131.read()
            for g35 in g25:
                g45 = g35.split()
                g55 = int(g45.find(g1))
                with open("gn_database.txt", "w") as file5:
                    file5.write(g25)




            


        


    

    
        
    

    
    
