print("********** WELCOME TO MY PROGRAMME **********")
a1 = input(" ENTER YOUR REFERENCE \" DNA \" : ")
b1 = int(input(" how many strands of DNA you wanna test "))
l1 = []
for i in range(b1):
    q1 = input("enter your DNA strand you wanna test : ")
    i -1
    l1.append(q1.upper())

l2 = []
    
for k in l1:
    if k != a1 :
        print("MUTATED strand", k)
        l2.append(k.upper())
    else:
        print("no mutation detected !!!!")


m3 = []
for k in l2:
    if k != a1.upper():
        print(f"{k} has mutation")
        for i2 in range(len(a1)):
            if a1.upper()[i2] != k[i2]:
                print(k, ": Mutation at position of ", k, ":", i2)
                with open('mutation_records.py', 'a') as r:
                    r.write(f"{k}: Mutation at position of {k} : {i2}\n")
                m3.append(i2)
            else:
                print("MATCH")
            


print(m3)

m4 = []
for k in l2:
    if k != a1:
        print(f"{k} has mutation")
    for i3 in range(len(a1)):
        if a1.upper()[i3] == k[i3]:
            print(f"the common strand in {k} according to {a1} is {k[i3]}")
            with open('mutation_records.py', 'a') as r:
                r.write(f"{k}: Mutation at position of {k} : {i3}\n")
















# != k:
#                 for z2 in k:
#                     if z1 == z2:
#                         print(a1, z1)
#                     else:
#                         print("hghjghj")
