a1 = input ("enter your reference DNA ? ")
b1 = input ("enter your mutated DNA ? ")
for i in a1:
    if i == "a" or i == "t" or i == "c" or i == "g" or i == "u":
        print("the entered reference DNA is valid")
    else:
        print("INVALID INPUT !!!!")

for i in b1:
    if i == "a" or i == "t" or i == "c" or i == "g" or i == "u":
        print("the entered mutated DNA is valid")
    else:
        print("INVALID INPUT !!!!")

c1 = input ("you wanna Check whether lengths of reference DNA and mutated DNA are equal ? ")

d1 = (len(a1) == len(b1))
if d1 == True:
    print("the length of reference and mutated DNA is equal")
else:
    print("INVALID INPUT !!!!")

l3 = []
e1 = input("wanna  Compare nucleotide by nucleotide ? ")
match e1:
    case "yes":
        for i in range (len(a1)):
            if a1[i] == b1[i]:
                print("Match")
            else:
                print("Mutation at position", i+1)
                l3.append(i)
    case "no":
        print("INVALID INPUT !!!!")


print("so far we know that your submitted \"refenrence DNA\" is = ", a1.upper(), " your submitted \"mutated DNA\" is = ", b1.upper())
print("the point where DNA gets mutated is ", len(l3)+1)

        
e2 = input("wanna calculate total mutations ? ")
if e2 == "yes":
    print("the total number of mutation is = ", len(l3))
else:
    print("INVALID INPUT !!!!")

e3 = input("wanna calculate total percentage of  mutations ? ")
if e3 == "yes":
    print("the total percentage of  mutation is = ", (len(l3)/len(b1))*100,"%")
else:
    print("INVALID INPUT !!!!")


e4 = input ("wanna classify the subsitutions ? ")
for v1 in l3 :
    if e4 == "yes":
        print("Original: ", a1[v1].upper(),"\nMutated: ", b1[v1].upper())
    else:
        print("INVALID INPUT !!!!")

    