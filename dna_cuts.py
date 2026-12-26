s1 = input(" enter your enzyme you wanna register: ")
s2 = input("enter recognition sites of registered enzyme: ")

with open('storage_unit for_enzymes.txt', 'a') as f:
    f.write(f"the enzyme {s1} has recognition site of {s2}\n")

s3 = input("ENTER \"DNA\" strand you want to search about : ").upper()

a1 = open('storage_unit for_enzymes.txt', 'r')
print(a1)
b1 = a1.read()
for info in b1:
    words = b1.split()
    if len(words) >= 8:
        enzyme = words[3]
        set = words[7]
        x1 = s3.find(set.upper())
        frag1 = s3.split[:x1]
        frag2 = s3.split[x1:]
        print(f"the resultant of {enzyme} enzyme are as follows :- ")
        print(f"the fragment \"1\" is {frag1} and fragment \"2\" is {frag2}")
        print("the length of fragment \"1\" is = ", len(frag1), "and the length of fragment \"2\" is = ", len(frag2))
    

