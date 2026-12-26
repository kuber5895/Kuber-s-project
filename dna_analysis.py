print("***** WELCOME TO DNA ANALYSIS SYSTEM *****")
a = input("ENTER YOUR \"DNA\" for  analysis : ")
print(a.upper())
for i1 in a :
    if i1 == "a" or i1 == "t" or i1 == "c" or i1 == "g":
        continue
    else:
        print("INVALID INPUT")
        break
else:
    print("the entered DNA sequence is valid")
    a1 = input("DO YOU WANNA CHECK THE LENGTH OF DNA SEQUENCE ? ")
    if a1 == "yes":
        print("THE LENGTH OF DNA SEQUENCE SUBMITTED IS = ", len(a))
    else:
        raise TypeError ("invalid input !!!")
    a2 = input("DO YOU WANNA COUNT \"A, T, G, C\" IN DNA SEQUENCE ? ")
    if a2 == "yes":
        print("the number of \"ADININE\" strand in DNA is =",  a.count("a"), "the number of \"THYMINE\" strand in DNA is =",  a.count("t"), "the number of \"GAUNINE\" strand in DNA is =",  a.count("g"), "the number of \"CYTOSINE\" strand in DNA is =",  a.count("c"))
    else:
        raise TypeError ("invalid input !!!")
    a3 = input("wanna Calculate CG% ")
    b1 = a.count("g")
    b2 = a.count("c")
    b3 = len(a)
    if a1 == "yes":
        print("GC content = ", ((b1 + b2)/(b3))*100)
    else:
        raise TypeError ("invalid input !!!")
    a4 = input("wanna Calculate AT% ")
    c1 = a.count("a")
    c2 = a.count("t")
    c3 = len(a)
    if a1 == "yes":
        print("AT content = ", ((c1 + c2)/(c3))*100)
    else:
        raise TypeError ("invalid input !!!")
    a5 = input("DO YOU WANNA COUNT frequency of  \"A, T, G, C\" IN DNA SEQUENCE ? ")
    if a5 == "yes":
        print("the frequency of \"ADININE\" strand in DNA is =",  (a.count("a")/(b3))*100, "%", "the frequency of \"THYMINE\" strand in DNA is =",  (a.count("t")/(b3))*100, "%", "the frequency of \"GAUNINE\" strand in DNA is =",  (a.count("g")/(b3))*100, "%", "the frequeny of \"CYTOSINE\" strand in DNA is =",  (a.count("c")/(b3))*100, "%")
    else:
        raise TypeError ("invalid input !!!")
    a6 = input("which specific nucleotide you wanna find ??  ")
    if a6 == "a" :
        print("you can find \"Adenine\" in codon = ", a.find("a"))
    elif a6 == "t":
        print("you can find \"Thymine\" in codon = ", a.find("t"))
    elif a6 == "c":
        print("you can find \"Cytosine\" in codon = ", a.find("c"))
    elif a6 == "g":
        print("you can find \"Guanine\" in codon = ", a.find("g"))
    else:
        print ("invalid !!!")
    d1 = input("which specific subsequence you wanna find ??")
    print("you can find \"subsequence\" in codon = ", a.find(d1))
    d2 =  input("wanna generate reverse sequence of registered DNA")
    if d2 == "yes":
        print("reverse sequence of registered DNA is = ", a[::-1].upper())
    else:
        print("INVALID INPUT !!!!")
    d3 =  input("wanna generate complementory sequence of registered DNA")
    if d3 == "yes":
        print("complementory sequence of registered DNA is = ", a.replace("t", "u").upper())
    else:
        print("INVALID INPUT !!!!")
    e1 = a.replace("t", "u").upper()
    e2 =  input("wanna generate reverse sequence of complementory DNA")
    if e2 == "yes":
        print("reverse sequence of complementory DNA is = ", e1[::-1].upper())
    else:
        print("INVALID INPUT !!!!")  




 


