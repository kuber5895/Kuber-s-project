s1 = input(" enter your enzyme you wanna register: ")
s2 = input("enter recognition sites of registered enzyme: ")
with open('storage unit of enzymes and recognition sites.txt', 'a') as f:
    f.write(s1)
    f.write(" ")
    f.write(s2)
    f.write(" \n ")

s3 = input("ENTER \"DNA\" strand you want to search about : ")
a1 = open('storage unit of enzymes and recognition sites.txt', 'r')
# print(a1)
b1 = a1.read()
# print(b1)
for info in b1:
    xite= info.split()
    site = s3.find(xite)
    if site != -1:
        # print(f"Enzyme name: {enzyme}")
        print(f"Recognition site: {site}")
        print(f"Index: {xite}")
        print()
a1.close()


# for q1 in l1 :
#     if q1 != s3:
#         print("PLEASE WAIT !!!!!")
#         for i in range(len(s3)):
#             if q1[i] == s3[i]:
#                 print(f"recognition site in registered DNA is at = \"{i}\"")
#             else:
#                 print("recognition site is not present in registered DNA ")
    