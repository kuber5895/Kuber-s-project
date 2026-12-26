
import csv
import numpy as np
def  s1 (gene_expression_10_samples):
    with open (gene_expression_10_samples, "r") as file:
        reader = csv.reader(file)
        header = next(reader)
        sample = header[1:]
        genes = []
        expression = []

        for row in reader:
            genes.append(row[0])
            expression.append([float(value) for value in row[1:]])

    matrix = np.array(expression)
    return genes, sample, matrix

genes, samples, matrix = s1("gene_expression_10_samples.csv")

# print(genes)
# print(samples)
# print(matrix)

print("the total number of genes in the file is = ", len(genes), "the total number of samples in the file is = ", len(genes)* len(samples))

a1 = input("which gene you want to know about ?  ").upper()


n = ord(a1) - ord("A") + 1

print(matrix)
n3 = matrix[n -1]
print(matrix[n -1])

a2 = int(input("which sample you want to know about ?  "))
pass


for l in range (len(matrix)):
    print(matrix[l,a2])


print("highest-expressed genes", n3.max())
print("lowest-expressed genes", n3.min())
print("the average value for gene", a1, "is = ", n3.mean())



for i2 in range (len(genes)):
    print("the average value for gene ", i2+1,  "is = ", matrix[i2].mean())


    q1 = matrix[i2].min()
    q2 = matrix[i2].max()
    q4 = q2 - q1
    q3 = ((matrix[i2]-q1)/q4)
    print("the normalised value of gene", i2+1, "is = ", q3)

def  f1 (gene_expression_10x10):
    with open (gene_expression_10x10, "r") as file2:
        reader = csv.reader(file2)
        header = next(reader)
        control = header[1:11]
        treatment = header[11:]
        genes = []
        g1 = []
        g2 = []

        for row in reader:
            genes.append(row[0])
            g1.append([float(value) for value in row[1:11]])
            g2.append([float(value) for value in row[11:]])

    matrix_g1 = np.array(g1)
    matrix_g2 = np.array(g2)

    return genes, control, matrix_g1, matrix_g2, treatment


genes, control, matrix_g1, matrix_g2, treatment = f1 ("gene_expression_10x10.csv")

# print(genes, control, matrix_g1, matrix_g2, treatment)
m1 = []
m2 = []

for i3 in range (len(control)):
    print("the average value for control  ", i3+1,  "is = ", matrix_g1[i3].mean())
    m1.append(matrix_g1[i3].mean())


for i4 in range (len(treatment)):
    print("the average value for treatment  ", i4+1,  "is = ", matrix_g2[i4].mean())
    m2.append(matrix_g2[i4].mean())

for z1  in range(len(genes)):
    for z2 in m1 :
        for z3 in m2:
            z4 = z3 - z2
            print("for gene ", z1, "expression difference is = ", z4)
        if z4 > 0:
            print("expression difference of gene", z1, "is -> increased")
        elif z4 == 0:
            print("expression difference of gene", z1, "is -> constant")
        else:
            print("expression difference of gene", z1, "is -> decreased")

# x1 = matrix_g1/matrix_g2
# print (x1)

for x1  in range(len(genes)):
    print("fold change of gene", x1+1, "is -> ", matrix_g1[i3]/matrix_g2[i4])





        
        







