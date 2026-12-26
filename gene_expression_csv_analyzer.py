import csv

with open('gene_expression_100.csv', 'r') as f:
    f2 = csv.DictReader(f)
    with open('gene_expression_100_genes.csv', 'w') as f3:
        title = ['Gene', 'Control', 'Treatment']
        f4 = csv.DictWriter(f3, title, delimiter= '\t')
        f4.writeheader()
        for gene in f2:
            del gene['Control']
            del gene['Treatment']
            f4.writerow(gene)

with open('gene_expression_100.csv', 'r') as x:
    c1 = csv.DictReader(x)
    with open('gene_expression_100_control.csv', 'w') as wx:
        title2 = ['Gene', 'Control', 'Treatment']
        c2 = csv.DictWriter(wx, title2, delimiter= '\t')
        c2.writeheader()
        for data in c1:
            del data['Treatment']
            del data['Gene']
            c2.writerow(data)

with open('gene_expression_100.csv', 'r') as x1:
    c11 = csv.DictReader(x1)
    with open('gene_expression_100_treatment.csv', 'w') as wx1:
        title21 = ['Gene', 'Control', 'Treatment']
        c12 = csv.DictWriter(wx1, title21, delimiter= '\t')
        c12.writeheader()
        for data1 in c11:
            del data1['Control']
            del data1['Gene']
            c12.writerow(data1)



with open('gene_expression_100_treatment.csv', 'r') as q1:
    q2 = csv.reader(q1)
    with open('gene_expression_100_control.csv', 'r') as q3:
        q4 = csv.reader(q3)
        with open('gene_expression_100_fold_change.txt', 'w') as q5:
            for treatment in q2:
                if len(treatment) > 1:
                    for control in q4:
                        if len(control) > 1:
                         t_val = float(treatment[1])
                         c_val = float(control[1])
                         if c_val != 0:
                          fold_change = (t_val/c_val)
                          line = (f"{treatment[0]} vs {control[0]}: {fold_change:.2f}\n")
                          q5.write(line)

import csv

# Open treatment file
with open('gene_expression_100_treatment.csv', 'r') as q1:
    q2 = list(csv.reader(q1))  # Convert to list so we can iterate

    # Open control file
    with open('gene_expression_100_control.csv', 'r') as q3:
        q4 = list(csv.reader(q3))  # Convert to list so it doesn't get exhausted

        # Open output file OUTSIDE the loops so it doesn't constantly overwrite
        with open('gene_expression_100_fold_change.txt', 'w') as q5:
            
            for treatment in q2:
                if len(treatment) > 1:  # Ensure row isn't empty
                    for control in q4:
                        if len(control) > 1:
                            
                            # Assuming row[0] is Gene Name and row[1] is the Value
                            t_val = float(treatment[1])
                            c_val = float(control[1])
                            
                            if c_val != 0:  # Prevent division by zero
                                fold_change = t_val / c_val
                                
                                # Write formatted string to file
                                line = f"{treatment[0]} vs {control[0]}: {fold_change:.2f}\n"
                                q5.write(line)

import csv

# 1. Read files into lists
with open('gene_expression_100_treatment.csv', 'r') as q1:
    q2 = list(csv.reader(q1))

with open('gene_expression_100_control.csv', 'r') as q3:
    q4 = list(csv.reader(q3))

# 2. Skip headers if they exist (checks if first row contains non-numeric text)
if q2 and not q2[0][1].replace('.', '', 1).isdigit():
    q2 = q2[1:]  # Drop the header row

if q4 and not q4[0][1].replace('.', '', 1).isdigit():
    q4 = q4[1:]  # Drop the header row

# 3. Compute and write results
with open('gene_expression_100_fold_change.txt', 'w') as q5:
    count = 0
    for treatment in q2:
        # Skip empty rows or rows without at least 2 columns
        if len(treatment) < 2:
            continue
            
        for control in q4:
            if len(control) < 2:
                continue
                
            try:
                # Convert strings to floats
                t_val = float(treatment[1])
                c_val = float(control[1])
                
                if c_val != 0:
                    fold_change = t_val / c_val
                    q5.write(f"{treatment[0]} vs {control[0]}: {fold_change:.2f}\n")
                    count += 1
            except ValueError:
                # Silently skip any row that can't be converted to a float
                continue

print(f"Done! Successfully wrote {count} calculations to gene_expression_100_fold_change.txt")                       