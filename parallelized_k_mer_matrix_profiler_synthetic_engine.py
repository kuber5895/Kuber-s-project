import numpy as np
#  my feature 1
print("2-Bit Sequence Vectorization & Quality Filtering")

SENTINEL_MASK = 255  # this limits the output of data in a input
FORWARD_LOOKUP = np.full(256, SENTINEL_MASK, dtype=np.uint8) #What it creates: An array of 256 slots, with every single slot initially filled with 255
FORWARD_LOOKUP[ord("A")] = FORWARD_LOOKUP[ord("a")] = 0
FORWARD_LOOKUP[ord("C")] = FORWARD_LOOKUP[ord("c")] = 1
FORWARD_LOOKUP[ord("G")] = FORWARD_LOOKUP[ord("g")] = 2
FORWARD_LOOKUP[ord("T")] = FORWARD_LOOKUP[ord("t")] = 3
REVERSE_LOOKUP = {0: "A", 1: "C", 2: "G", 3: "T", SENTINEL_MASK: "N"} #A simple dictionary for decoding numbers back into readable text.

def encode(x = str):
    x2 = x.strip()
    x3 = x2.encode('ascii')
    x4 = np.frombuffer(x3, dtype=np.uint8) 
    x5 = FORWARD_LOOKUP[x4]
    return x5

x6 = input("enter your DNA - ").upper()
x7 = encode(x6)
print("DNA in binary code - ", x7)

def b1(b2:str):
    b3 = b2.strip()
    b4 = b3.encode('ascii')
    b5 = np.frombuffer(b4, dtype=np.uint8)
    print("DNA coded in ASCII encoding", b5)
    b6 = b5-33
    
    return b6

x8 = b1(x6)
print("error score of submitted DNA", x8)



def q1(
    x7: np.ndarray,
    x8: np.ndarray,
    q2: int = 20,
    q3: int = 255,


) -> np.ndarray:
    q4 = x7.copy()
    q5 = x8 < q2
    print("truth table for submitted DNA", q5)
    q4[q5] = q3
    return q4

w1 = q1(x7, x8)
print("error free DNA", w1)

print("feature 2 = Zero-Copy Strided K-Mer Extractor")
def d(
    x7 : np.ndarray, k: int = 3, sentinel: int = 255
) -> np.ndarray:
    n = len(x7)
    if n < k:
        return np.empty((0, k), dtype=np.uint8)
    num_windows = n - k + 1
    element_bytes = x7.strides[0]

    shape = (num_windows, k)
    strides = (element_bytes, element_bytes)

    kmer_matrix = np.lib.stride_tricks.as_strided(
        x7, shape=shape, strides=strides
    )

    has_sentinel = np.any(kmer_matrix == sentinel, axis=1)

    clean_kmer_matrix = kmer_matrix[~has_sentinel]

    return clean_kmer_matrix

c1 = d(x7)
print(c1)

def e1(kmer_matrix: np.ndarray) -> np.ndarray:
    if kmer_matrix.size == 0:
        return np.array([], dtype=np.uint64)

    # Correctly extract the number of columns (k-mer length)
    e2 = kmer_matrix.shape[1]

    e3 = 4 ** np.arange(e2 - 1, -1, -1, dtype=np.uint64)
    e4 = np.dot(kmer_matrix, e3)
    return e4

m1 = e1(c1)
print("Base-4 Polynomial Hash for every k-mer window in your DNA sequence.", m1)


print("feature 3")
def r1 (r2:np.ndarray, r3: str = "l1") -> np.ndarray:
    r5 = r2.astype(np.float64)
    if r3 == "l1" :
        r6 = np.sum(r5)
    elif r3 == "l2" :
        r6 = np.sum(r5**2)
    else:
        raise TypeError("invalid input")

    if r3 == "l1" :
        r7 = r5/r6
    elif r3 == "l2" :
        r7 = np.sqrt(r6)

    return r7

j2 = input("which method you wanna choose for - option 1 or option 2")
1 == "l1"
2 == "l2"
j3 = r1(x7, j2)

def t1 (t2:np.ndarray, t3:np.ndarray, t4: str = "cosine") -> float:
    t5 = t2 - t3
    if t4 == "euclidean":
        return(np.sqrt(np.sum(t5**2)))
    elif t4 == "cosine":
        t6 = np.dot(t2, t3)
        t7 = np.linalg.norm(t2)
        t8 = np.linalg.norm(t3) 
        t9 = t6/t7+t8
        return float(1-t9)
    elif t4 ==  "braycurtis":
        t10 = np.sum(np.abs(t2-t3))
        t11 = np.sum(t2+t3)
        return(t10/t11)

j4 = input("enter first strain - ")
j5 = input("enter second strain - ")
j8 = encode(j4)
j9 = encode(j5)
j6 = input("the method you wanna choose \"cosine\" or \"euclidean\" or \"braycurtis\" -> ")
j7 = t1(j8, j9, j6)
print(j7)


def b1(b2:np.ndarray, b3:str = "cosine") -> np.ndarray:
    b4 = b2.shape[0]
    if b3 == "cosine":
        b4 = np.linalg.norm(b2, axis = 1, keepdims=True)
        b5 = b2/b4
        b6 = np.dot(b5, b5.T)
        b7 = 1-b6
        b7 = np.clip(b7, 0.0, 1.0)
        return b7
    elif b3 ==  "euclidean":
        b8 = np.sum(b2**2, axis=1, keepdims=True)
        b9 = np.dot(b8, b8.T)
        b10 = b8 + b8.T - 2*b9
        b11 = np.sqrt(np.maximum(b10, 0.0))
        np.fill_diagonal(b11, 0.0)
        return b11

o1 = input("enter the DNA strain - ")
o2 = encode(o1)
o3 = input("the method you wanna choose \"cosine\" or \"euclidean\"")
o4 = b1(o2, o3)
print(o4)
