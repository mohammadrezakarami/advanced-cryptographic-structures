import numpy as np
import itertools

# Input information
G = np.array([[0, 0, 0, 1, 0, 1, 1],
              [0, 1, 0, 1, 1, 0, 1],
              [1, 0, 1, 0, 0, 1, 0],
              [0, 0, 1, 1, 1, 1, 0]])

H = np.array([[0, 1, 1],
              [1, 1, 0],
              [1, 1, 1],
              [0, 0, 1],
              [0, 1, 0],
              [1, 0, 0],
              [1, 0, 1]])

S = np.array([[0, 0, 1, 0],
              [0, 1, 0, 0],
              [1, 1, 1, 0],
              [1, 1, 1, 1]])

P = np.array([[0, 0, 1, 0, 0, 0, 0],
              [0, 1, 0, 0, 0, 0, 0],
              [0, 0, 0, 0, 0, 1, 0],
              [1, 0, 0, 0, 0, 0, 0],
              [0, 0, 0, 1, 0, 0, 0],
              [0, 0, 0, 0, 1, 0, 0],
              [0, 0, 0, 0, 0, 0, 1]])

cipher = np.array([1, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 1, 1, 0, 1, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1, 0, 0, 1, 1, 1, 1, 1, 0])

n = G.shape[1]  
k = G.shape[0]  
S_inv = np.linalg.inv(S).astype(int) % 2
P_inv = np.linalg.inv(P).astype(int) % 2



def hamming_weight(vector):
    return np.sum(vector)

# Generate all codewords

G1 = (S @ G @ P) % 2
def generate_codewords(G1):
     
    codewords = []
    binary_vectors = np.array(list(itertools.product([0, 1], repeat=k)))
    
    for v in binary_vectors:
        codeword = (v @ G1) % 2  
        codewords.append(codeword)
    
    return np.array(codewords)


# Generate d_min
codewords = generate_codewords(G1)
weights = [hamming_weight(c) for c in codewords if hamming_weight(c) > 0]
d_min = min(weights)
t = int((d_min - 1) // 2)

# Generate error vectors
def generate_error_vectors(n, t):
    error_vectors = np.array(list(itertools.product([0, 1], repeat=n)))

    error_vectors = np.array([e for e in error_vectors if hamming_weight(e) <= t])

    return np.array(error_vectors)

# Generate error vectors with corrected length
error_vectors = generate_error_vectors(n, t)

# Generate LUT
def generate_lut(H, error_vectors):
    lut = {}
    for e in error_vectors:
        syndrome = tuple(np.mod(np.dot(e, H), 2))  # Corrected shape alignment
        lut[syndrome] = e
    return lut


lut = generate_lut(H, error_vectors)

# Generate Syndrome decoding
def syndrome_decode(y_vec, H, lut):
    syndrome = tuple(np.mod(np.dot(y_vec, H), 2))  
    e = lut.get(syndrome, np.zeros(H.shape[0], dtype=int))  
    return np.mod(y_vec + e, 2)  



def solve_for_v1(c1, G):
    G_aug = np.hstack((G.T, c1.reshape(-1, 1))) 
    num_rows, num_cols = G_aug.shape
    
    # Gaussian elimination
    for i in range(G.shape[0]):
        if G_aug[i, i] == 0:
            for j in range(i + 1, num_rows):
                if G_aug[j, i] == 1:
                    G_aug[[i, j]] = G_aug[[j, i]]
                    break
        
        # Eliminate below pivot
        for j in range(i + 1, num_rows):
            if G_aug[j, i] == 1:
                G_aug[j] ^= G_aug[i]
        
    # Back-substitution to solve for v1
    v1 = np.zeros(G.shape[0], dtype=int)
    for i in range(G.shape[0] - 1, -1, -1):
        v1[i] = G_aug[i, -1]
        for j in range(i + 1, G.shape[0]):
            v1[i] ^= G_aug[i, j] & v1[j]
    
    return v1

    
# Decrypt cipher
y_vectors = cipher.reshape(-1, n)  
v1_vectors = []
for y in y_vectors:
    y1 = (y @ P_inv) % 2  
    c1 = syndrome_decode(y1, H, lut)  
    v1 = solve_for_v1(c1, G) 
    v1_vectors.append(v1)

v1_vectors = np.array(v1_vectors)
v_vectors = np.mod(np.dot(v1_vectors, S_inv), 2)  

# Combine the vectors for final result

def combine_4bit_vectors(vectors):
    combined = []
    for i in range(0, len(vectors), 2):
        if i + 1 < len(vectors):  
            combined.append(np.concatenate((vectors[i+1][::-1], vectors[i][::-1])))  
    return np.array(combined)


v_vectors = combine_4bit_vectors(v_vectors)

print(v_vectors)

# binary vectors to ASCII function
def binary_to_ascii(binary_vectors):
    return ''.join(chr(int(''.join(map(str, vec)), 2)) for vec in binary_vectors)


# Decode ASCII
city_name = binary_to_ascii(v_vectors)

# Output all relevant information
print("Matrix G:")
print(G)
print("\nMatrix H:")
print(H)
print("\nMatrix S:")
print(S)
print("\nMatrix P:")
print(P)
print("\nMatrix S^-1:")
print(S_inv)
print("\nMatrix P^-1:")
print(P_inv)
print("\nLUT:")
for syndrome, error in lut.items():
    print(f"Syndrome: {syndrome}, Error: {error}")
print("\nDecrypted binary vectors (v):")
print(v_vectors)
print("\nDecoded city name:")
print(city_name)