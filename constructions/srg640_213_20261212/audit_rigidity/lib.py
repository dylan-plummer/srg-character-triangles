"""Independent audit helpers (640/213 config) (own code; does not import authors' scripts)."""
import numpy as np
import glob, os

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.dirname(HERE)
N = 640
# ---- family constants (640/213) ----
PREFIX = 'srg640_213_'
K, LAM, MU = 213, 72, 70
EIG = (13, -11)
QDIAG = 21
SHIFT = 1            # binary code is the row span of A + SHIFT*I
D = {1,2,3,4,5,6,7, 8,16,24,32,40,48,56, 9,18,27,36,45,54,63}


def read_g6(path):
    s = open(path, 'rb').read().strip()
    data = [c - 63 for c in s]
    if data[0] == 63:
        n = (data[1] << 12) | (data[2] << 6) | data[3]
        data = data[4:]
    else:
        n = data[0]
        data = data[1:]
    bits = []
    for d in data:
        for k in range(5, -1, -1):
            bits.append((d >> k) & 1)
    A = np.zeros((n, n), dtype=np.uint8)
    idx = 0
    for j in range(1, n):
        for i in range(j):
            if bits[idx]:
                A[i, j] = A[j, i] = 1
            idx += 1
    return A


def members():
    paths = [os.path.join(TOP, f'{PREFIX}{c}.g6') for c in 'ABCD']
    paths += sorted(glob.glob(os.path.join(HERE, 'members', '*.g6')))
    return paths


def block(A, i, j):
    return A[64 * i:64 * i + 64, 64 * j:64 * j + 64]


def mobius_matrix():
    # M[S,s] = 1 iff s subset of S  (coefficient at S = sum_{s subset S} f(s))
    M = np.zeros((64, 64), dtype=np.int64)
    for S in range(64):
        for s in range(64):
            if s & S == s:
                M[S, s] = 1
    return M

MOB = mobius_matrix()
POP = np.array([bin(k).count('1') for k in range(64)])


def anf(B):
    """F2 coefficient matrix C[S,U] = sum_{s<=S,u<=U} B(s,u) mod 2."""
    return (MOB @ B.astype(np.int64) @ MOB.T) % 2


def T_matrix(A):
    T = np.zeros((N, N), dtype=np.uint8)
    for i in range(10):
        for j in range(10):
            T[64*i:64*i+64, 64*j:64*j+64] = anf(block(A, i, j))
    return T


def walsh_matrix():
    W = np.zeros((64, 64), dtype=np.int64)
    for u in range(64):
        for x in range(64):
            W[u, x] = -1 if bin(u & x).count('1') % 2 else 1
    return W

WAL = walsh_matrix()


def gf2_rank_rows(rows):
    """rows: list of python ints (bitsets). returns rank."""
    piv = {}
    r = 0
    for v in rows:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                r += 1
                break
    return r


def mat_to_ints(M):
    M = np.asarray(M, dtype=np.uint8) & 1
    out = []
    for row in M:
        out.append(int.from_bytes(np.packbits(row[::-1]).tobytes(), 'big') if len(row) else 0)
    return out


def gf2_rank(M):
    M = np.asarray(M)
    if M.size == 0:
        return 0
    # rank over F2 of a matrix; use shorter dimension as bit length
    if M.shape[1] > M.shape[0]:
        M = M.T
    return gf2_rank_rows(mat_to_ints(M))


def dot(u, x):
    return bin(u & x).count('1') & 1
