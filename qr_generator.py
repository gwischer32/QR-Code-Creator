from PIL import Image


string_to_convert = "https://www.youtube.com/watch?v=dQw4w9WgXcQ"
#string_to_convert = "https://mfjsreporterwinter2026.wordpress.com"
#string_to_convert = "f"
SIZE = 29
EC_LEVEL = "L"
MASK = 0                # mask pattern 0  
DATA_BYTES = 55
EC_BYTES = 15


def to_bits(s: str):
    bits = ""
    bits += "0100" # this is the byte mode string

    bits+= format(len(s), "08b") # This is the character count, We will be using 8 bits.

    for char in s:
        bits += format(ord(char), "08b") # converts the string to binary

    bits += "0000" # add the terminator code at the end. 

    return bits


# next step is to pad the bit size so that it will be able to fully fill the qr code with data

def pad_bits(bits: str)-> str:
    # calculate how many extra bits we need to add
    while len(bits)%8 != 0:
        bits+='0'

    # we have to alternate the padded bytes so it doesn't become noise
    pads = ["11101100", "00010001"]
    i = 0
    while len(bits) < DATA_BYTES * 8:
        bits += pads[i%2]
        i +=1
    return bits

def bits_to_bytes(bits: str) -> list:
    bytes_list = []
    for i in range(0, len(bits), 8):
        byte = bits[i:i+8]
        bytes_list.append(int(byte, 2))  # convert 8 bit string to integer
    return bytes_list

# Galois Field Math
# g(x) = (x - α^0)(x - α^1)...(x - α^(n-1))
# The goal is to polynomial and divides it by another polynomial. 
# The remainder of that division is the error-correction bytes.

# We need to use lookup tables
GaloisField_EXP = [0] * 512 # bytes
GaloisField_LOG = [0] * 256 # bytes

# This lets us convert between a number and an exponent. 
# Basically, we turn multiplication into addition. 

def init_GaloisField():
    x = 1
    for i in range(255):
        GaloisField_EXP[i] = x
        GaloisField_LOG[x] = i
        x <<= 1 # move over 1 decimal
        if x & 0x100:
            x ^= 0x11d # This is the irreducible polynomial. This is performing the x^polynomial for every bit


    for i in range(255, 512):
        GaloisField_EXP[i] = GaloisField_EXP[i-255]

def gf_mul(a, b):
    if a == 0 or b == 0:
        return 0
    return GaloisField_EXP[(GaloisField_LOG[a] + GaloisField_LOG[b]) % 255]
# instead of multiplying, the program looks up the logs, adds them, and then converts them back

# Reed Solomon Encoding
GEN = [8, 183, 61, 91, 202, 37, 51,58, 58, 237, 140, 124, 5, 99, 105] # Hardcoded for QR Standard error correction
def reed_solomon_encode(data_bytes, ec_length=7):
    ecc = [0] * ec_length # remainder buffer
    for b in data_bytes:
        factor = b ^ ecc[0] # aligns the current byte with the polynomial
        ecc = ecc[1:] + [0] # move everything to the left and add a 0 at the end (shift step)
        for i in range(ec_length): 
            ecc[i] ^= gf_mul(GEN[i], factor) # polynomial subtraction step
    return ecc # retruns the remainder

# Building the QR code!

def make_matrix():
    return [[None for _ in range(SIZE)] for _ in range(SIZE)]


def place_fiducial(matrix, r, c):
    for i in range(7):
        for j in range(7):
            if (
                i == 0 or i == 6 or
                j == 0 or j == 6 or
                (2 <= i <= 4 and 2 <= j <= 4)
            ):
                matrix[r+i][c+j] = 1
            else:
                matrix[r+i][c+j] = 0

def place_timing(matrix):
    for i in range(8, SIZE-8):
        matrix[6][i] = i % 2
        matrix[i][6] = i % 2

def bytes_to_bits(byte_list):
    bits = ""
    for b in byte_list:
        bits += format(b, "08b")
    return bits

def place_data(matrix, bits):
    row = SIZE - 1
    col = SIZE - 1
    direction = -1  # up

    i = 0
    while col > 0:
        if col == 6:  # skip timing column
            col -= 1

        for _ in range(SIZE):
            for c in [col, col - 1]:
                if matrix[row][c] is None:
                    if i < len(bits):
                        matrix[row][c] = int(bits[i])
                        i += 1
                    else:
                        matrix[row][c] = 0  # pad with white

            row += direction
            if row < 0 or row >= SIZE:
                row -= direction
                direction *= -1
                break

        col -= 2

def place_alignment(m):
    center = 22
    for i in range(-2,3):
        for j in range(-2,3):
            r = center+i
            c = center+j
            m[r][c] = 1 if max(abs(i),abs(j)) != 1 else 0

def place_data(m, bits):
    row = SIZE-1
    col = SIZE-1
    dir = -1
    i = 0

    while col > 0:
        if col == 6:
            col -= 1

        for _ in range(SIZE):
            for c in [col, col-1]:
                if m[row][c] is None:
                    bit = int(bits[i]) if i < len(bits) else 0
                    m[row][c] = bit | 0b10
                    i += 1
            row += dir
            if row < 0 or row >= SIZE:
                row -= dir
                dir *= -1
                break
        col -= 2

def apply_mask(m):
    for r in range(SIZE):
        for c in range(SIZE):
            if m[r][c] is not None:
                if (m[r][c] & 0b10):  # data module only
                    if (r + c) % 2 == 0:
                        m[r][c] ^= 1

        
FORMAT = 0b111011111000100  # precomputed BCH for L+mask0

def place_format(m):
    bits = format(FORMAT, "015b")
    coords = (
        [(8,i) for i in range(6)] +
        [(8,7),(8,8),(7,8)] +
        [(i,8) for i in range(5,-1,-1)]
    )
    for (r,c),b in zip(coords,bits):
        m[r][c] = int(b)
        m[SIZE-1-r][SIZE-1-c] = int(b)



def draw_qr(m, scale=12, quiet=4):
    total = SIZE + quiet * 2
    img = Image.new("RGB", (total*scale, total*scale), "white")
    px = img.load()

    for r in range(SIZE):
        for c in range(SIZE):
            v = (m[r][c] or 0) & 1
            col = 0 if v == 1 else 255
            for i in range(scale):
                for j in range(scale):
                    px[(c+quiet)*scale+i, (r+quiet)*scale+j] = (col,col,col)

    img.save("qr.png")



# Main loop

init_GaloisField()

bits = pad_bits(to_bits(string_to_convert))
data = bits_to_bytes(bits)
ecc = reed_solomon_encode(data)
all_bits = "".join(format(b,"08b") for b in data+ecc)

qr = make_matrix()
place_fiducial(qr,0,0)
place_fiducial(qr,0,SIZE-7)
place_fiducial(qr,SIZE-7,0)
place_timing(qr)
place_alignment(qr)
place_data(qr,all_bits)
apply_mask(qr)
place_format(qr)
draw_qr(qr)


