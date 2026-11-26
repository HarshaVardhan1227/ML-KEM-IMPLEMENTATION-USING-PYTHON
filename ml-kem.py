from multiprocessing import Value
from Crypto.Hash import SHAKE128
import hashlib
import secrets
class ML_KEM:
    def bits_to_bytes(self,b):
        if len(b) % 8 != 0:
            raise ValueError("Bits length must be a multiple of 8")
        if any(bit not in (0,1) for bit in b):
            raise ValueError("Bits must be 0 or 1")
        length=len(b)//8
        bytes_array=[0]*length

        for i in range(len(b)):
            bytes_array[i//8]+=b[i]*(2**(i%8))
        return bytes(bytes_array)

    def bytes_to_bits(self,b):
        """Convert bytes to bits"""
        c=list(b)
        if any(not isinstance(byte,int) or byte<0 or byte>255 for byte in c):
            raise ValueError("Bytes must be between 0 and 255")

        length=len(c)*8
        bits_array=[0]*length
        for i in range(len(c)):
            for j in range(8):
                bits_array[8*i+j]=c[i]%2
                c[i] = c[i] // 2
        return bits_array

    def byte_encode(self,F,d):
        """Encode bytes"""
        if not(isinstance(d,int)) and not(0<=d<=12 ):
            raise ValueError("d must be integer and d should be in range of 0 to 12")
        
        if len(F)!=256:
            raise ValueError("The F List must should contain 256 integers")

        if d<12:
            m=2**d
        else:
            m=3329
        
        if any(not isinstance(x,int) or not 0<=x<m for x in F):
            raise ValueError(f"Each integer must be in the range 0 to {m-1}")
        
        b=[0]*(256*d)

        for i in range(256):
            a=F[i]

            for j in range(d):
                b[i*d+j]=a%2
                a=(a-b[i*d+j])//2
        
        res=self.bits_to_bytes(b)
        return res

    def byte_decode(self,B,d):
        if not(isinstance(d,int)) and not 1<=d<=12:
            raise ValueError("d must be between 1 to 12")
        
        if d<12:
            m=2**d
        else:
            m=3329
        
        if len(B)!=32*d:
            raise ValueError("Input byte array must contain 32*d bytes")
        
        b=self.bytes_to_bits(B)

        F=[0]*(256)

        for i in range(256):
            val=0
            for j in range(d):
                val+=b[i*d+j]*(2**j)
            F[i]=val%m
        return F

    def sampling_ntt(self,rho,j,i):
        q=3329
        B = rho + bytes([j, i])
        if len(B)!=34:
            raise ValueError("The Length of B should be equal to 34")
        
        ctx=SHAKE128.new(data=B)

        output=[]*256

        while len(output)<256:
            C=ctx.read(3)

            d1=C[0]+256*(C[1]*0x0F)

            d2 = (C[1] >> 4) + 16 * C[2]

            if d1<q:
                output.append(d1)
            if d2<q and len(output)<256:
                output.append(d2)
        return output

    
    def sample_poly_cbd(self, B, eta):

        q = 3329

        if eta not in (2, 3):
            raise ValueError("eta must be 2 or 3")

        if len(B) != 64 * eta:
            raise ValueError("Invalid input length")

        bits = []

        # Convert bytes into little-endian bits
        for byte in B:
            for j in range(8):
                bits.append((byte >> j) & 1)

        f = []

        for i in range(256):

            x = sum(bits[2*i*eta + j] for j in range(eta))

            y = sum(
                bits[2*i*eta + eta + j]
                for j in range(eta)
            )

            coefficient = (x - y) % q

            f.append(coefficient)

        return f


    def bitreverse7(self,b):
        result=0

        for _ in range(7):
            result=(result<<1) | (b&1)
            b>>=1
        return result

    def forward_NTT(self, f, q, Zeta,n):
        if len(f)!=n:
            raise ValueError("The length of the coefficients need to be 256")
        f_hat=[x%q for x in f]

        i=1

        length=128

        while length>=2:
            start=0

            while start<n:
                zeta=pow(Zeta, self.bitreverse7(i), q)

                i+=1

                for j in range(start,start+length):
                    t=(zeta *f_hat[j+length])%q

                    f_hat[j+length]=(f_hat[j]-t)%q

                    f_hat[j]=(f_hat[j]+t)%q
                
                start+=2*length
            length//=2
        return f_hat  

    def ntt_debug(self,f,Q,N,ZETA):

        f_hat = [x % Q for x in f]
        i = 1
        stage = 1

        for length in [128, 64, 32, 16, 8, 4, 2]:

            print(f"\n{'='*55}")
            print(f"STAGE {stage}: len = {length}")
            print(f"{'='*55}")

            start = 0

            while start < N:

                exponent = self.bitreverse7(i)
                zeta = pow(ZETA, exponent, Q)

                print(f"\nstart={start}, i={i}, "
                    f"BitRev7={exponent}, zeta={zeta}")

                i += 1

                for j in range(start, start + length):

                    a = f_hat[j]
                    b = f_hat[j + length]

                    # Skip completely zero butterflies
                    if a == 0 and b == 0:
                        continue

                    t = (zeta * b) % Q

                    new_b = (a - t) % Q
                    new_a = (a + t) % Q

                    print(f"\nj={j}")
                    print(f"  Input: a={a}, b={b}")
                    print(f"  t = ({zeta} * {b}) % {Q} = {t}")
                    print(f"  New f[{j + length}] = {new_b}")
                    print(f"  New f[{j}] = {new_a}")

                    f_hat[j + length] = new_b
                    f_hat[j] = new_a

                start += 2 * length

            print("\nFirst 8 coefficients:", f_hat[:8])

            stage += 1

        return f_hat
    def inverse_NTT(self, f_hat, q=3329, n=256, ZETA=17):
        if len(f_hat) != n:
            raise ValueError("Input must contain exactly 256 coefficients")

        f = [x % q for x in f_hat]

        i = 127
        length = 2

        while length <= 128:

            start = 0

            while start < n:

                zeta = pow(ZETA, self.bitreverse7(i), q)
                i -= 1

                for j in range(start, start + length):

                    t = f[j]

                    # Step 9: Addition modulo q
                    f[j] = (t + f[j + length]) % q

                    # Step 10: Multiplication modulo q
                    f[j + length] = (
                        zeta * (f[j + length] - t)
                    ) % q

                start += 2 * length

            length *= 2

        # Step 14: Multiply by 128^(-1) modulo q
        f = [(x * 3303) % q for x in f]

        return f

    def PRF(self, sigma, N, eta):

        if len(sigma) != 32:
            raise ValueError("sigma must be 32 bytes")

        if not (0 <= N <= 255):
            raise ValueError("N must be a byte")

        if eta not in (2, 3):
            raise ValueError("eta must be 2 or 3")

        input_bytes = sigma + bytes([N])

        output = hashlib.shake_256(input_bytes).digest(64 * eta)

        return output

    def BaseCaseMultiply(self,a0,a1,b0,b1,gamma):
        c0=a0*b0+(a1*b1)*gamma
        c1=a0*b1+a1*b0
        return c0,c1

    def multiplyNtts(self,f_hat,g_hat):

        if len(f_hat)!=256 or len(g_hat)!=256:
            raise ValueError("The lengths of Both F_hat and g_hat should be 256")

        h=[0]*256

        for i in range(128):
            expo=2*self.bitreverse7(i)+1
            gamma=pow(17,expo,3329)
            h[2*i],h[2*i+1]=self.BaseCaseMultiply(f_hat[2*i],f_hat[2*i+1],g_hat[2*i],g_hat[2*i+1],gamma)
        
        h = [(x) % 3329 for x in h]
        return h


    

    def G(self, input_bytes):
        """
        G function from FIPS 203.
        Uses SHA3-512.

        Input:  32 + 1 bytes (for ML-KEM-768)
        Output: 64 bytes
        """

        output = hashlib.sha3_512(input_bytes).digest()

        return output

    def k_pke_key_gen(self,d,z):
        
        n=0
        A=[]
        s=[]
        e=[]
        k=3
        eta1=2

        if not isinstance(d, bytes) or len(d) != 32:
            raise ValueError("Seed d must be exactly 32 bytes")

        rho_sigma=self.G(bytes(d)+bytes([k]))

        rho=rho_sigma[:32]
        sigma=rho_sigma[32:]

        for i in range(k):
            row=[]
            for j in range(k):
                poly=self.sampling_ntt(rho,j,i)
                row.append(poly)
            A.append(row)

        for i in range(k):
            B = self.PRF(sigma, n, eta1)
            poly = self.sample_poly_cbd(B, eta1)
            s.append(poly)
            n += 1
        
        for i in range(k):
            B = self.PRF(sigma, n, eta1)
            poly = self.sample_poly_cbd(B, eta1)
            e.append(poly)
            n += 1
        
        s_hat=[]
        for i in range(k):
            s_hat.append(self.forward_NTT(s[i], 3329, 17, 256))
        
        e_hat=[]

        for i in range(k):
            e_hat.append(self.forward_NTT(e[i], 3329, 17, 256))

        t_hat=[]

        for i in range(k):
            res=[0]*256
            for j in range(k):
                product=self.multiplyNtts(A[i][j],s_hat[j])

                for l in range(256):
                    res[l]=(res[l]+product[l])%3329
        
            for l in range(256):
                res[l]=(res[l]+e_hat[i][l])%3329
            t_hat.append(res)

        encrypt_key=b""
        for i in t_hat:
            encrypt_key+=self.byte_encode(i,12)
        encrypt_key+=rho

        decrypt_key=b""

        for i in s_hat:
            decrypt_key+=self.byte_encode(i,12)
        
        return encrypt_key,decrypt_key


    def compress(self, x, d):

        q = 3329

        if not (1 <= d <= 11):
            raise ValueError("Invalid compression parameter")

        return [
            (((value % q) * (2**d) + q//2) // q) % (2**d)
            for value in x
        ]

    def decompress(self, y, d):

        q = 3329

        if not (1 <= d <= 11):
            raise ValueError("Invalid decompression parameter")

        return [
            ((value * q + (2**(d-1))) // (2**d)) % q
            for value in y
        ]

    def k_pke_encryption(self,encrypt_key,message,randomness):
        q=3329
        n=256
        k=3

        eta1=2
        eta2=2

        du=10
        dv=4

        N=0

        if not isinstance(encrypt_key,bytes) or len(encrypt_key)!=1184:
            raise ValueError("Encryption key must be 1184 bytes")
        
        if not isinstance(message,bytes) or len(message)!=32:
            raise ValueError("Message should be 32 bytes")
        
        if not isinstance(randomness,bytes) or len(randomness)!=32:
            raise ValueError("Randomness should be 32 bytes")

        
        t_hat=[]

        for i in range(k):

            start=i*384
            end=start+384

            poly=self.byte_decode(encrypt_key[start:end],12)

            t_hat.append(poly)
        
        rho=encrypt_key[384*k:384*k+32]

        A_hat=[]

        for i in range(k):
            row=[]
            for j in range(k):
                poly=self.sampling_ntt(rho,j,i)

                row.append(poly)
            A_hat.append(row)
        
        y = []

        for i in range(k):

            B = self.PRF(randomness, N, eta1)

            poly = self.sample_poly_cbd(B, eta1)

            y.append(poly)

            N += 1
        
        e1 = []

        for i in range(k):

            B = self.PRF(randomness, N, eta2)

            poly = self.sample_poly_cbd(B, eta2)

            e1.append(poly)

            N += 1
        

        B = self.PRF(randomness, N, eta2)

        e2 = self.sample_poly_cbd(B, eta2)

        y_hat=[]

        for i in range(k):
            poly=self.forward_NTT(y[i],q,17,n)

            y_hat.append(poly)

        u_hat=[]

        for i in range(k):
            res=[0]*n
            for j in range(k):
                product = self.multiplyNtts(
                    A_hat[j][i],
                    y_hat[j]
                )
                for l in range(n):
                    res[l] = (res[l] + product[l]) % q

            res = self.inverse_NTT(res, q, n, 17)

            for l in range(n):
                res[l]=(res[l]+e1[i][l])%q
            
            u_hat.append(res)

        message_bits=self.byte_decode(message,1)

        mu=self.decompress(message_bits,1)

        res=[0]*n

        for j in range(k):
            product=self.multiplyNtts(t_hat[j],y_hat[j])

            for l in range(n):
                res[l]=(res[l]+product[l])%q
        
        res=self.inverse_NTT(res,q,n,17)

        v=[]

        for l in range(n):
            value=(res[l]+e2[l]+mu[l])%q

            v.append(value)

        

        c1=b""

        for i in range(k):
            compressed_u=self.compress(u_hat[i],du)
            c1+=self.byte_encode(compressed_u,du)
        
        compressed_v=self.compress(v,dv)

        c2=self.byte_encode(compressed_v,dv)
        
        cipher_text=c1+c2

        return cipher_text

    def k_pke_decrypt(self,dkPKE,c):
        q = 3329
        n = 256
        k = 3

        du = 10
        dv = 4

        if not isinstance(dkPKE,bytes) or len(dkPKE)!=1152:
            raise ValueError("Decryption key must be 1152 bytes")
        if not isinstance(c,bytes) or len(c)!=1088:
            raise ValueError("Cipher Text must be 1088 bytes")

        c1=c[0:32*du*k]
        c2=c[32*du*k:32*(du*k+dv)]

        u_prime=[]

        for i in range(k):
            
            start=i*32*du
            end=start+32*du

            encoded_poly=self.byte_decode(c1[start:end],du)

            poly=self.decompress(encoded_poly,du)

            u_prime.append(poly)
        
        encoded_v=self.byte_decode(c2,dv)

        v_prime=self.decompress(encoded_v,dv)

        s_hat=[]

        for i in range(k):
            start=i*384
            end=start+384

            poly=self.byte_decode(dkPKE[start:end],12)

            s_hat.append(poly)

        u_hat=[]

        for i in range(k):
            poly=self.forward_NTT(u_prime[i],q,17,n)

            u_hat.append(poly)


        res=[0]*n

        for i in range(k):
            product=self.multiplyNtts(s_hat[i],u_hat[i])

            for j in range(n):
                res[j]=(res[j]+product[j])%q

        product_poly=self.inverse_NTT(res,q,n,17)

        w=[]

        for i in range(n):
            value=(v_prime[i]-product_poly[i])%q

            w.append(value)
        
        compressed_w=self.compress(w,1)

        m=self.byte_encode(compressed_w,1)

        return m

    def internal_key_generation(self,d,z):
        if not isinstance(d,bytes) or len(d)!=32:
            raise ValueError("The d must be 32 bytes")
        if not isinstance(z,bytes) or len(z)!=32:
            raise ValueError("The randomness must be 32 bytes")

        ek_pke,dk_pke=self.k_pke_key_gen(d,z)

        ek=ek_pke

        h_ek=hashlib.sha3_256(ek).digest()

        dk=dk_pke+ek+h_ek+z

        return ek,dk

    def internal_encryption(self,ek,m):

        if not isinstance(ek,bytes) or len(ek)!=1184:
            raise ValueError("The Encryption key must be 1184 bytes")

        if not isinstance(m,bytes) or len(m)!=32:
            raise ValueError("The Message should be 32 bytes")

        hash_ek=hashlib.sha3_256(ek).digest()

        input_bytes=m+hash_ek

        g_output=self.G(input_bytes)

        K=g_output[:32]
        r=g_output[32:64]

        ctx=self.k_pke_encryption(ek,m,r)

        return K,ctx

    def internal_decryption(self,dk,ctx):
        k = 3
        q = 3329
        dk_pke=dk[:384*k]

        ek_pke=dk[384*k:768*k+32]
        
        h=dk[768*k+32:768*k+64]
        z=dk[768*k+64:768*k+96]

        m_prime=self.k_pke_decrypt(dk_pke,ctx)

        g_output=self.G(m_prime+h)

        K_hat=g_output[:32]
        r_hat=g_output[32:]

        k_bar=hashlib.shake_256(z+ctx).digest(32)

        c_prime=self.k_pke_encryption(ek_pke,m_prime,r_hat)

        if ctx!=c_prime:
            K_hat=k_bar

        return K_hat
        

    def KeyGen(self):
        # Step 1: Generate 32 random bytes for d
        d = secrets.token_bytes(32)

        # Step 2: Generate 32 random bytes for z
        z = secrets.token_bytes(32)

        # Step 3: Check whether random generation failed
        if d is None or z is None:
            # Step 4: Return error indication
            return None

        # Step 6: Run internal key generation
        ek, dk = self.internal_key_generation(d, z)

        # Step 7: Return encapsulation and decapsulation keys
        return ek, dk

    def Encaps(self, ek):
        # Step 1: Generate 32 random bytes for m
        m = secrets.token_bytes(32)

        # Step 2: Check whether random generation failed
        if m is None:
            # Step 3: Return error indication
            return None

        # Step 5: Run internal encapsulation
        K, c = self.internal_encryption(ek, m)

        # Step 6: Return shared secret and ciphertext
        return K, c

    def Decaps(self, dk, c):
        # Step 1: Run internal decapsulation
        K_prime = self.internal_decryption(dk, c)

        # Step 2: Return the shared secret key
        return K_prime
KEM = ML_KEM()


bits = [
    1, 0, 1, 1, 0, 0, 1, 0,
    1, 1, 0, 0, 1, 0, 1, 0
]

byte_value=[25,128]

result_bits_to_bytes = KEM.bits_to_bytes(bits)
result_bytes_to_bits=KEM.bytes_to_bits(byte_value)
print("Bits to Bytes Algo")
print("Input Bits:", bits)
print("Output Bytes:", result_bits_to_bytes)
print("Hexadecimal:", result_bits_to_bytes.hex())

print("Bytes to Bits Algo")
print("Input Bytes:",byte_value)
print("Output Bits:",result_bytes_to_bits)
print("Total Bits:", len(result_bytes_to_bits))


F = [i % 16 for i in range(256)]
d = 4

result = KEM.byte_encode(F, d)

print("ByteEncode Algorithm")
print("Input Array Length:", len(F))
print("Encoding Parameter d:", d)
print("Output Length:", len(result), "bytes")
print("Expected Length:", 32 * d, "bytes")

B = bytes([0x4D] * 128)

d = 4

result_decode = KEM.byte_decode(B, d)

print("ByteDecode Algorithm")
print("Input Bytes:", B.hex())
print("Encoding Parameter d:", d)
print("Decoded Integers:", result_decode)
print("Output Length:", len(result_decode))

# Generate 256 integers
F = [i % 16 for i in range(256)]

# Encoding parameter
d = 4

# Algorithm 5: Encode
encoded = KEM.byte_encode(F, d)

# Algorithm 6: Decode
decoded = KEM.byte_decode(encoded, d)

print("Original Array:", F)
print("Encoded Bytes:", encoded.hex())
print("Decoded Array:", decoded)

print("Verification:", F == decoded)




eta = 2

B_cbd = bytes(range(64 * eta))



# Generate a polynomial with 256 coefficients
f = list(range(1, 257))
q=3329
zeta=17
n=256
# Apply NTT
f_hat = KEM.forward_NTT(f,q,zeta,n)

print("Original polynomial:")
print(f)

print("\nNTT representation:")
print(f_hat)

print("\nNumber of coefficients:", len(f_hat))



f = [1, 2, 3, 4] + [0] * 252
print("NTT DEBUGGING")
result = KEM.ntt_debug(f,3329,256,17)

print("\nFINAL NTT OUTPUT:")
print(result[:8])



assert all(0 <= x < 3329 for x in result)

# Test output length
assert len(result) == 256

# Test linearity
f = [1] + [0] * 255
g = [2] + [0] * 255

F = KEM.forward_NTT(f, 3329, 17, 256)
G = KEM.forward_NTT(g, 3329, 17, 256)

H = KEM.forward_NTT(
    [(a + b) % 3329 for a, b in zip(f, g)],
    3329, 17, 256
)

assert H == [(a + b) % 3329 for a, b in zip(F, G)]

print("All sanity checks passed!")


q = 3329
zeta = 17
n = 256

# Original polynomial
f = [52, 70, 3279, 3263, 1626, 1059, 1705, 2274] + [0] * 248

# Forward NTT
f_hat = KEM.forward_NTT(f, q, zeta, n)

# Inverse NTT
f_recovered = KEM.inverse_NTT(f_hat, q, n, zeta)

print("Original:", f[:8])
print("Recovered:", f_recovered[:8])

# Verify round-trip
assert f_recovered == f

print("Forward NTT + Inverse NTT: PASS!")



f_hat_ntts = [0] * 256
g_hat_ntts = [0] * 256

f_hat_ntts[0], f_hat_ntts[1] = 2, 3
g_hat_ntts[0], g_hat_ntts[1] = 4, 5

f_hat_ntts[2], f_hat_ntts[3] = 6, 7
g_hat_ntts[2], g_hat_ntts[3] = 8, 9

f_hat_ntts[4], f_hat_ntts[5] = 10, 11
g_hat_ntts[4], g_hat_ntts[5] = 12, 13


res=KEM.multiplyNtts(f_hat_ntts,g_hat_ntts)

print("Multiply NTTS ")
print(res)

# Generate a 32-byte seed
d = bytes(range(32))
z = bytes(range(32, 64))
# Generate K-PKE keys
ek, dk = KEM.k_pke_key_gen(d,z)

print("========== K-PKE KEY GENERATION ==========")

print("Public key length:", len(ek))
print("Private key length:", len(dk))

print("Public key starts with:", ek[:16].hex())
print("Private key starts with:", dk[:16].hex())

# Verify expected sizes
assert len(ek) == 1184
assert len(dk) == 1152

print("\nK-PKE Key Generation: PASS!")



d = bytes(range(32))
z = bytes(range(32, 64))
m = bytes(range(32))
r = bytes(range(32, 64))

# Generate keys
ekPKE, dkPKE = KEM.k_pke_key_gen(d,z)

# Encrypt
ciphertext = KEM.k_pke_encryption(ekPKE, m, r)

# Decrypt
recovered_message = KEM.k_pke_decrypt(dkPKE, ciphertext)

print("Original message: ", m.hex())
print("Recovered message:", recovered_message.hex())

print("Decryption successful:", m == recovered_message)


ek, dk = KEM.internal_key_generation(d, z)

# Extract hash stored in decapsulation key
stored_hash = dk[2336:2368]

# Independently calculate SHA3-256
calculated_hash = hashlib.sha3_256(ek).digest()

print("Stored hash:     ", stored_hash.hex())
print("Calculated hash: ", calculated_hash.hex())

print("Hash Match:", stored_hash == calculated_hash)


d = bytes(range(32))
z = bytes(range(32, 64))
m = bytes(range(64, 96))

# Algorithm 16
ek, dk = KEM.internal_key_generation(d, z)

# Algorithm 17
K_enc, c = KEM.internal_encryption(ek, m)

# Algorithm 18
K_dec = KEM.internal_decryption(dk, c)

print("Public key length:", len(ek))
print("Decapsulation key length:", len(dk))
print("Ciphertext length:", len(c))

print("\nEncapsulation secret:", K_enc.hex())
print("Decapsulation secret:", K_dec.hex())

print("\nShared secret match:", K_enc == K_dec)


# Generate keys
ek, dk = KEM.KeyGen()

# Encapsulation
K_enc, c = KEM.Encaps(ek)

# Decapsulation
K_dec = KEM.Decaps(dk, c)

# Verify shared secret
print("Encapsulation Secret:", K_enc.hex())
print("Decapsulation Secret:", K_dec.hex())
print("Shared Secret Match:", K_enc == K_dec)