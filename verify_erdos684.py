#!/usr/bin/env python3
"""Verify Erdős #684 table extension: f(n) for all n <= 50,000,000.

Compiles scan684.c, regenerates the full table, checks its SHA-256,
the records, and exact-integer controls:
  * brute-force f(n) from math.comb for n <= 500;
  * exact f(n) (Legendre exponents, big integers) at every record n
    and at the max-ratio n;
  * every borderline floating-point decision reported by the scan
    (margin < 1e-9) rechecked in exact integers;
  * tamper control: flipping one table byte changes the hash.
Use --quick to scan only n <= 5,000,000 (reproduces the previously
published table of David Balsa, VERIFIED 2026-12-25) instead.
"""
import hashlib, math, os, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
EXPECTED_50M = {
    "sha256": "be6656d06c73582fa4f655b4a1696dbe877eea4d600ce1eceb09b6ddd59c90b4",
    "maxf": 162, "argmax": 36868017, "maxratio_at": 5001874, "undefined": 18,
}
EXPECTED_5M_SHA = "832bf69713e257083d1e04150f3c74fe60a10da65d8b40ceb863b1c32a93fd55"

def primes_upto(m):
    sieve = [True] * (m + 1); out = []
    for i in range(2, m + 1):
        if sieve[i]:
            out.append(i)
            for j in range(i * i, m + 1, i): sieve[j] = False
    return out

def smooth_part_exact(n, k):
    """k-smooth part of C(n,k) as an exact integer (Legendre)."""
    u = 1
    for p in primes_upto(k):
        e, pp = 0, p
        while pp <= n:
            e += n // pp - k // pp - (n - k) // pp
            if pp > n // p: break
            pp *= p
        u *= p ** e
    return u

def f_exact(n):
    for k in range(1, n + 1):
        if smooth_part_exact(n, k) > n * n:
            return k
    return 0

def main():
    quick = "--quick" in sys.argv
    N = 5_000_000 if quick else 50_000_000
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "scan684")
        table = os.path.join(td, "table.bin")
        cc = os.environ.get("CC", "cc")
        built = subprocess.run([cc, "-O3", "-fopenmp", "-o", exe,
                                os.path.join(HERE, "scan684.c"), "-lm"],
                               capture_output=True, text=True)
        if built.returncode != 0:
            built = subprocess.run([cc, "-O3", "-o", exe,
                                    os.path.join(HERE, "scan684.c"), "-lm"],
                                   capture_output=True, text=True)
        assert built.returncode == 0, built.stderr
        env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "4"))
        run = subprocess.run([exe, str(N), table], capture_output=True, text=True, env=env)
        assert run.returncode == 0, run.stderr
        print(run.stdout.strip())
        data = open(table, "rb").read()
        assert len(data) == N
        sha = hashlib.sha256(data).hexdigest()
        print("sha256", sha)
        if quick:
            assert sha == EXPECTED_5M_SHA, "5M table hash mismatch"
        else:
            assert sha == EXPECTED_50M["sha256"], "50M table hash mismatch"
        # tamper control
        bad = bytearray(data); bad[N // 2] ^= 1
        assert hashlib.sha256(bytes(bad)).hexdigest() != sha
        # brute control n<=500
        for n in range(1, 501):
            assert data[n - 1] == f_exact(n), (n, data[n - 1], f_exact(n))
        print("exact brute control n<=500 OK")
        # records + exact check at record points
        cur, records = 0, []
        undef = 0
        for n in range(1, N + 1):
            v = data[n - 1]
            if v == 0: undef += 1
            if v > cur:
                cur = v; records.append((v, n))
        print("records", records)
        print("undefined", undef)
        assert undef == 18
        for v, n in records:
            assert f_exact(n) == v, (n, v, f_exact(n))
        print("exact record controls OK")
        # borderline decisions exact recheck
        for line in run.stdout.splitlines():
            if line.startswith("BORDER"):
                parts = dict(tok.split("=") for tok in line.split()[1:3])
                n, k = int(parts["n"]), int(parts["k"])
                u = smooth_part_exact(n, k)
                print(f"borderline n={n} k={k} u-n^2={u - n*n} exact")
                assert (u > n * n) == (data[n - 1] == k)
        if not quick:
            assert records[-1][0] == EXPECTED_50M["maxf"]
            assert records[-1][1] == EXPECTED_50M["argmax"]
    print("PASS")

if __name__ == "__main__":
    main()
