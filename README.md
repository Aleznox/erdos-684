# Erdős #684 — f(n) exact table extended to n ≤ 50,000,000

For integers `0 ≤ k ≤ n` write `C(n,k) = uv` where the primes dividing
`u` are at most `k` and the primes dividing `v` exceed `k`. Erdős
problem #684 asks for bounds on

> `f(n)` = the least `k` such that `u > n²`

(`f(n)` is undefined for 18 small values of `n`, where no `k` works).

## Result

We compute `f(n)` for **every `n ≤ 50,000,000`**, ten times the
previously published range. Headline values:

- **Largest value: `f(n) = 162`, first at `n = 36,868,017`.**
- New records just beyond the old range: `f(5,001,873) = 134` and
  `f(5,001,874) = 151`.
- **Largest ratio `f(n)/log n = 9.789097968…`, at `n = 5,001,874`**
  (previously 7.989 at `n = 397,231` within `n ≤ 5·10⁶`).
- Still exactly **18 undefined values**, all small.
- Table SHA-256 (one byte per `n = 1..50,000,000`, 0 = undefined):
  `be6656d06c73582fa4f655b4a1696dbe877eea4d600ce1eceb09b6ddd59c90b4`

Full record list (`value@n`):
7@10, 11@16, 13@18, 17@24, 19@31, 23@47, 24@74, 25@167, 29@215,
31@219, 33@284, 35@439, 38@474, 39@566, 43@797, 48@1322, 49@2105,
51@2804, 55@3967, 59@4198, 67@4549, 73@12119, 74@20327, 75@55383,
76@56573, 79@64712, 81@76463, 85@95444, 86@117215, 91@161159,
96@242941, 98@370733, 103@397231, 104@627623, 107@899246,
108@899247, 109@1565614, 114@1772414, **134@5001873, 151@5001874,
162@36868017**.

This is an exact finite table; it does not change the known bounds on
`f(n)` and does not resolve #684.

## Prior work and credit

- David Balsa (davidbp87-droid), submission `qdxpxx` VERIFIED
  2026-12-25 on erdosproblemaday.com: `f(n)` for all `n ≤ 5,000,000`,
  largest value 114 first at `n = 1,772,414`, largest ratio 7.989 at
  `n = 397,231`, 18 undefined values. Our scan reproduces his table
  exactly on the overlap (SHA-256 of the first 5,000,000 bytes:
  `832bf69713e257083d1e04150f3c74fe60a10da65d8b40ceb863b1c32a93fd55`;
  run the verifier with `--quick`).
- OEIS A392019 lists terms to `n = 73`.

## Method

`scan684.c` walks `k` upward for each `n`, maintaining
`log u_k` incrementally via `C(n,k) = C(n,k−1)·(n−k+1)/k`: exponents
of primes `< k` are updated by factoring `(n−k+1)/k` with a
smallest-prime-factor sieve, and when `k` is prime its exponent in
`C(n,k)` is added by Legendre's formula. The scan reports every
decision whose floating-point margin `|log u_k − 2 log n|` is below
`1e-9`; there is exactly one in the whole range, the exact tie
`n = 105, k = 8` with `u = n²` (correctly not counted, since the
inequality is strict), rechecked in exact integers by the verifier.
All other margins are far above double-precision error (~1e-13).

## Verify

```sh
python3 verify_erdos684.py          # full 50M scan, ~4–5 min on 4 cores
python3 verify_erdos684.py --quick  # 5M overlap with the published table
```

The verifier recompiles `scan684.c`, regenerates the table, checks
the SHA-256 and records, brute-forces `f(n)` from `math.comb` for
`n ≤ 500`, recomputes `f(n)` in exact integers (Legendre exponents)
at every record point, rechecks the borderline tie exactly, and runs
a tamper control on the table hash. It prints `PASS` at the end.

## Disclosure

Prepared by Aleznox with AI assistance (Muse, Meta), declared
separately in the submission. No human peer review is claimed.
License: MIT.
