# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/competitions/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/israeladewumi/crack-128-factorer-makefun/rank.svg)](https://make.fun/competitions/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/israeladewumi/crack-128-factorer-makefun/reward.svg)](https://make.fun/competitions/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Bounty: https://make.fun/competitions/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

## How it works

`main.py` factors up to 128 integers below 2^62, writing each number's prime
factors in non-decreasing order. Small factors are stripped with a single
primorial gcd against all primes below 1000, localised with chunk primorials
only when it hits. Primality uses tiered deterministic Miller-Rabin: bases
(2, 7, 61) below 4,759,123,141, the first five primes below
2,152,302,898,747, and Sinclair's seven bases above that, which decide every
number below 2^64, so strong pseudoprimes and Carmichael numbers are caught.
Perfect squares and cubes are split directly. Remaining composites are
factored with Pollard-Brent packed eight at a time modulo their product
(CRT packing): components drop out as their factor is found and the modulus
shrinks, so easy numbers do not widen the arithmetic while hard ones finish.
Duplicates and identical remainders are merged and split once.

All four public kit examples reproduce the reference outputs byte for byte.
Local wall medians including interpreter start were about 45-74 ms per
example, and synthetic hidden-mix tests (hard semiprimes, pseudoprimes,
prime powers, smooth numbers, primes near 2^62) all factored correctly well
under the 0.75 s per-test cap.

## Run

The grader runs `python3 -P -s main.py`; the program reads the only file in
`/input/` and writes the matching file in `/output/`.

## Licence

MIT — see [LICENSE](LICENSE).
