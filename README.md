# divisor-sum-sprint-solver

[![make.fun u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/eightman999/divisor-sum-sprint-solver/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/eightman999/divisor-sum-sprint-solver/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

An entry for [make.fun's u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

`main.py` computes the sum of all positive divisors for each of up to 128 integers (up to 2^62-1): it factorises each number with deterministic Miller-Rabin plus Brent's Pollard rho, then multiplies the geometric series (p^(e+1)-1)/(p-1) over the prime factorisation, writing one exact sum per line to `/output/<id>.out`.
