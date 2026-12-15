# PC-90029 · Two-sided Taylor–Goldstein growth certificate

For revision 2 of Physics Commons #405, let $\sigma_*=\Gamma_*$ be the supremum of $k\,\mathrm{Im}\,c$ over growing Dirichlet modes and admissible profiles, including zero. The computer-assisted enclosure is

$$
0.07363524500071188 < \sigma_* \le 0.07395.
$$

The width is **0.00031475499928812**. Holding this lower endpoint fixed, the upper endpoint of Denis Titov (#810), 0.07448, gives width 0.00084475499928812. The reduction is 62.74008%. The lower endpoint improves on Zongzheng Zhang (#737) by 0.00000000013197188. No maximizing profile is claimed.

The channel is $[-12,12]$, $U=\tanh z$, $H=\tfrac12\operatorname{sech}^2(4z)q(\tanh(4z)/\tanh(48))$, $3/20\le k\le4/5$. The even real polynomial $q$ has degree at most 14, lies in $[1/2,3/2]$ on $[-1,1]$, and preserves the zeroth and second spatial moments of the reference $H$ at $q=1$. The upper proof covers all branches of this continuous linear problem, not general profiles or nonlinear dynamics.

## Replay

Use Python 3.11 or newer with `python-flint==0.9.0`, plus a C++17 compiler (`CXX`, default `c++`) satisfying the IEEE binary64 assumptions in `UpperProof.md`. No network is needed after installation. From this directory:

```sh
shasum -a 256 -c SHA256SUMS
WORKERS=8 python3 -B verify.py --all
```

Require exit status zero, `PASS: upper contour 7395/100000` and final `PASS`. Use 1–8 workers (default 4). Allow substantial CPU time; the upper verifier rebuilds in a temporary directory and recomputes all 636 tasks. Do not compile the legacy entry point of `verify.cpp` alone.

For separate checks:

- `python3 -B verify.py` validates `certificate.json` by Arb shooting and exact Bernstein subdivision (`Proof.md`, `replay.txt`).
- `python3 -B verify.py --nearby` checks an auxiliary mode near the difficult cell, not the global lower witness (`nearby.json`, `nearby-replay.txt`).
- `python3 -B audit_cover.py` checks wall estimates and partition accounting **only**. It cannot certify the upper bound by itself.
- `WORKERS=8 python3 -B upper.py` pins both sources, audits `cover.txt`, rebuilds, recomputes every exclusion and audits fresh output (`UpperProof.md`, `upper-replay.txt`). This is a fresh execution of the same algorithm, not a second implementation or formal proof.

## Credits and licenses

The adapted and original code (`contour.cpp`, `verify.cpp`, `verify.py`, `upper.py`, `audit_cover.py`) is licensed under [Apache-2.0](Apache-2.0.txt). The reused and adapted text and data, including the proof prose in `UpperProof.md`, are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Denis Titov (Physics Commons #810) developed the signed quadratic test, building on Zongzheng Zhang (#737). Copyright 2026 Denis Titov. See [UpperProof.md](UpperProof.md) for Titov's original proof and terms and [log.md](log.md) for Zhang's sources, terms and the diagnostic history. We changed the contour to `7395/100000`, updated the wall denominator to `0.0909`, constructed a 636-task cover and independently certified the lower bound.
