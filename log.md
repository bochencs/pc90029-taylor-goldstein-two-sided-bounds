# Discovery and replay notes

The starting data and lower-bound notes come from Zongzheng Zhang (Physics Commons #737), `ZZongzheng0918/physics-commons-pc-90029`, revision `c16c5064b58d8292465571b99ffcbdc8b682cccd`, `submission/lower_input.json` and `study/lower.md`. Zhang's [upstream terms](https://github.com/ZZongzheng0918/physics-commons-pc-90029/blob/c16c5064b58d8292465571b99ffcbdc8b682cccd/README.md#L43-L45) specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for text and data and [Apache-2.0](Apache-2.0.txt) for code.

That work reports contraction of a numerical optimizer toward the reference profile to provide envelope slack. The present witness keeps the same wavenumber and multiplies each of its six free decimal coefficients by exactly $1.00000000999$. Because the constraints are affine, this scales the entire perturbation from $q=1$. The change recovers most of the slack without assuming the numerical optimizer itself is feasible.

Shuai Meng's revision-2 reference shooting routine from #405 (revision `237d38dd8801503c04afe820c60d045fd0102f15`) supplied a preliminary Newton correction. A separate check here uses exact adaptive Bernstein subdivision and a complex-disk Cauchy bound instead of the reference local real-step remainder. The center is rounded and the new square is checked from scratch. None of the discovery inputs is required to replay the result.

A separate exploratory Chebyshev search used 96 randomized starts and screened the spectrum for stationary and traveling modes. It did not supply a stronger witness. The search was not exhaustive, and no floating-point optimization output is used as a bound.

The lower replay accepted 55 Bernstein leaves, bounded the contraction factor by $2.23\times10^{-15}$, and enclosed both image coordinates strictly within the prescribed radius.

## Why the original cell stalled

The earlier contour 0.07390 was **not** used to infer coverage. At the reported point $(a,k)=(0.352538585663,0.636702537537)$ with half-widths $2^{-21},2^{-20}$, the original level-2 final fallback returned about $-0.021003842$. This was the last polynomial test, not the best margin and not a growth residual. The preceding finest signed test gave about $-1.74\times10^{-7}$, while level 3 gave about $+0.000619$ on the same box. Parameter subdivision does not eliminate the spatial, nonlinear and support errors. A positive test on one tiny box is not a proof for its parent.

A constrained numerical search fixed the real part and wavenumber, imposing the complex shooting equation and the envelope. Refinement imposed four contacts in $s^2$ (both endpoints and two stationary interior contacts), the two shooting equations and stationarity of growth along the remaining free direction. At a root the profile derivatives of the shot are proportional to integrals of $w^2\partial V$ by the Wronskian identity. The determinant formed by the four contact rows and the real and imaginary parts of these derivatives vanishes at a regular constrained extremum. Two Taylor orders gave the stationary candidate $0.07345004624369370868$. This search does not exclude other maxima. After a small contraction toward the reference, `nearby.json` independently verifies an actual mode with growth in $(0.07345004624369370867,0.07345004624369370869)$ using 70 Bernstein leaves.

## Upper calculation

The second proposed support center uses rounded Legendre coordinates from the local search. Interpolating centers and trying finer angles near zero made full-cell exclusion practical. The changes affect search only; the positive interval tests and all residual charges are retained. The final run uses one common contour, 7395/100000, not a mixture of levels of growth. `UpperProof.md` gives the wall argument, the modified driver and the full source credits to Denis Titov (#810) and Zongzheng Zhang (#737). No search log or optimizer is needed by the proof.

The generating run used Apple Clang 21.0.0 on arm64, C++17, `-O3 -fno-fast-math -ffp-contract=off`, eight workers. All 636 tasks succeeded at their first mesh setting. The 829-second elapsed time includes other computations and is not a performance guarantee. Generation and replay use separate compilations. Both use the same underlying inequalities and implementation, so shared errors would not be detected by agreement alone. The lower checks used Python 3.13.13 with python-flint 0.9.0.
