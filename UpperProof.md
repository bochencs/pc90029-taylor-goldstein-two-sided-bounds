# Contour exclusion at 0.07395

## Scope and dependency

This is a new parameter cover using the local exclusion lemma and implementation of Denis Titov, Physics Commons #810, building on Zongzheng Zhang, #737. The contribution is a lower contour and a finer adaptive proof over the difficult region, not a new separation inequality. We use the local estimates of #810, sections 3–6, not the conclusion at the old contour. Precise references:

- Titov, *Keeping the signed second variation in a continuous shear-instability bound*, `physics-commons-research`, revision `0648241dcfe1dbe6b28b716700f20cddc2a0d682`, directory `pc-90029-signed-growth`, `proof.md`, `build.py`, `second.hpp`.
- Zhang, `physics-commons-pc-90029`, revision `c16c5064b58d8292465571b99ffcbdc8b682cccd`, `study/upper.md`, `study/moments.cpp`.

Sections 3–6 reuse and adapt [Denis Titov's original proof](https://github.com/DTitovAI/physics-commons-research/blob/0648241dcfe1dbe6b28b716700f20cddc2a0d682/pc-90029-signed-growth/proof.md) (Physics Commons #810, `DTitovAI/physics-commons-research`, revision above). Copyright 2026 Denis Titov. The [upstream terms](https://github.com/DTitovAI/physics-commons-research/blob/0648241dcfe1dbe6b28b716700f20cddc2a0d682/pc-90029-signed-growth/README.md#L42) specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for text and data, including the reused proof prose, and [Apache-2.0](Apache-2.0.txt) for code. We updated the references and center description. See [Credits and licenses](README.md#credits-and-licenses) for the other changes and [Zhang's attribution and terms](log.md).

The starting translation unit of #810 had SHA-256 `802f511058a4a259f3338721b089d3a94a731348902c3ce9e2ea31714c289756`. The bundled `verify.cpp` changes the center and angle proposals; `contour.cpp` replaces the entry point, contour, subdivision schedule and accounting. `upper.py` pins the new sources. No old contour result is an input.

The former fixed center was expensive near $a=0.35254$. In `signed_test` interpolate from the previous center to a second center suggested by a constrained local numerical search, using the fraction $\max(0,\min(1,(a-0.331-0.15(k-0.610))/0.0176))$. The two vectors are given literally in the code. Try angles zero and $\pm0.019j$ for $1\le j\le12$. These are proposals, not interval inputs representing uncertain physical data: (5) holds for every center and direction. Only the actual binary values used in the subsequent interval inequalities matter. Neither optimality nor feasibility of the center is assumed.

## 1. Reduction to a real rectangle

Use the notation of `Proof.md`. Set $g=w/(U-c)$ and $c=a+ib$ with $b>0$. Its equation in divergence form and the wall conditions give

$$
\int (U-c)^2 (|g'|^2+k^2|g|^2)\,dz=\int H|g|^2\,dz.
$$

Normalize the nonzero weight on the left to a probability measure. Taking imaginary and real parts successively gives $a=\mathbb E U$ and $a^2+b^2\le\mathbb E U^2<1$. Conjugation and reflection send $c$ to $-\bar c$ because $U$ is odd and $H$ even. It therefore suffices to exclude zeros at

$$
c=a+i\sigma/k,\quad \sigma=7395/100000,\quad 0\le a\le1,\quad 1/16\le k\le13/16.
$$

Indeed fix any admissible profile. Count zeros of the holomorphic Dirichlet shot in the rectangle with real coordinates from $-1$ to $1$ and imaginary coordinates from $\sigma/k$ to $3$. There are no side or top zeros by the disk bound, and none on the bottom by the exclusion. Continuity of the shot in $k$ and the argument principle make the count constant as the rectangle moves. At $k=1/16$ the bottom exceeds one, so the count is zero. This includes every growing branch, also if branches merge, and the required wavenumber interval is contained in the one tested.

## 2. Wall estimate

On either inward path let $r$ be the logarithmic derivative with respect to distance from its wall. It satisfies $r'=V-r^2$. The two inward ratios must add to zero at a common cut for a mode. On the reflected path one uses the conjugate of the shot computed at $-a+ib$. Bounded continuation of the ratios from the walls to the cut excludes a zero at or before the cut: a first such zero would entail a pole by uniqueness of the linear equation.

We use the conservative bound $|U-c|\ge b\ge16\sigma/13>0.0909$. On $8\le |z|\le12$ use $|U''|\le8e^{-2|z|}$, $H\le3e^{-8|z|}$. On each wall segment,

$$
\int |V-k^2|\,dz\le\frac{4e^{-16}}{0.0909}+\frac{3e^{-64}}{8(0.0909)^2}<5\cdot10^{-6}.
$$

For instance $e^{-16}<1.126\cdot10^{-7}$ follows by summing the positive exponential series through degree 40. Subtract $r_0=k\coth(kt)$ where $t$ is distance from the wall. The difference tends to zero at $t=0$ by the regular Dirichlet expansion. Its linear propagator is nonexpanding since $r_0>0$. Up to a first exit at magnitude $9\cdot10^{-6}$ the nonlinear contribution is bounded by $4(9\cdot10^{-6})^2$, which together with the displayed bound contradicts exit. Also $0\le\partial_k(k\coth(4k))\le1$ by $\sinh x\cosh x\ge x$ and $1-e^{-2x}\le2x$. Thus the implemented initial pad $10^{-5}$ plus the wavenumber radius and evaluation error still suffices.

## 3. A tube and its first variation

The following notation makes the error accounts in the implementation explicit. On a cell of length $h$ let $a_0,k_0$ have box radii $d_a,d_k$, $c_0=a_0+i\sigma/k_0$ in local coordinates and $D_0=U-c_0$. Take a lower bound $d$ on $|D_0|$ there using monotonicity of $U$. Set
$$
 \eta_c=\sqrt{d_a^2+(\sigma d_k/(k_0(k_0-d_k)))^2},\quad
 T_0=1/d,\quad J=1/(d-\eta_c),
$$
requiring $d>\eta_c$. Let $S,C_*,N_*$ majorize $1-U^2,|U''|,N$ throughout the cell. Define $f = q - 1$. Put $W=-D_0^{-2}$ and $V_0=k_0^2+U''/D_0+NW$. Subtracting reciprocals bounds $|V-V_0-WN f|$ by
$$
 P_e=d_k(2k_0+d_k)+\eta_c T_0 J[C_*+(3/2)N_*(T_0+J)].
$$
Thus profile–parameter products are included.

For a cubic representative $p(x)=\sum_{j=0}^3p_jx^j$, $x\in[0,1]$ increasing inward, write $v_j$ for the Taylor coefficients of $V_0$ at the start in **physical distance**. The first three targets for $p_j$ are
$$
 a_1=h(v_0-p_0^2),\quad
 a_2=h(hv_1-2p_0p_1)/2,\quad
 a_3=h(h^2v_2-2p_0p_2-p_1^2)/3 .
$$
The representative need not solve these recurrences exactly. Let $T_j=T_0 S\sum_{i<j}T_i$ for $j=1,2,3$. These bound the normalized derivatives of $1/D_0$ by the reciprocal rule. For orders one through three the bounds for $U,U'',N$ are respectively $(S,S,S)$, $(4S,8S,3S)$, $(8N_*,32N_*,128N_*)$, by differentiating the hyperbolic functions and dividing by the factorial. It follows that a bound on $|V_0'''|/6$ is
$$
 V_3=3ST_0+8ST_1+4ST_2+C_*T_3+
 N_*\{128T_0^2+64T_0T_1+8(2T_0T_2+T_1^2)+2(T_0T_3+T_1T_2)\}.
$$
Set
$$
 \alpha=\sum_{j=1}^3 j|a_j-p_j|+h^4V_3+
 h\sum_{0\le i,j\le3,\ i+j\ge3}|p_i p_j|+hP_e .
$$
With dots for physical inward distance, the error $e=r-p$ satisfies
$$
 \dot e=-2pe+WN f+\rho-e^2,\qquad h|\rho|\le\alpha .
 \tag{1}
$$
Here the bound follows by the Taylor remainder and the ordered sum of all high terms of $p^2$. At each knot charge $\eta=|p(1)-p_{\rm next}(0)|$ for the possible jump in $e$, including the choice of final representative. The program stores upper bounds for $\alpha,\eta,|p|,|W|$ as **err, jump, P, W**.

Let $Y$ bound $|e|$ at the start, $G=2h\max(0,-\Re p_0+\sum_{i>0}|\Re p_i|)$, $H=(1-G)^{-1}$, $A=Y+\alpha+hN_*T_0^2/2$. Require $1-G-2hA>1/2$. While $|e|\le2A$, its upper norm derivative in $x$ is at most $(G+2hA)|e|+(A-Y)$ by (1). Taking the running supremum gives
$$
 |e|\le B=A/(1-G-2hA)<2A,
$$
so the condition persists. The homogeneous propagator on any forward substep has norm $\le e^G\le H$. Denote the full step factor by $g=\exp(-2h\sum p_j/(j+1))$. A safe end bound (**oldY**) is
$$
 Y_{\rm new}=|g|Y+H(\alpha+hN_*T_0^2/2+h B^2)+\eta .
$$

Let $\dot\ell=-2p\ell+WN f$ with zero initial value at coordinate 8 and no jumps. The bound $E$ on $|e-\ell|$ starts at the initial radius. Update by
$$
 E_{\rm new}=|g|E+H(\alpha+hB^2)+\eta .
$$
A separate account $R_{\rm def}$ starts at that same radius and uses the same update **without** $hB^2$. It covers only the propagated initial, defect and jump terms. All recurrences can use improved $Y$ at the next step by the argument below.

## 4. Six shared coordinates and all prefixes

Let $P_n$ be Legendre polynomials with $P_n(1)=1$, and $M_n=\int_0^{12} z^2N P_n(s)\,dz$. Since $N\,dz=T\,ds/8$, orthogonality and the two constraints give
$$
 f=\sum_{j=2}^7 b_j\phi_j,\qquad
 \phi_j=P_{2j}-r_jP_2,\qquad r_j=M_{2j}/M_2,\qquad
 \frac{(\sum r_j b_j)^2}{5}+\sum_{j=2}^7\frac{b_j^2}{4j+1}\le1/4 .
 \tag{2}
$$
In particular each $|b_j|<3$. The code indexes these coordinates from zero. At every sampled point $x$ the row $A(x)=(\phi_j(x))$ satisfies $|A(x)b|\le1/2$. The samples impose necessary conditions only.

For even $2\le n\le14$ the enclosure of $M_n$ is $H_n/(64n(n+1))\pm10^{-28}$ with $H_n$ the harmonic number. On the half-line with unnormalized argument $u=\tanh(4z)$ the integral is $\int_0^1\operatorname{atanh}^2(u)P_n(u)\,du/128$. Integrate the Legendre equation by parts to obtain $2\int_0^1\operatorname{atanh}(u)P_n'(u)\,du/[128n(n+1)]$. For odd $m$ the same equation gives $\int_0^1\operatorname{atanh}(u)P_m(u)\,du=1/[m(m+1)]$. The derivative expansion of $P_n$ uses $(2m+1)P_m$ for odd $m<n$, so the sum gives $H_n$. The endpoint terms vanish by the factor $1-u^2$ or parity. The physical tail is bounded by $\int_{12}^\infty2z^2 e^{-8z}dz<10^{-38}$, and the argument change at most $1-T<5\cdot10^{-42}$ costs at most $105(1-T)\int_0^{12}z^2N\,dz$ by the same derivative expansion. This leaves ample room in the pad.
On either path let $D(t)=\exp(-2\int_t^{t_{\rm cut}} p)$ and $K=DW$. Thus $\dot D=2pD$, $D_{\rm cut}=1$ and $D(t)\ell(t)=\int_{\rm start}^t K N f$. At knots $D$ is computed by multiplying the step factors backwards. On each cell with inward endpoint $i$, $|D|\le d_{\max}=H|D_i|$. With $P=\sum|p_j|$ and $P_1=\sum j|p_j|/h$, differentiation gives
$$
 \sup|K''|\le d_{\max} T_0^2
 (2P_1+4P^2+8PST_0+4ST_0+6S^2T_0^2)
$$
using $|\dot U|\le S,\ |\ddot U|\le2S$. Denote this bound times $h^2/8$ by $\chi$. The chord error in physical distance is at most $\chi$ by the Dirichlet Green function on the cell.

Replace that chord by the chord in $s$. The two fractional coordinates differ by at most $h/(1-8h)$: the change of $|s'|$ across a cell is bounded by $8h\max|s'|$ and the deviation of $s$ from its affine interpolant by $h^2\max|s''|/8$. Thus, summing along a prefix ending at $i$,
$$
 D_i\ell_i=Z_i b+\epsilon_i,\qquad
 |\epsilon_i|\le R_i=
 \sum_{\rm prefix}\frac{hN_*}{2}
 \left(\chi+\frac{h}{1-8h}|K_{\rm start}-K_{\rm end}|\right).
 \tag{3}
$$
$Z_i$ integrates the $s$-chord against each $N\phi_j$. On a cell with affine $s$ coordinate $u$ from 0 to 1 the outer and inner weights per power $u^r$ are $1/((r+1)(r+2))$ and $1/(r+2)$ multiplied by $T|\Delta s|/8$. On the negative side use evenness and swap weights. This is interval integration of polynomials by their full coefficients.

Here are the available prefix bounds. A norm bound on $D\ell$ advances by adding at most $hN_*[(|K_{\rm start}|+|K_{\rm end}|)/2+\chi]/2$ by the physical chord. To reduce it at selected knots, for any complex $z$ take $u_1=-z,\ u_j=Z_{ij}-r_j z$ for $2\le j\le7$. By (2) and real Cauchy–Schwarz in all directions,
$$
 |Z_i b| \le \sqrt{\big(\sum_{j=1}^7(4j+1)|u_j|^2+
 |\sum_{j=1}^7(4j+1)u_j^2|\big)/8}.
$$
Indeed use $b_1=-\sum r_j b_j$ and project the complex vector onto a real axis. Add $R_i$ for the true value. A further choice applies the linear support inequality (6) below to projections of $Z_i b$ in eight directions and then adds $R_i$. The listed directions differ from the exact unit vectors spaced by $\pi/8$ by less than $2\cdot10^{-6}$ in norm (e.g. by half-angle radicals). Thus their lengths are below $1.001$ and the maximum absolute projection is at least $0.98$ times the norm. The same argument applied directly to the physical chords accumulates bounds for eight projections of $D_i\ell_i$. From any valid bound $B_i^{\rm lin}$ on $|D_i\ell_i|$ use
$$
 Y_i=\min\{\text{oldY}_i,\ E_i+B_i^{\rm lin}/d_i\},\qquad 0<d_i\le|D_i|.
$$
If a refinement is unavailable keep the original valid estimate. This updates the **input** to subsequent cells without assuming anything about the terminal match.

## 5. Signed nonlinear contribution

The additional test in `jet` in `verify.cpp` uses (1) integrated exactly. At the cut, on a single path,
$$
 e_{\rm cut}=Z_{\rm end} b - \int D e^2\,dt+\xi,\qquad
 |\xi|\le R_{\rm def}+R_{\rm end}.
$$
All squares here are complex squares without conjugation. To compute a common real-coefficient quadratic form, approximate the integral by a trapezoid sum, then approximate its knot values by the square of the computed prefix divided by $D$. We give each error charge, including jumps.

* Within a cell $F=D e^2$ satisfies $\dot F=2D e(\rho+WN f-pe-e^2)$. Integration by parts gives a trapezoid error bounded by $h^2\sup|\dot F|/4$ since $\int_0^h|t-h/2|dt=h^2/4$. The resulting charge is
$$
 (h/2)d_{\max} B\, [\alpha+(h/2)N_*T_0^2+h B(P+B)] .
$$
* At the inward end of that cell replace the pre-jump value of $F$ by its post-jump value. Charge $(h/2)|D_i|\eta(B+Y_i)$ using the bounds on both sides. The initial endpoint is omitted with charge $(h_0/2)|D_{\rm start}|Y_{\rm start}^2$.
* Let $w_i$ be half the sum of the adjacent step lengths, using zero for a missing next step. Put $\Delta_i=E_i+R_i/d_i$. Then $|e_i-Z_i b/D_i|\le\Delta_i$. Replacing the term at this knot by $w_i(Z_i b)^2/D_i$ costs at most $w_i|D_i|\Delta_i(2Y_i+\Delta_i)$. In the far region (cell starting at local $z\ge2$) omit this proxy as well and charge $w_i|D_i|(Y_i+\Delta_i)^2$ additionally.

Consequently with $Q=\sum_{\rm retained}w_i Z_i^{\mathsf T}Z_i/D_i$ and $\mathcal E$ the sum of all those charges plus $R_{\rm def}+R_{\rm end}$,
$$
 |e_{\rm cut}-Z_{\rm end}b+b^{\mathsf T}Qb|\le\mathcal E .
 \tag{4}
$$
This is a nonasymptotic estimate. In particular there is no small-profile assumption and no uncharged third-order term.
## 6. Separation for the whole family

Combine the two paths by addition, conjugating the second. Write $v$ for the sum of the representatives, $Z,Q$ for the combined coefficients of (4), and $\mathcal E$ for the sum of its two error radii. Pick a real planar vector $d$ and denote projection by $d\cdot$. Put $L=d\cdot Z$, $R=d\cdot Q$. A lower bound for the projected match is
$$
 d\cdot v+L b-b^{\mathsf T} R b-|d|\mathcal E .
$$
For nonnegative numbers $\lambda_i,\tau$, consider the symmetric matrix
$$
 S=-R+\sum_i\lambda_i A_i^{\mathsf T} A_i+
       \tau\,\operatorname{diag}\big(1/(4j+1)\big)_{j=2}^7 .
$$
$A_i$ are sample rows from (2). The routine **positive** checks that all successive Schur pivots are strictly positive by interval elimination on the lower triangle. For any vector $b_0$, the nonnegativity of $(b-b_0)^{\mathsf T} S(b-b_0)$, the sample constraints and (2) now give the lower bound
$$
 d\cdot v-\tfrac14(\tau+\sum_i\lambda_i)-b_0^{\mathsf T}S b_0+
 (L+2 b_0^{\mathsf T}S)b-|d|\mathcal E .
 \tag{5}
$$
For the last linear form use, for any real row $l$ and any real weights $u_i$,
$$
 |l b|\le \tfrac12\sum_i |u_i|+
 3\sum_j |l_j-\sum_i u_i A_{ij}|.
 \tag{6}
$$
This follows by adding and subtracting the sampled forms and using $|b_j|<3$. All six residuals are charged. In particular simplex optimality, exact feasibility and coverage by a sampling grid are unnecessary. Artificial columns are discarded. The center in **separate** is selected by interpolation as described above. It need not be admissible. Multipliers, directions and $\tau$ are heuristic proposals, used as actual binary numbers, with nonnegative quadratic multipliers and a fresh interval test of (5)–(6). A strictly positive lower endpoint excludes matching.

### Inherited tests on the other boxes

These are Zhang’s other sufficient tests. The simplest accepts if $|v|>Y_++Y_-$. Otherwise use the combined first-order formula with error $E_++E_-$ from §3. Fold the kernels against even $f$ onto $[0,8]$. At positive physical $z$ above the cut sum the right and conjugated reflected coefficients. Below the cut both terms come from the reflected path. The coefficient at the cut agrees from either side because both terminal propagators are one. At zero take both limiting values. Reflect negative cells by reversing the endpoint order. Denote the resulting kernel by $K_F$ and the sum of the two physical chord errors by $\chi_F$.

* For a projected match subtract $a_*+b_*z^2$ from $d\cdot K_F$ inside the integral. The two moments cancel this on $[0,12]$ leaving at most $10^{-26}(|a_*|+144|b_*|)$ from the omitted tail since $\int_8^{12}N\le e^{-64}/4$. For each cell charge $hN_*/2$ times the average of the absolute endpoint residuals plus $|d|\chi_F+h^2|b_*|/4$ inside that same factor. The last term is the quadratic chord error. This covers both unrotated and rotated multiplier tests.
* Alternatively apply (3) to the folded kernel, with $\chi_F$ and its folded chord, then (6) to the six projected coefficients. The prefix refinements of §4 may reduce $E$ as described there. In both cases the test requires $d\cdot v$ to exceed all costs including $|d|(E_++E_-)$.

## Arithmetic model

For mesh level $L$ the steps from 8 to 3, 3 to 1 and 1 to $-1/4$ are respectively $2^{-L}$ times $1/16,1/64,1/128$. Both paths terminate at the same physical plane $0,9/64$ or $1/4$, with opposite reflected coordinates. Knots, lengths and half-sums of neighboring lengths are exact dyadics. The free wall radius uses the actual binary literal `1e-5`, larger than the analytic first-exit radius.

For $0\le x\le64$, `em` encloses $\exp(-x/128)$ by degree 16 with error at most $2^{-17}/17!$ before seven interval squarings. For the complex flow the norm check $|x|<1/2$ bounds the degree-11 remainder by $2/(2^{12}12!)$. `audit_cover.py` compares both with the binary values of the pads. Reciprocal calls require a positive lower endpoint. Products use the extrema of the four rounded endpoint products before widening. Signs, minima and maxima require no numerical approximation. The relative pad is eight binary64 unit roundoffs: even allowing one unit for the input operation and rounding of the widened endpoint leaves slack, and the absolute floor dominates any subnormal rounding. Widening aborts on nonfinite arguments.

The arithmetic model is IEEE binary64, round to nearest, gradual underflow, correctly rounded basic operations and square root, no excess precision, reassociation or fused contraction. The interval endpoints are dyadic rationals widened by $2^{-50}|x|+10^{-280}$ on rounded results, as in the standard run of #810. This dominates ordinary rounding including endpoint formation and the subnormal floor. Exponentials used in inclusions have explicit series tails; ordinary trigonometric functions only propose directions or clamped samples. The upper calculation uses padded dyadic intervals, not the Arb integration of the lower witness.

## Exact partition and acceptance

Start with the 384 closed rectangles indexed by $0\le i<32$, $1\le j\le12$ with sides $[i/32,(i+1)/32]$ and $[j/16,(j+1)/16]$. For $i=10$ and $8\le j\le11$, bisect both axes six times before testing. Each of these four rectangles gives 64 tasks, one per row of 64 subrectangles. Each other rectangle is one task, giving 636 in total. All centers and half-widths are exact dyadics. A failing test recurses on all four children; unresolved depth 15 is a failure. No failed parent or untested child counts toward the sum.

Every accepted leaf must have strictly positive finite separation. A depth $d$ leaf contributes $4^{15-d}$ units. `contour.cpp` checks each task, and `audit_cover.py` checks the complete task set with no duplicates, positive margins and aggregate $384\cdot4^{15}$ units. The stored rows describe a successful run, not a substitute for recomputation: `upper.py` recompiles, runs every task at the recorded resolution and checks the new partition. Positive margins are separation diagnostics, not errors to add to $\sigma$.

Each line of `cover.txt` has fields `PASS block column row mesh units leaves depth minimum`. The initial parameter rectangles of a task form a forest with either one or 64 roots. Replacing one rectangle by four increases the leaf count by three and preserves units. Recursive success requires all children, so the construction proves coverage; equal area alone would not do so. Closed children share only their boundaries.

The recorded cover has 636 tasks, all at mesh level 1, totaling 412,316,860,416 units and 303,927 accepted leaves. The maximum depth is 10. The smallest printed separation is $1.49799570318\cdot10^{-10}$ at $(9,10,47)$. The entire unsplit task $(10,11,0)$ uses 40,963 leaves through depth 9 and has minimum $1.76261501887\cdot10^{-8}$. No unresolved boxes are used. The rectangle exclusion and §1 give $\sigma_*\le 7395/100000$ under the stated arithmetic assumptions.
