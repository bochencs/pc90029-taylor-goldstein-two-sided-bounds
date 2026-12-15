# Continuous lower bound for PC-90029

## Exact profile

Let $T=\tanh(48)$, $s=\tanh(4z)/T$, $U=\tanh z$, $N=\tfrac12\operatorname{sech}^2(4z)$, and $q(s)=\sum_{j=0}^7 a_j s^{2j}$. Here $N$ denotes the reference squared frequency. Read $a_2,\ldots,a_7$ in order from `free`. All input decimals denote rationals. The coefficients $a_0,a_1$ are defined by exact equations, not rounded decimals.

Since $N\,dz=T\,ds/8$, define

$$
M_j=\int_0^{12} z^2(1-\tanh^2(4z))s^{2j}\,dz,
\qquad A=\sum_{j=2}^7\frac{a_j}{2j+1},\qquad B=\sum_{j=2}^7 a_jM_j.
$$

Evenness makes $M_j$ the full second moment for the monomial. Solving the two constraints gives

$$
a_1=\frac{M_0A-B}{M_1-M_0/3},\qquad a_0=1-A-a_1/3.
$$

The verifier uses Arb complex ball quadrature on twelve unit segments per moment and checks positivity of the denominator. The integrands are meromorphic with only hyperbolic tangent poles; ball evaluation must enclose them on each quadrature region, with no branch cuts or endpoint limits. Neither the integration domain nor $T$ is replaced by an infinite-domain approximation.

For $x=s^2\in[0,1]$ convert the lower and upper dyadic endpoints of each coefficient ball into exact rational numbers. The degree-seven Bernstein controls are

$$
b_i=\sum_{j=0}^i a_j\binom{i}{j}/\binom{7}{j}.
$$

The weights here are nonnegative, as are the midpoint averages used by de Casteljau bisection. Thus the two rational control lists enclose the controls of the exact polynomial on every descendant interval. The Bernstein basis is nonnegative and sums to one. Checking both strict bounds on every control of every accepted leaf proves the envelope everywhere, including endpoints. The recursion accepts a parent only by this test or by checking both children.

## Analytic shooting and sensitivity

For the certified $k$ and complex $c$ in the upper half-plane set $D=U-c$, $H=Nq(s)$ and

$$
V=k^2+U''/D-H/D^2,\qquad V_c=U''/D^2-2H/D^3.
$$

Solve $w''=Vw$ with $w(-12)=0$, $w'(-12)=1$. The terminal value $F(c)=w(12;c)$ is holomorphic by locally uniform Picard iteration since $D$ never vanishes on the real integration path. Put $v=w_c/64$. Then $v''=Vv+V_cw/64$ with zero initial data. A zero of $F$ supplies a nonzero solution of the original equation.

The verifier advances $(w,w',v,v')$ by Taylor series about each real step origin $z_0$. It uses $h=1/64$ on the two outer intervals and $h=1/512$ on $[-1,1]$. For normalized Taylor coefficients the recurrences are

$$
\begin{aligned}
(n+1)(n+2)w_{n+2}&=\sum_{j=0}^n V_j w_{n-j},\\
(n+1)(n+2)v_{n+2}&=\sum_{j=0}^n(V_j v_{n-j}+(V_c)_j w_{n-j}/64).
\end{aligned}
$$

Ball power series for the exponential and rational operations supply the potential coefficients. Truncation does not change any coefficient used in these recurrences. Values use degrees through 45 and derivatives through 44.

## Disk remainder

For $R=8h$ enclose the entire complex disk $|z-z_0|\le R$. For $m=1,4$ put $b=\tanh(mz_0)$ and $t=\tan(mR)<1$. Since $\tanh u=-i\tan(iu)$ and the Taylor coefficients of tangent are nonnegative by its differential equation, $|\tanh u|\le t$ for $|u|\le mR\le1/2$. The addition formula therefore gives

$$
|\tanh(mz)-b|\le (1-b^2)t/(1-|b|t).
$$

These radii are enclosed by coordinate squares. The verifier checks separation of $D$ from zero and evaluates $q$ after an exact binomial shift in $s^2$ to reduce cancellation. These checks ensure analyticity in a neighborhood of each closed disk. Let $P$ bound $\max(1,|V|+|V_c|/64)$ there, the maximum absolute row sum bound for the first-order system. For $Y=(w,w',v,v')$ set $M_0=\max_j |Y_j(z_0)|$. Picard iteration along any radius gives the solution bound $M=M_0\exp(RP)$. Indeed the term of order $j$ in that iteration is bounded by $M_0(RP)^j/j!$.

Cauchy's estimate applied to each component separately bounds its Taylor coefficient of order $j$ by $M/R^j$. The common absolute tail bound at the step endpoint is therefore

$$
M\sum_{j\ge45}8^{-j}=\frac{8M}{7\cdot8^{45}}.
$$

This includes the derivative tails, and overcounts one term for the values. Adding this radius to both coordinates of each component gives a validated starting box for the next step. The argument works uniformly for a parameter box as well as a point. All analytic enclosures use 256-bit working precision with outward ball arithmetic.

## Root inclusion and growth

Let $c_0$ be the complex center in the certificate, $r=10^{-18}$ and $Q=[-r,r]+i[-r,r]$. One shot encloses $F(c_0)$ and $F'(c_0)$, and another encloses $F'(c_0+Q)$ using $64v(12)$. Use the dyadic midpoint $J$ of the reciprocal of the first derivative enclosure. The verifier checks $J\ne0$ and, for $E=1-JF'(c_0+Q)$, checks

$$
|\Re E|+|\Im E|<1,\qquad -JF(c_0)+E Q\subset\operatorname{int} Q.
$$

The first inequality bounds the real maximum-norm derivative of $c\mapsto c-JF(c)$. Integration along straight segments gives the second enclosure for its image relative to $c_0$, since the derivative enclosure is convex. Contraction on the closed square yields a fixed point and hence a zero of $F$. The square lies in the upper half-plane and the wavenumber lies in the required interval. Consequently

$$
\Gamma_*\ge k(\Im c_0-r)=0.073635245000711887178472505715212216>0.07363524500071188.
$$

No spectral truncation, branch classification, or assertion concerning other profiles is needed for this inequality.

## Diagnostic mode

The optional `--nearby` check applies the same proof to `nearby.json` with radius $10^{-21}$ and $k=0.636702537537$. It verifies both ends of the growth interval by multiplying the bottom and top of the square by $k$. The real part differs from $0.352538585663$ by less than $2\cdot10^{-21}$. This is an existence check, not a maximization theorem, and neither endpoint of the global enclosure depends on it.
