# Logarithmic integration on quadratic twists

[中文](HYPERELLIPTIC_TWISTS.zh.md)

The algebraic integral rule can combine independent real logarithms and arctangents on one hyperelliptic curve. It works over rational polynomials throughout the search. Only the rendered primitive needs square roots of constants.

For example, set $D=x^3+x+1$ and $y=\sqrt D$. On each interval with $D>0$ away from the poles,

$$
\int \frac{D'}{y}
\left(\frac{2}{1-2D}+\frac{3}{1-3D}-\frac{5}{1+5D}\right)dx
=
\sum_{d\in\{2,3\}} \sqrt d\log\left|\frac{1+\sqrt d\,y}{1-\sqrt d\,y}\right|
-2\sqrt5\arctan(\sqrt5\,y)+C.
$$

The three squared residues have distinct square classes $2,3,-5$. The algorithm may return an equivalent expression using the complementary arctangent. Adding $dx/y$ leaves every residue unchanged but adds a holomorphic differential. The final rational identity check rejects the old primitive in this case.

## Reduction and residue spectrum

Write the integrand as $a+b y$ over $\mathbb Q(x)$ with $y^2=D$ square-free and $N=\deg D\ge3$. When a polynomial square $s^2$ has been removed, the generator used in the expression is the original radical divided by $s$ on intervals where $s\ne0$. This retains the sign of the selected sheet.

The constant, linear and quadratic parametrizations use the positive square root of the reduced polynomial. For a nonconstant removed factor $s$, the code first checks the sign of $s$ on $D>0$, excluding its zeros. Put $B=\operatorname{rad}(sD)$. Every bounded open sign cell contains a root of $B'$ by Rolle's theorem. At each distinct real root of $B'$, the expression $(1+\operatorname{sgn}D)(1\pm\operatorname{sgn}s)$ counts four or zero. Four Sturm–Tarski queries and the signs at both infinities determine which sheets occur. A uniformly negative sign reverses the odd coefficient. When both signs occur the single-sheet parametrization declines. For example $s=x-10$ is negative throughout $1-x^2>0$, whereas $s=x$ changes sign there.

The ordinary derivative of $U+Vy$ is $U'+L(V)/y$, where $L(V)=DV'+D'V/2$. The scalar Abelian reducer acts on $a$ and $Db$ separately. For a ramified factor $w\mid D$, the leading pivot of $L(V/w^k)$ is $(1/2-k)(D/w)w'$ modulo $w$. At infinity the leading pivot on $x^j$ is $(j+N/2)\operatorname{lc}(D)$. Exact differentiation checks the resulting primitive plus remainder in the input field.

For the residual odd form $\omega=H\,dx/(Sy)$, take $S$ monic, square-free and coprime to $D$. Set $m=\lceil N/2\rceil$. A pole of order greater than one at infinity excludes a sum of logarithmic derivatives. When $N=2m$ and $\deg H=\deg S+m-1$, move the simple pole to $t=0$ by $x=a+1/t$, $Y=t^m y$, choosing $S(a)D(a)\ne0$. Then $\omega=-t^{m-2}(H/S)(a+1/t)\,dt/Y$. The inverse map clears its chart denominator before rendering.

In $\mathbb Q[x]/S$, compute $V=H/S'$ and $U=V^2/D$. The values of $U$ are the squared residues. For $s=\deg S$, interpolation gives

$$
\operatorname{Tr}(U^j)=[x^{s-1}](S'U^j\bmod S).
$$

Streaming Berlekamp–Massey recovers the shortest recurrence for these traces. Its polynomial is the product of $z-u$ over distinct values $u$, since each value occurs with a nonzero multiplicity. Early termination requires exact annihilation of $U$. The rational roots give the support blocks $\gcd(S,U-u)$, whose product must equal $S$. This can replace factorization of a high-degree support by factorization of a small residue polynomial. If the moment computation exceeds its coefficient budget, the solver tries checked factorization of $S$.

## Principal multiples in rank two

Group nonzero values with rational-square ratios. In one group write $u_i=\delta k_i^2$ with positive integral $k_i$ of gcd one. On $Z^2=\delta D$ the positive residue $k_i\sqrt\delta$ selects $Z=V/k_i\bmod w_i$. Form

$$
A=\prod_i w_i^{k_i},\qquad J=\prod_i(w_i,Z-V/k_i)^{k_i}.
$$

For a multiple $n$, put $T=A^n$. The numerator $P+ZQ$ of the log argument must belong to $J^{2n}$, since division by $T$ removes $nk_i$ orders on each branch. Regularity at infinity requires $\max(\deg P,m+\deg Q)\le\deg T$. The algorithm multiplies a two-row polynomial basis by each pair of ideal generators and reduces the four rows to shifted weak Popov form. Distinct leading positions prevent cancellation of the largest shifted leading term. Thus a short vector exists exactly when a basis row meets the bound.

A modular pass checks that the determinant degree remains $2\deg T$ at each order. Modulo the monic $T^2$, this preserves the dimension of the generated subspace under specialization. A primitive integral scaling of a rational short vector must therefore survive. A modular miss can eliminate the bounded search. A hit always requires a rational reconstruction by repeating the lattice operations over $\mathbb Q$.

The solver checks $P^2-\delta DQ^2=cT^2$ with $c\ne0$ and sums the following coefficients of $dx/y$ in the original chart,

$$
\frac{\delta}{n}\frac{D(PQ'-P'Q)+D'PQ/2}{P^2-\delta DQ^2}.
$$

The sum must equal $H/S$ exactly. Positive $\delta$ gives $(\sqrt\delta/n)\log|(P+\sqrt\delta\, yQ)/T|$. For $\delta=-\beta^2<0$, the real expression is $-(\beta/n)\arctan(\beta yQ/P)$ or its complementary chart $(\beta/n)\arctan(P/(\beta yQ))$. A signed Sturm remainder chain excludes denominator roots on $D>0$. If neither chart is regular, this route declines.

For $D=x^4+1$ the form $x\,dx/y$ has its poles at infinity. Moving them to $t=0$ gives $A=t$ and $m=2$. The second multiple yields $\frac12\log|x^2+y|$ after restoring the original coordinate.

## Scope

The search uses rational squared residues, $m\le96$, a transformed support of degree at most 96 and $n\deg A\le96$ in each class. Input, trace, reduced lattice and Sturm coefficient checks use 8192-bit limits for numerators and denominators. These are local arithmetic guards. The existing final graph derivative sampling can also decline a candidate, particularly on narrow real domains. A failed search leaves the other algebraic routes or a Hermite identity available and proves no non-elementarity.

The implementation is in [twists.rs](../src/rules/calculus/algebraic_logpart/twists.rs), [spectrum.rs](../src/rules/calculus/algebraic_logpart/twists/spectrum.rs) and [lattice.rs](../src/rules/calculus/algebraic_logpart/twists/lattice.rs).
