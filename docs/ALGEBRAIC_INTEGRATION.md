# Algebraic integration on Kummer covers

[中文](ALGEBRAIC_INTEGRATION.zh.md)

The existing Trager path for `integral` and elementary-integrability analysis works in $Y^n=H(x)$ over $\mathbb Q(x)$. For an input branch $V^n=A/B$, it uses $Y=BV$ and $H=AB^{n-1}$. The final rendering returns to that branch. These routines are internal to [the calculus rules](../src/rules/calculus/trager/mod.rs).

## Two examples

For $p=x^2+1$, $q=x^2+2$, $Y^4=p^2q$ and $V=Y^2/p$, one has $V^2=q$. The identity

$$
\frac{Y'}Y+\frac{2x}{pV}+\frac1V
=\frac{d}{dx}\log\left(Y\frac{V-1}{V+1}(V+x)\right)
$$

requires separate orders at two places above each root of $p$. They are $3,-1$. Each root of $q$ contributes order $1$. The two orders at infinity are $-5,-1$. Counting both roots of each quadratic gives total degree zero.

For $Y^4=x^3+x+4$, the identity

$$
\frac{Y'}Y+\frac{4Y'}{Y^2-2}
=\frac{d}{dx}\left(\log Y+\sqrt2\log\frac{Y-\sqrt2}{Y+\sqrt2}\right)
$$

uses two independent residue directions. Substitution of $Z=\sqrt2 Y$ makes the second logarithm's argument $(Z-2)/(Z+2)$ rational in the new generator. Both identities hold on regular local branches where the expressions are defined.

## Removing repeated poles

[The integral basis](../src/rules/calculus/trager/radical.rs) has coordinates $B_j=Y^j/D_j$, with $D_j=\prod_p p^{\lfloor j m_p/n\rfloor}$ for multiplicities $m_p$ in $H$. Write $B'_j/B_j=a/b$ in lowest terms. Its finite residues lie in $[0,1)$.

For an affine coefficient $N/C$, set $T=\gcd(C,C')$, $R=C/T$, $W=\gcd(T,R)$ and reduce $R/b=E/L$. Put $Z=C'/T-R'$. The equation

$$
CL(\partial_x+a/b)(P/T)=LRP'+(Ea-LZ)P
$$

determines $P\equiv NL(Ea-LZ)^{-1}\pmod W$. At each repeated root of multiplicity $k$, the pivot equals $LR'(\rho-k+1)$ for connection residue $\rho$. This is a unit. One modular inverse removes a layer across all repeated poles of this coordinate, including poles with different orders and ramification. The next repeated part must divide $T/W$. Primitive numerators accumulate over the original $T$, and the full derivative plus remainder is checked in the source extension.

A polynomial primitive of the reduced coordinate $f$ satisfies $bP'+aP=bf$. Its existence requires $\operatorname{den}(f)\mid b$. Each descending power $k>0$ has pivot $k+[x^{-1}](a/b)$, where the second term denotes the coefficient of $x^{-1}$ at infinity. Each step updates at most $\deg b+1$ coefficient positions. A final scalar comparison determines the constant term.

## Residues and principal multiples

[Local coordinates](../src/rules/calculus/trager/closed_fibers/local.rs) use $s=x-A$ at a finite base point or $s=1/x$ at infinity. Let $m$ be the finite multiplicity or $\deg H$, $g=\gcd(n,m)$, $e=n/g$, $r=m/g$. With $s=t^e$ and local unit $h$, write

$$
Y=t^{\pm r} w\left(h(s)/h(0)\right)^{1/n},\qquad W=w^e,\qquad W^g=h(0).
$$

The sign is positive at finite points. The rank-$g$ algebra over $\mathbb Q[A]/p(A)$ accounts for the normalized places. Only $e\mid j$ contributes a residue. At each fixed power of $t$, all participating $j$ agree modulo $e$. Vanishing equations can therefore cancel the common factor $w^{j\bmod e}$.

[The divisor solver](../src/rules/calculus/trager/closed_fibers.rs) builds spectral projectors from the residue's minimal polynomial using prefix and suffix products. It checks each projector's idempotence, eigenvalue and trace. For a projector of rank $d$, a triangular minor selects $d$ scalar rows per jet coefficient that detect vanishing on its image. Finite columns advance by multiplication by $A+s$ in the truncated series.

For a prescribed multiple, a common base denominator needs exponent $\lceil P/e\rceil$ when the largest pole in a finite fiber is $P$. If that denominator has degree $D$ and the largest allowed infinity pole is $P_\infty$, the numerator bound at infinity is $e_\infty D+P_\infty$. The equations enforce every individual order. Total degree zero forces equality whenever a nonzero solution exists on a geometrically irreducible cover.

## Real quadratic directions and limits

[Quadratic twists](../src/rules/calculus/trager/closed_fibers/twist.rs) split an even cover of rank at least four into odd powers of $V=Y^s$ for successive $s=1,2,4,\ldots$. The remaining odd-degree cover or scalar term uses rational residues. For each odd sector of even rank $r=n/s$, the minimal polynomial of the squared residue must split over the rationals. All nonzero squares must belong to one positive square class $d$ within that sector. Substituting $Z=\sqrt d V$ and dividing the differential by $\sqrt d$ gives a rational problem on $Z^r=d^{r/2}H$. Different sectors can use different classes. Only constructed logarithms transfer back. Their slopes and the full primitive are checked in the original extension.

The graph path admits ranks through 16 and uses size, series, reduction and matrix budgets. The principal search tests small multiples and may use a good-reduction torsion bound. Exhausting a search alone cannot prove non-elementarity. Unsupported constant fields, budget exhaustion and unsafe branch denominators can leave a partial identity or an undecided request. A negative decision from a residue-free remainder requires geometric irreducibility and a separate coordinate-wise residue check.
