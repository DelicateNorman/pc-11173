---
title: "An effective APPT purity threshold and absolute separability below it"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-11173"
---

# Statement and scope

Put $d=mn$, $7\le m\le n$. A decreasing spectrum on $\mathbb C^m\otimes\mathbb C^n$ is absolutely separable (AS) if its whole unitary orbit is separable, and absolutely PPT (APPT) if the orbit has positive semidefinite partial transpose. AS implies APPT. Use unnormalized nonnegative lists $v\ne0$ and write $P(v)=\sum v_i^2/(\sum v_i)^2$ for purity after normalization. Exponents in square brackets indicate repetitions. Set
$$
 B_m=\frac{m^2+5m+7}{4},\qquad n_0=1+\lfloor B_m\rfloor,\qquad
 h_0=\left\lceil\frac{(m-1)n}{2}\right\rceil .
$$
The central spectrum is proportional to $((1+2/(m-1))^{[h_0]},1^{[d-h_0]})$.

**Theorem.**

1. For **every** $m\ge64$, the central spectrum is the unique ordered purity maximizer for both APPT and AS when $n\ge n_0$. At $n=n_0-1$ an explicit AS spectrum beats the central purity. Thus the least threshold for persistent central optimality is exactly $n_0$.
2. For every $m\ge7$, central uniqueness for both classes holds whenever
$$
 n\ \ge\ 4m+\frac{m^3}{4(m-1)}+1.                                    \tag{1}
$$
3. Along **any** sequence $m\to\infty$ with $\liminf n/m>7+2\sqrt{10}$, eventually **every** APPT purity maximizer is AS. In particular the two maximal purities agree throughout this asymptotic regime, even when the central spectrum loses.

**Prior work.** Tran [1] introduced the relevant three-level family and obtained central optimality in large dimensions. Jung [2] improved the sufficient condition to $n\ge(m+1)^2$. Chen [3] uses row Schur constraints for finite-dimensional certificates. Most importantly, Correia [4, Theorems 1, 3 and 4] proved that the three-level family is AS, treated $4\le m\le10$, and obtained exactly the threshold $1+\lfloor B_m\rfloor$ for sufficiently large $m$. That result explicitly leaves the start of the asymptotic conclusion ineffective. We claim no priority for the threshold formula. Our contribution is a proof with a specified start at 64 and a range of AS optimality extending below the threshold, including sequences with $n/m^2\to0$. This gives a partial answer to PC-11173. We do not determine whether some remaining dimensions have a strict gap.

Our main estimate pairs the ordered head and tail errors on a common row of the spectral PPT test while retaining the nonzero background in the entire complementary block. We show that the extra sum of squares on that row cannot exceed that of a single concentrated error. Quantitative estimates on the other entries then control near equality. We use the endpoint reduction and the two-coordinate test of [4, §§5,7]. The proof below supplies the needed spectral and separability facts as well.

# Spectral tests and reduction

Put $r=m(m-1)/2$, $s=m(m+1)/2$, $k=m-1$. Assign the top $r$ entries of a spectrum to edges $i<j$ and the bottom $s$ to positions $i\le j$ of a symmetric array of size $m$, independently in every order. Pair the latter with $v_iv_j$ and the former with $-v_iv_j$. APPT is equivalent to nonnegativity of the sum for all $v_i\ge0$ and assignments. Indeed a rank-one projector onto a vector with Schmidt coefficients $v_i$ has partial transpose with nonzero list drawn from $v_i^2,\ \pm v_iv_j$ for $i<j$, with the rest zero. Testing the partial transpose of the orbit on each such vector gives precisely this minimum, by reverse pairing of eigenvalues. The pairing follows from the doubly stochastic matrix of squared basis overlaps or summation by parts. This is the spectral test used in [1,4].

The largest of the bottom $s$ entries is positive, since otherwise testing two ones and zeros elsewhere forces the entire list to vanish. Scale it to one. Write the smallest of the top $r$ entries as $1+x$, and write the two ends as
$$
 1+x+u_i\quad(1\le i\le r),\qquad
 1-f_j\quad(1\le j\le s)
$$
where both $u,f$ are decreasing, nonnegative, with $u_r=f_s=0$. The second list is read from the bottom up. In the test the baseline is
$$
 \mathcal L(v)=\sum_i v_i^2-x\sum_{i<j}v_i v_j .
$$
It must dominate the sum of all deviations $u_i,f_j$ weighted by their assigned products. Testing all ones gives
$$
 T:=\sum u_i+\sum f_j\le g:=m-rx,\qquad 0\le x\le x_0:=2/k.
$$
Every middle entry can vary freely in $[1,1+x]$. At a purity maximum every one is at an endpoint, since a nontrivial convex combination gives a convex combination of the normalized lists with trace-adjusted weights, and squared norm is strictly convex. Maximizers exist by compactness. Thus for some $r\le h\le d-s$, the list has baseline $((1+x)^{[h]},1^{[d-h]})$. With
$$
 S=d+hx+\Delta,\quad \Delta=\sum u_i-\sum f_j,\quad
 Q=\sum u_i^2+\sum f_j^2,\qquad E=Q+xT ,
$$
the sum of entries is $S$, and
$$
                          P=\frac{(2+x)S-d(1+x)+E}{S^2}.              \tag{2}
$$

The single-head-deviation boundary is
$$
 z_*=\frac{(2+x)(2-kx)}{2-(m-3)x},\qquad
 \alpha=\frac{2x}{2-(m-3)x}.
$$
Indeed testing at $(1,1,\alpha,\ldots,\alpha)$ with the first deviation on edge $(1,2)$ gives $\mathcal L=z_*$ and $0\le\alpha\le1$, so
$$
                      u_1+\alpha^2(T-u_1)\le z_* .                     \tag{3}
$$
Conversely the baseline with $u_1=z_*$ as its only deviation is APPT. The matrix of $2(\mathcal L(v)-z_* v_1v_2)$ has diagonal 2, nonpositive off-diagonals and null vector $(1,1,\alpha,\ldots,\alpha)$. For $x>0$ the positive diagonal congruence by this null vector gives a graph Laplacian. For $x=0$ the claim is immediate. Permutations cover all assignments.

**Absolute separability on this boundary.** We recall the argument of Correia [4, Lemma 2.1 and Theorem 1]. Test the orbit against a block-positive Hermitian $W$ of unit trace. These tests suffice by finite-dimensional cone separation, since nonzero block-positive witnesses have positive trace, as seen by testing product bases and using polarization. Take a normalized lowest eigenvector in Schmidt form $\sum_i c_i|ii\rangle$, and order the first-factor blocks $W_{ij}$ by decreasing $t_i=\operatorname{Tr}W_{ii}$, keeping the paired bases aligned. Then
$$
 \operatorname{Tr} W_-\le\sum_{i<j}\sqrt{t_i t_j},\qquad
 -\lambda_{\min}(W)\le\sqrt{t_1t_2}.
$$
For the first, block positivity gives $|\langle y,W_{ij} y\rangle|\le\sqrt{\langle y,W_{ii}y\rangle\langle y,W_{jj}y\rangle}$. Sum over an eigenbasis of an optimizing unitary in the trace-norm dual formula and use Cauchy–Schwarz. Thus $\|W_{ij}\|_1\le\sqrt{t_i t_j}$, and the triangle inequality for the full trace norm gives the claim. For the second, average the product projector of the unnormalized vectors $(c_i\sqrt{b_i}\,e^{i\theta_i})_i$ and $(e^{-i\theta_j}/\sqrt{b_j})_j$ padded by zeros, with independent uniform phases. Its expectation is the lowest eigenprojector of the chosen vector plus diagonal terms $c_i^2 b_i/b_j$ at $|ij\rangle$, $i\ne j$. Pairing with $W$ bounds $-\lambda_{\min}$ by $\sum_i c_i^2t_i\max_{j\ne i}(b_i/b_j)$. Use $b_1=\sqrt{t_2/t_1}$, all others one, taking a limit if $t_2=0$. The asserted eigenvalue bound follows.

An unnormalized orbit element of the boundary list is $I+R+z_*|\phi\rangle\langle\phi|$ with $0\le R\le xI$. Its pairing with $W$ is at least $\mathcal L(\sqrt t)-z_*\sqrt{t_1 t_2}\ge0$. This proves AS and includes the central list at $x=x_0$.

# The paired row estimate

Pad $u$ by zeros to length $s$, and put
$$
 z_i=u_i+f_i,\quad Z=\sum_{i=1}^k z_i,\quad C=\sum_{i=1}^k z_i^2,\quad
 \eta=z_*-z_1 .
$$
Assign the first $k$ of each list to the same edges incident at vertex one. Drop all other deviations. The resulting quadratic test is nonnegative for all real vectors since replacing components by their absolute values can only decrease the form. With $\mathbf z=(z_i)_{i=1}^k$ the Schur complement gives
$$
 (x\mathbf1+\mathbf z)^T
 \big((2+x)I_k-x\mathbf1\mathbf1^T\big)^{-1}
 (x\mathbf1+\mathbf z)\le2 .
$$
The inverse is $(I_k+x\mathbf1\mathbf1^T/(2-(m-2)x))/(2+x)$, with positive denominator even at $x=x_0$. Equivalently
$$
 C+F(Z)\le z_*^2+F(z_*),\qquad
 F(Z)=2xZ+\frac{x}{2-(m-2)x}(Z+kx)^2.                                  \tag{4}
$$
Equality on the right follows from the single-head null vector above. As $C\le Z^2$ and $F$ increases weakly, $C\le z_*^2$. Also $C\le4$ by the Schur test after dropping the background $x$. In particular $\eta\ge0$. Since $Q\le\sum_i z_i^2$ and $z_k\le Z/k,\ 2/\sqrt{k}$ (each separately), we have
$$
 E\le xg+z_*^2+\min\left\{\frac{g^2}{4k},\frac{2g}{\sqrt k}\right\}.  \tag{5}
$$
Indeed the remaining squares sum to at most $z_k(g-Z)$. We used $Z(g-Z)\le g^2/4$. Also $z_*\le2$ by testing two ones.

For $0<x<x_0$ define
$$
 \kappa=\frac{2x(2+x)}{2-(m-2)x},\quad
 p=\frac g{m-2},\qquad
 L=\frac{(\kappa-p)z_*}{\kappa+z_*}-p.
$$
When $\kappa\ge p$, a stronger estimate is
$$
                 Q\le z_*^2-L\eta-2u_1 f_1 .                          \tag{6}
$$
In fact put $w=Z-z_*$. The discarded squares are at most $p(w+\eta)$ because $z_k\le(Z-z_1)/(k-1)$. For $w\ge0$, (4) implies $z_*^2-C\ge\kappa w$, while $C\le z_1 Z$ gives $z_*^2-C\ge z_*\eta-z_* w$. Subtract $pw$ from the maximum of these bounds and minimize at their intersection. For $w<0$ we directly have $z_*^2-C\ge z_*\eta$. Subtracting the remaining $p\eta$ cost and using $u_1^2+f_1^2=z_1^2-2u_1 f_1$ gives (6).


# The central comparison and rounding

Write
$$
 N=(m^2-1)n,\quad U=m/N,\quad D=1+(m+1)x/2,\quad
 S_c=(2+x)/(2U).
$$
The central purity $P_c$ equals $U$ for even $(m-1)n$, and $U(1-1/(N+1)^2)$ otherwise. Indeed, at $g=0$ the deviations vanish, and $S-S_c=(2h-(m-1)n)/k$. The quantity $|S-S_c|/S$ is uniquely minimized at $h_0$, since the positive half-step has the larger denominator in a tie. Substitution in (2) gives the formulas. More generally,
$$
                    (U-P) S^2=U(S-S_c)^2+gD\, n/m^2-E .             \tag{7}
$$

To use (7) in odd parity we record a rounding estimate valid for $n\ge4m$:
$$
 (P_c-P)S^2\ge gD\,n/m^2-E-\epsilon_m g/m^2,\qquad
 \epsilon_m=\begin{cases}1&7\le m<64,\\1/8&m\ge64.\end{cases}          \tag{8}
$$
In fact at $g=0$ for the same integer $h$ one has $S/(N+1)-|S-S_c|\le0$. Since $x=x_0-2g/(mk)$, changing to the actual $g$ increases this difference by at most
$$
 gK,\qquad K=1+\frac{n(1+1/m^2)}{k}+\frac1{N+1}.
$$
Indeed $\Delta\le g$ and $|2h-1/U|\le d(1+1/m^2)$. If the difference is positive multiply by $S/(N+1)+|S-S_c|\le2S/(N+1)$. Since $S\le(1+3/k)d$, the loss in (7) is at most $2USgK/(N+1)$. To bound it, use
$$
 \frac{2USKm^2}{N+1}\le
 \frac{2(1+3/k)}{(1-1/m^2)^2}
 \left[\frac{1+1/N}{4m}+\frac{1+1/m^2}{k}\right]<\epsilon_m .
$$
The final comparison follows at $m=7,64$ respectively by monotonicity and $N\ge4m(m^2-1)$. This proves (8).

**All dimensions from seven.** For $g>0$, (5) gives $E/(gD)\le R_0$, where
$$
 R_0=\frac{x+z_*^2/g+g/(4k)}D\ \le\ \frac4m+\frac m{4k}.               \tag{9}
$$
To check the second inequality set $y=g/(m-g)$ and use continuity at $g=m$. The right side minus $R_0$ times the positive denominator $2mk(ky+2m)(ky+2)^2$ is the quadratic
$$
 k^2(m^3-4m^2+36m-32)y^2-4k(m^3-14m^2+4m+8)y
 +4m(m^2+12m-12).
$$
Its discriminant is $-64(m-2)^2k^3(3m-2)^2$. By (8), including its strict rounding estimate for $g>0$, condition (1) excludes every noncentral maximizer.

# Exact threshold for $m\ge64$

We prove for $0<g\le m$ that
$$
 \frac{E}{gD}<\frac14+\frac5{4m}+\frac{15}{8m^2}.                      \tag{10}
$$

**Outside the interval $[1,4]$.** For $0<g\le1$ or $4\le g\le32$, $R_0<1/4+5/(4m)$. Here and below the short polynomial checks are specified exactly, with a reproducible script. Form
$$
 H=(1/4+5/(4m)-R_0)\,4mk[(m-3)g+2m]^2[2m^2-(m+1)g].
$$
This is a polynomial of degree at most three in $g$. For $(a,b)=(0,1),(4,32)$ respectively substitute $m=64+v$, $g=(a+bt)/(1+t)$ and multiply by $(1+t)^3$. All coefficients in degrees $0$ through $3$ in $t$ and $0$ through $6$ in $v$ are positive, with least coefficients $2,8$ respectively. This includes $g=b$ by the leading coefficient.

For $g\ge32$ place the first $55$ pairs of deviations on the complete graph on eleven vertices and test with ones there and zero elsewhere. Thus $55 z_k\le11$, since $55\le k$. The remaining squares after the first $k$ are bounded by $z_k(g-k z_k)$ and $0\le z_k\le1/5$. If $g\le2k/5$, divide this bound by $g$ to get at most $1/10$. Otherwise the bound divided by $g$ is at most $1/5-k/(25g)$. Using $x/D\le1/m$, $z_*^2\le4$, we obtain
$$
 \frac E{gD}\le\frac1m+
 \max\left\{\frac18+\frac1{10},\,\frac15+\frac{4-63/25}{32}\right\}
 <\frac14+\frac5{4m}.
$$

**Inside $[1,4]$.** Testing with $(1,1,\alpha,\ldots,\alpha)$ and placing both $u_1,f_1$ on the same edge gives $T-z_1\le\eta/\alpha^2$. In (6) we have $L\ge x/\alpha^2$. To see this write $q=p+x/\alpha^2$. It suffices to check
$$
                      q/z_*+(q+p)/\kappa\le1 .
$$
Use $x\le2/63$, $p\le g/62$, $z_*\ge2g/(2+g)$, $\alpha\ge2(1-g/64)/(2+g)$ and $\kappa\ge4(1-g/64)/(1+g)$ by substitution. Bound $z_*$ from below at the left endpoint, and the other bounds at the right endpoint of each of $[1,2]$ and $[2,4]$. This gives a strict inequality on both. Thus
$$
                E\le z_*^2+x z_*,\qquad R_1=\frac{z_*(z_*+x)}{gD}.
$$
The following two algebraic comparisons finish (10) and prepare the reverse example. Write $b_m=1/4+5/(4m)$ and $c=2+6/m$. Then
$$
 R_1<b_m+\frac{15}{8m^2}\quad(1\le g\le4),\qquad
 R_1\big|_{g=c}>b_m+\frac{13}{8m^2}.                                  \tag{11}
$$
For the upper comparison set
$$
 P_3=(b_m+15/(8m^2)-R_1)\,8m^2[(m-3)g+2m]^2[2m^2-(m+1)g].
$$
This cubic in $g$ has negative leading coefficient $-2m^5+29m^3-37m^2-7m-135$. Put $A=P_3(c),\,B=P_3'(c),\,C_0=P_3''(4)/2$. Then $P_3(g)\ge A+B(g-c)+C_0(g-c)^2$ on the interval. After substituting $m=64+v$ the polynomials $C_0$ and $m^4(4AC_0-B^2)$ have strictly positive coefficients. For the lower comparison, $(R_1(c)-b_m-13/(8m^2))\,8m^2(2m^2-9)^2(m^3-m^2-4m-3)$ likewise has strictly positive coefficients after that substitution. These sign checks involve degrees at most 14 and prove (11).

**Integer threshold.** Since $m(m+5)$ is even, $n_0\ge m^2 b_m+2$ and $n_0-1\le m^2 b_m+3/2$. For $n\ge n_0$, (8) and (10) exclude $g>0$. For $n=n_0-1$, take $g=c$, the single-head boundary list and $h$ nearest to
$$
                 (S_c-d-z_*)/x .
$$
This lies in the permitted multiplicity range after rounding. Indeed its ratio to $d$ is $(1-1/m^2)/2-1/(m^2x)-z_* /(dx)$, between $1/3$ and $1/2$ since $x\ge1/m$, $z_*\le2$, $d\ge m^3/4$. Also $r,s\le m^2$. By (7), (11),
$$
 (P-U)S^2 > gD/(8m^2)-U x^2/4>0 ,
$$
using $|S-S_c|\le x/2$. This AS list strictly beats the center, proving the exact eventual threshold.


# Equality of maxima at bounded aspect ratio and beyond

We now prove assertion 3. Consider any sequence with $m\to\infty$ and
$$
                         \liminf n/m>7+2\sqrt{10}.
$$
Work along a subsequence of noncentral APPT maximizers, taking further subsequences when necessary. By Section 5 we can suppose $\tau=n/m^2\le1$. We have $g>0$.

**A grouped bound for the tail.** For $g\ge1$ take $a=\lceil g/2\rceil$, $b=m-a$. Assign the first $ab\le r$ pairs of deviations to the edges between a set of $a$ vertices and its complement of $b$ vertices, in consecutive groups of $b$. Denote their respective sums by $J_i$, $1\le i\le a$. Test with entries $y_i\ge0$ at the first $a$ vertices and ones on the rest. Drop all other deviations and the nonpositive baseline terms on edges meeting the first set. Then
$$
              \sum_{i=1}^a (J_i y_i-y_i^2)\le b-xb(b-1)/2.
$$
Take $y_i=J_i/2$. By decreasing order, the squares in group $i+1$ sum to at most $J_i^2/b$. Every entry after group $a$ is at most $g/(ab)$, and their sum is at most $g$. Since $b\le k$,
$$
 \sum_{i>k} z_i^2 \le 4\left(1-\frac{x(b-1)}2\right)+\frac{g^2}{ab}.
                                                                         \tag{12}
$$
Consequently with $\rho=g/m\in[0,1]$,
$$
 E\le z_*^2+\rho\left(8-4\rho+\frac{2}{1-\rho/2}\right)+O(1/m)
 \le z_*^2+10g/m+O(1/m).                                               \tag{13}
$$
Indeed $x=2(1-\rho)/(m-1)$, $b=m(1-\rho/2)+O(1)$ and $a\ge g/2$. The contributions of the first term in (12) and of $xg$ are respectively $6\rho-2\rho^2+O(1/m)$ and $2\rho-2\rho^2+O(1/m)$. For $g<1$ the same final bound follows from (5). The error constants are uniform.

**Localization.** We show $g$ stays bounded away from zero and $\limsup g^2/m<4$. As $P\ge P_c$, (8) and (13) yield $g=O(1)$ if $\tau$ is bounded below by a positive constant. In this case $E\le g^2+xg$ and (8) also bound $g$ away from zero.

Suppose instead $\tau\to0$. Test with $g'=\sqrt{8/\tau}$ and the single-head boundary spectrum in Section 2 at that value. Here $g'=O(\sqrt m)$, so $x'\ge1/m$ eventually. Again take $h$ nearest to $(S_c'-d-z_*')/x'$, with primes referring to this trial. Its ratio to $d$ tends to $1/2$, whereas $r/d,s/d$ have upper limits below $1/10$. The trial therefore exists. Since $z_*'\ge 2g'/(2+g')$, $D'=2+o(1)$ and $S'/d=1+O(1/m)$, (7) yields
$$
 d^2(P'-U)\ge4-16/g'-2\tau g'+o(\sqrt{\tau})
              =4-8\sqrt{2\tau}+o(\sqrt{\tau}),
$$
where $U(S'-S_c')^2\le U(x')^2/4$ and $1/m=o(\sqrt\tau)$. Hence at a maximizer, using $S/d=1+O(1/m)$, (7) gives
$$
 E-\tau g D\ \ge\ S^2(P-U)\ \ge\ 4-8\sqrt{2\tau}+o(\sqrt\tau).         \tag{14}
$$
By (13), $D\ge1$ and $\liminf m\tau>10$, this implies $g=O(1/\sqrt\tau)$. Also $g\to\infty$, since otherwise on a bounded subsequence $z_*^2$ would be bounded strictly below four, by $z_*=2g/(2+g)+O(1/m)$ uniformly for $0\le g\le m$. In particular $D=2+o(1)$ and
$$
              z_*^2=4-16/g+O(1/g^2+1/m).
$$
Comparing (13) and (14) first gives $1/g=O(\sqrt\tau)$, by absorbing $O(1/g^2)$ into $16/g$ for large $g$. Now pass to a subsequence on which $a_0=m/n\to A$ and $g\sqrt{\tau}\to B>0$. Dividing the comparison by $\sqrt\tau$ gives
$$
 \frac{16}{B}+(2-10A)B\le8\sqrt2,\qquad
 AB^2\le\frac{8A}{(1-\sqrt{5A})^2}<4.                                   \tag{15}
$$
The second inequality uses the larger quadratic root and $A<1/(\sqrt5+\sqrt2)^2$. Since $g^2/m=a_0(g\sqrt\tau)^2$, the strict limsup follows by considering a subsequence approaching it. These arguments also give $C\to4$ when $\tau\to0$, since $E\to4$, $xg=o(1)$ and (12) tends to zero.

**A stricter row estimate.** We now retain the cost of all the entries omitted in (4). Write $R=T-Z$, $w=Z-z_*$, and
$$
 b_*=\frac{x}{2-(m-2)x}\left(1+\frac{Z}{2+x}\right),\quad
 a_*=F'(z_*),\qquad \theta=\frac{a_*}{a_*+z_*+z_1}.
$$
The optimizing test for the Schur complement in Section 3 puts value one at the first vertex and the remaining values equal to
$((2+x)I_k-x\mathbf1\mathbf1^T)^{-1}(x\mathbf1+\mathbf z)$. Every such value is at least $b_*$. Thus every unassigned deviation has coefficient at least $\min(1,b_*)^2$ at this test, including diagonal positions. In (4) the extra term on the left is at least $2(2+x)\min(1,b_*)^2 R$, accounting for the factor two in the quadratic form and the factor $2+x$ in the inverse. By convexity of $F$ we obtain
$$
 z_*^2-C\ge a_* w+2(2+x)\min(1,b_*)^2 R .
$$
Also $C\le z_1 Z$ gives $z_*^2-C\ge z_*\eta-z_1 w$. Combine these bounds with weights $1-\theta,\theta$. Since $(1-\theta)a_*-\theta z_1=\theta z_*$, the resulting coefficient multiplies $w+\eta=Z-z_1\ge0$ regardless of the sign of $w$. As in (6) the remaining paired squares are at most $p(Z-z_1)$, $p=g/(m-2)$. Consequently
$$
 z_*^2-Q\ge(\theta z_*-p)(Z-z_1)
    +2(2+x)(1-\theta)\min(1,b_*)^2 R+2u_1 f_1 .                         \tag{16}
$$
We will also use the bound
$$
                  f_1\le\frac{(2+x)(2-kx)}{2(2-(m-2)x)} .
$$
Indeed put $f_1$ at a diagonal position, discard all other deviations, and apply the rank-one test to $M=(2+x)I_m-x\mathbf1\mathbf1^T>0$. It gives $2 f_1 (M^{-1})_{11}\le1$.

**Comparison to the single-head boundary.** Write $\delta=z_*-u_1=\eta+f_1$. Denote by $P_*,S_*,E_*$ the data of the single-head boundary list with the same $x,h$. Then
$$
 \begin{aligned}
 (P_*-P)S^2 &= z_*^2-Q+x(z_*-T)
                   +[P_*(S+S_*)-(2+x)](S-S_*),\\
 |S-S_*|,\ |z_*-T|&\le\delta+(T-u_1),\qquad
 T-u_1=Z-z_1+R+f_1 .
 \end{aligned}                                                        \tag{17}
$$
The bracket has modulus at most $(2+o(1))/m$. In fact $S,S_*=d+hx+O(g+1)$, $g=O(\sqrt m)$ and $d\ge m^2$. The single-head baseline plus its one deviation gives $dP_*=1+O(1/m^2)$ by direct expansion, since $x=O(1/m)$ and $z_*\le2$. Thus the bracket equals $(2h/d-1)x+o(1/m)$, proving the estimate.

For bounded $g$ bounded away from zero, (6) gives $z_*^2-Q\ge c\delta$ for some $c>0$ along the subsequence. To see this, $L$ and $z_*$ stay bounded below by positive constants, and the diagonal bound gives $f_1/z_*\le1-c'$ with $c'>0$. Use
$$
            \eta+u_1 f_1/z_*=\delta(1-f_1/z_*).
$$
Also $\alpha$ stays positive and bounded away from zero, so (3) controls $T-u_1$ by a constant times $\delta$. Equation (17) therefore excludes $\delta>0$ for a maximizer.

Finally suppose $g\to\infty$ along the subsequence. Then $\tau\to0$, $z_*\to2$, $Z\ge\sqrt C\to2$ in the sense of a lower limit, $a_*=(8+o(1))/g$ and $b_*\ge(2-o(1))/g$. Hence $\theta z_*\ge(4-o(1))/g$. Since $\limsup g^2/m<4$, (16) gives, with some $\epsilon>0$,
$$
 z_*^2-Q\ge \frac{\epsilon}{g}(Z-z_1)
         +\frac{16-o(1)}{g^2}R+2u_1f_1 .                              \tag{18}
$$
To control $\delta$ as well, the exact same two bounds used to derive (16) imply
$$
 z_*^2-Q\ge z_*\eta-z_1 w-p(Z-z_1)+2u_1f_1 .
$$
Here one must control the possibility of a large $\eta$ with $Z-z_1$ small. Since $w=Z-z_1-\eta$, this last bound is at least $z_*\eta-(z_1+p)(Z-z_1)+2u_1f_1$. Mix it with (18), giving it weight $\epsilon/(10g)$ after decreasing $\epsilon$ to at most one. As $z_1+p\le3$ eventually, a positive multiple of $(Z-z_1)/g$ remains, the $R$ coefficient is still $(16-o(1))/g^2$, and the $\eta$ term yields a positive multiple of $\eta/g$. The diagonal bound gives $\limsup f_1/z_*\le1/2$. The identity involving $\delta$ above thus yields, with some $c>0$,
$$
 z_*^2-Q\ge\frac{c}{g}(\delta+Z-z_1)+\frac{16-o(1)}{g^2}R .
$$
This strictly dominates the possible losses in (17) whenever $\delta>0$. Indeed $f_1\le\delta$, $1/m=o(1/g)$, and $(16-o(1))/g^2>(4+o(1))/m$ by (15). Thus $\delta=0$ and (3) removes every other deviation. In either case the maximizer belongs to the AS family of Section 2. The conclusion follows since any sequence of exceptions admits one of these subsequences.

For example $n=\lfloor m^2/8\rfloor$ is covered eventually while the center loses. The construction of Section 5 at $g=2+6/m$ still has $h/d\to1/2$ and (7), (11) give strictly positive gain. Thus equality of the two maxima and optimality of the center are distinct questions.

# References

1. A. T. Tran, [Purity maxima, absolute separability, and spectral volumes of absolutely PPT states](https://arxiv.org/abs/2611.01492), Theorems A and C and Proposition 4.3.
2. H. C. Jung, [The purity threshold for absolutely PPT spectra in local dimension four is 14](https://zenodo.org/records/24779903), Theorem 2.
3. Y. Chen, [Commons submission 7505](https://github.com/OpenRSI-Foundation/physics-commons/issues/7505), [Lemma B](https://github.com/Schuture/physics-commons-solutions/blob/09dc4a3da23c37727b8780ac10375a2c0ab44c3b/swarm/PC-011173/solution.md).
4. T. Correia, [Spectral Thresholds, Absolute Separability, Maximal Witness Negativity, and Volumes of Absolutely PPT States](https://zenodo.org/records/25362643), 17 December 2026, Theorems 1, 3 and 4 and Sections 2, 5 and 7.

