# Stationary estimates with two force derivatives

We prove the stationary facts used in [the main proof](proof.md) for all sufficiently small positive $\epsilon$ and real $f\in[-M,M]$. All integrals without a subscript use uniform spatial average and standard Gaussian velocity. A prime on a function of $x$ denotes a spatial derivative. Write $K=-v\partial_x+F a^*$ in this file, so $G=-N+\epsilon K$.

## 1. Hermite reduction

Use the probabilists' Hermite polynomials $H_n$ with $H_0=1$, $H_1=v$, $H_2=v^2-1$. They have squared norms $n!$, $aH_n=nH_{n-1}$, $a^*H_n=H_{n+1}$ and $N H_n=n H_n$. Denote by $E$ the orthogonal projection onto degrees at least two, acting at each $x$. We construct
$$
 r=\rho(x)+\epsilon j v+\epsilon^2 j W(x,v),\qquad EW=W,\qquad
 (N-\epsilon E K)W=F H_2 .
 \tag{12}
$$
This last equation is precisely the high-degree projection of $G r=0$ after removing the factor $\epsilon^2 j$.

On the high-degree subspace the inverse in (12) is bounded uniformly on $L^2$. To see this multiply on both sides of the operator by $N^{-1/2}$ and set
$$
 B=N^{-1/2} E v E N^{-1/2},\qquad
 C=N^{-1/2} E a^* E N^{-1/2}.
$$
By the Hermite recurrences both are bounded, and $B$ is self-adjoint. The reduced equation uses $I+\epsilon B\partial_x-\epsilon F C$. The inverse of $I+\epsilon B\partial_x$ is a contraction by spatial Fourier series, also on each spatial Sobolev space. Now invert the remaining bounded perturbation by a Neumann series. This works on any fixed finite list of Sobolev spaces with a common smallness threshold and with bounded derivatives in $f$ through any fixed order, since $F=f-U'$ is smooth. We can use spatial orders through eight and force orders through four throughout. Higher spatial regularity for each fixed $\epsilon$ also follows by differentiating via difference quotients, since the highest derivative has the same left-hand side and differentiating $F$ gives lower-order terms. Applying $N^{-1/2}$ on the output gives control of $N^{1/2}W$, hence of $aW$ and $vW$.

In particular, writing $W_0=F H_2/2$, the equation for $W-W_0$ has right-hand side $\epsilon E K W_0$. This gives
$$
 W=W_0+O(\epsilon)
 \tag{13}
$$
in the indicated norms. From the first two Hermite coefficients the remaining equations for stationarity are
$$
 F\rho-\rho'=j(1+2\epsilon^2 W_2'),\qquad
 \langle\rho\rangle=1,\qquad W_2(x)=\tfrac12\int H_2 W\,d\nu .
 \tag{14}
$$
The zeroth coefficient is already zero because $j$ is constant.

For $\epsilon=0$ the map $(\rho,j)\mapsto(F\rho-\rho'-j,\langle\rho\rangle)$ is invertible from periodic $H^{k+1}\times\mathbb R$ to $H^k\times\mathbb R$. Indeed solve the scalar equation by an integrating factor and impose periodicity and mean as two scalar equations. For the homogeneous system integration over a forward period gives
$$
 (1-e^{-2\pi f})\rho(x)=j\,I_f(x),\qquad
 I_f(x)=\int_0^{2\pi}\exp\left(-\int_x^{x+s} F(y)dy\right)ds.
$$
For $f\ne0$ the zero mean forces $j=0$ and $\rho=0$. At zero force this identity forces $j=0$, and the remaining solution is proportional to $e^{-U}$ so again zero. The same calculation for mean one gives $\rho_0=I_f/\langle I_f\rangle$ and $j_0=(1-e^{-2\pi f})/\langle I_f\rangle$ with their continuous values at zero. Invertibility is uniform with derivatives by compactness, since the two-by-two system varies smoothly. Equation (14) is a bounded $O(\epsilon^2)$ perturbation, so
$$
 \rho=\rho_0+O(\epsilon^2),\qquad j=j_0+O(\epsilon^2)
$$
with the same force derivatives and at least four spatial derivatives in uniform norm. At $f=0$ the solution is exactly $j=0$, $\rho=r_*=e^{-U}/\langle e^{-U}\rangle$. Hence $j/f=j_0/f+O(\epsilon^2)$ with two derivatives by division using the integral of the first derivative. This quantity and $\rho$ are uniformly bounded above and below by positive constants.

The density in (12) is an integrable signed solution with total mass one. It is smooth locally by the equation in $v$, which expresses its second velocity derivative through lower derivatives and one spatial derivative. Iteration is allowed by the spatial regularity just proved. Invariance follows by testing the equation against the backward semigroup of smooth compactly supported functions. On a finite time interval the needed derivatives have polynomial growth by differentiation of the flow with bounded drift derivatives. Cutoffs at large velocities are therefore harmless by Gaussian $L^2$ control. At each positive time every transition law is equivalent to uniform position times Gaussian velocity. Indeed the free integrated Ornstein–Uhlenbeck law has a nondegenerate Gaussian endpoint before winding, and the added velocity drift is bounded, so Girsanov applies in both directions. A genuinely signed invariant measure of finite mass variation is impossible. Its positive and negative parts after evolution would overlap, strictly decreasing total variation. This proves positivity and uniqueness (apply the same argument to the difference of two probability laws). Thus (12) describes the stationary law in the problem.

## 2. Tail bounds and inversion of the density

We detail the analytic controls because (7) divides by $r$ on the unbounded velocity axis. All bounds below can be taken uniformly in $x$ with at least two force derivatives of the estimated fields where indicated.

First, there are constants $c_*,B_*>0$ such that
$$
 r(x,v)\ge c_*e^{-B_*\epsilon |v|}.
 \tag{15}
$$
On $|v|\le1$ this follows from (12), (13), the bound on $aW$ and one-dimensional Sobolev embedding in $v$ and $x$. For $|v|>1$ take $B_*>\|F\|_\infty+1$ uniformly. Then $G e^{-B_*\epsilon |v|}>0$ and $G e^{B_*\epsilon |v|}<0$ for small $\epsilon$, since the terms linear in $\epsilon |v|$ dominate the terms of order $\epsilon^2$. The quotient $(r-c_*e^{-B_*\epsilon |v|})/e^{B_*\epsilon |v|}$ cannot have a negative interior minimum. At such a minimum the first derivatives vanish, the second velocity derivative is nonnegative, and the product rule and sign on the growing exponential would give $G(r-c_*e^{-B_*\epsilon |v|})>0$. The quotient is nonnegative at $|v|=1$ and has limit inferior at least zero at infinity by nonnegativity of $r$. This proves (15).

Next, (13) also holds for $W-W_0$ and its first velocity derivative in $L^2(dx\,e^{-d v^2/2}dv)$ for any **fixed** $0<d<1$, with the threshold allowed to depend on $d$. We can use, for example, $d=1/200$. Here and below a fixed number of spatial and force derivatives are permitted. For the proof set $h=W-W_0$. Its full equation $(N-\epsilon K)h=g_1$ has source equal to $\epsilon E K W_0-\epsilon (I-E)K h$, a low-degree polynomial in $v$ of norm $O(\epsilon)$ in every such space. This uses the already obtained unweighted Sobolev estimates on $h$ and the Hermite recurrences for the projection. For differentiated equations the commutator terms are sums of $\epsilon$ times bounded multiples of $a^*$ applied to lower derivatives of $h$. Induct in total derivative order. It suffices to take spatial and force orders through three each, using one more spatial derivative for the low-degree projection.

Here is the weighted energy estimate justifying this induction. For $R\ge1$ put
$$
 q_R(v)=\exp\left(-v^2/2+\frac{1-d}{2}R^2(1-e^{-v^2/R^2})\right),
 \qquad h_R(v)=e^{-v^2/R^2}.
$$
Denote integration with weight $q_R$ and uniform position by $\int_R$. At fixed $R$ this is equivalent to the original Gaussian weight. Since $q_R'/q_R=-v(1-(1-d)h_R)$, integration by parts gives
$$
 \int_R h Nh
 \ge \int_R |a h|^2-\frac{1-d}{2}\int_R h^2
       +\frac{d(1-d)}2\int_R h_R v^2 h^2 .
$$
Indeed the mixed term is $(1-d)\int_R v h_R h\,a h$ and $v h_R'\le0$. Also
$$
 \int_R v^2 h^2\le C_d\int_R(h^2+|a h|^2)
$$
by integrating the derivative of $v q_R h^2$. The spatial transport is skew in this weight, and the remaining force term in the energy is at most $C_d\epsilon\int_R(h^2+|a h|^2)$. These calculations can first use velocity cutoffs, since the unweighted $a h,vh$ have finite norms and the equation supplies the weak second derivative. The source pairs at a cost bounded by $\int_R h^2+C\epsilon^2$. To absorb the lower-order $h^2$ terms, for any large fixed $L$ split the integral at $|v|=L$ and use the preceding $v^2$ estimate outside. This gives
$$
 \int_R h^2\le C_L\epsilon^2+\frac{C_d}{L^2}\int_R(h^2+|a h|^2),
$$
using the unweighted bound on the compact part. Choosing $L$ large and then $\epsilon$ small bounds all three norms of $h,a h,vh$ by $C\epsilon$ independently of $R$. Take $R\to\infty$ by Fatou. The same reasoning applies to each differentiated equation as stated. This proves the claimed weighted estimate.

These estimates give products and expansions in ordinary Gaussian $L^p$ for all $p\le 16$ used here. For detail, spatial embedding gives uniform-in-$x$ weighted norms. Multiplying $h$ by $e^{-d v^2/4}$ gives a bounded $H^1$ norm of order $\epsilon$ in velocity, hence the pointwise bound $C\epsilon e^{d v^2/4}$. For $a h$ apply the same argument with weight parameter $2d$ since the equation gives $a^2h$ in that weaker weight, using one additional spatial derivative and absorbing polynomial factors in the change of weight. This also applies with up to two force derivatives. Similarly for $(a^*)^{-1}$ on mean-zero inputs $k$ one may integrate explicitly:
$$
 (a^*)^{-1}k(v)=e^{v^2/2}\int_v^\infty k(y)e^{-y^2/2}\,dy .
$$
For negative velocities integrate from the other tail with the opposite sign. Thus the same exponential growth bound holds for this inverse, and the null solution proportional to $e^{v^2/2}$ is excluded. In particular these estimates apply to the $D$ terms in (9). For the first term of $P$ in (6) use $\partial_v(\Pi r)/j=\partial_v\Pi(\epsilon v+\epsilon^2 W)$, with no division by a vanishing quantity.

Finally, expand $1/r$ around $1/\rho$ by exact division through degree two in $r-\rho$, with remainder $-(r-\rho)^3/(\rho^3 r)$. By (15) the reciprocal has at most exponential growth linear in $|v|$. The preceding bounds on $r-\rho$ and its force derivatives, including their factors $O(\epsilon)$, show that the expansion in (9) holds with an $O(\epsilon^3)$ remainder also after up to two force derivatives in Gaussian $L^{16}$. For instance the twice differentiated remainder contains at most five growing factors besides powers of $1/r$ and bounded functions, so the chosen $d$ suffices. Indeed the sixteenth power grows at most as $C\exp(40d v^2+C|v|)$ after removing the $O(\epsilon^3)$ prefactor, and $40d=1/5<1/2$. Products used in the proof are integrable by Hölder. The same estimates justify the integrations against $\phi$ and $\phi^2$ at equilibrium by cutoff and passage to the limit.
