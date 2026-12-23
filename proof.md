# All observation times at high friction

## 1. Statement

Fix a nonconstant smooth periodic potential $V$, temperature $T>0$ and a finite bound $|f_{\rm phys}|/T\le M$ on the scaled applied force. There is a threshold $\epsilon_0(V/T,M)>0$ such that for $0<\epsilon=\sqrt{mT}/\gamma<\epsilon_0(V/T,M)$ the first-order Fischer–Chun–Seifert inequality holds strictly for **every** nonzero force in the interval, **every** positive observation time and **every** smooth spatial weight of nonzero mean. No smallness of the potential or bound on the derivatives of the weight is required. The proof gives existence of the threshold.

Use fast time $s=\gamma t/m$, final time $S=\gamma\tau/m$, velocity $v$ in units $\sqrt{T/m}$, potential $U=V/T$ and dimensionless force $f$ equal to the physical force divided by $T$. Then
$$
 dx=\epsilon v\,ds,\qquad dv=(-v+\epsilon F(x))\,ds+\sqrt2\,dW_s,
 \qquad F=f-U',\quad |f|\le M .
$$
Position has period $2\pi$. Use the stationary law. Write $\langle\cdot\rangle$ for the uniform spatial average and $\int$ for integration with respect to the product of uniform position and the standard Gaussian $\nu(dv)$. The stationary density in this reference measure is $r$, and $\int v r=\epsilon j$. By the stationary continuity equation the local first moment $\int v r(x,v)\nu(dv)$ also equals $\epsilon j$ at every position. Normalize $\langle w\rangle=1$. Then
$$
 Y=\epsilon\int_0^S w(x_s)v_s\,ds,\qquad
 \mathbb EY=\epsilon^2 S j,\qquad \sigma\tau=\epsilon^2 S f j .
$$
The desired bound becomes
$$
 \operatorname{Var}Y\ \ge\ \epsilon^2 K(S)/A,\qquad
 K(S)=2(S-1+e^{-S}),\quad A=f/j .
 \tag{1}
$$
We extend $A$ smoothly across zero. Throughout the proof $j/f$ is bounded above and below by positive constants there and on the whole interval for sufficiently small $\epsilon$.

We first describe the construction. The estimates on the stationary density, proved in [the stationary analysis](stationary.md), are used in Sections 3–4. In all bounds the constants are independent of $S,w,f$ and small $\epsilon$. For the constant potential the original non-strict bound follows by conditioning on the free velocity path and using the independent uniform initial position.

## 2. A random variable testing all weights

Let $a=\partial_v$, $a^*=v-\partial_v$, and $N=a^*a$. The forward generator on densities relative to our reference measure is
$$
 G=-N+\epsilon(-v\partial_x+F a^*).
$$
Suppose a time-dependent signed density $R_s$ of total mass zero and a function $J_s$ satisfy
$$
 \partial_s R_s=G R_s+\epsilon a^*J_s .
$$
Define
$$
 Z=\frac{R_0}{r}(x_0,v_0)+\frac{\epsilon}{\sqrt2}\int_0^S
       \frac{J_s}{r}(x_s,v_s)\,dW_s .
$$
For the smooth fields below all terms have finite second moments. Stationarity gives
$$
 \mathbb E Z=0,\qquad
 I:=\mathbb E Z^2=\int\frac{R_0^2}{r}
      +\frac{\epsilon^2}{2}\int_0^S ds\int \frac{J_s^2}{r}.
 \tag{2}
$$
For a smooth test $\varphi$ of polynomial growth with polynomially bounded derivatives, $\mathbb E[Z\varphi(x_s,v_s)]=\int R_s\varphi$. Indeed apply Itô's formula to the backward semigroup $P_{s-u}\varphi(x_u,v_u)$ up to $s$. Pairing the stochastic integral with that in $Z$ gives $\epsilon\int_0^sdu\int J_u a P_{s-u}\varphi$, exactly the integral of the derivative of $\int R_u P_{s-u}\varphi$. The initial term gives the missing initial value. Finite-time semigroup derivatives have polynomial growth by differentiation of the stochastic flow since all positive-order drift derivatives are bounded. The weighted estimates in the stationary analysis justify integration by parts. No change of path measure is required.

We seek a direction $g$ of zero spatial marginal with local first moment $\epsilon$, and functions $P,Q$ satisfying
$$
 \epsilon a^*P=-Gg,\qquad \epsilon a^*Q=g.
 \tag{3}
$$
Here $P$ without subscript is a function. With any smooth mean-zero spatial function $d$, put
$$
 b(s)=2-e^{-s}-e^{s-S},\qquad C_d=d'-Fd,\qquad
 R_s=b(s)g+d,\qquad J_s=b(s)P+b'(s)Q+C_d .
$$
Indeed $-Gd=\epsilon a^* C_d$. Since $d$ has zero velocity moment, we get $\mathbb E[ZY]=\epsilon^2\int_0^S b=\epsilon^2 K(S)$ for **all** weights simultaneously. Cauchy–Schwarz thus proves (1) once $I\le\epsilon^2 A K(S)$. The profile has the identities
$$
 b(0)=b(S)=1-e^{-S}=:b_0,\quad
 \int_0^S b b'=0,\quad
 b_0^2+\tfrac12\int_0^S (b^2+(b')^2)=K(S).
 \tag{4}
$$
The last identity also follows by integrating $b-b''=2$ against $b$.

## 3. Explicit direction and costs

Write $\rho(x)=\int r(x,v)\nu(dv)$, $u=1/\rho$, $m_1=ju$ and $H_2=v^2-1$. Use $\Pi$ for velocity reflection. Take
$$
 g=\frac{r-\Pi r}{2j}+\epsilon^2 m_1 H_2 .
 \tag{5}
$$
The quotient extends smoothly at $f=0$. The asserted marginal and moment follow immediately. Since $G\Pi r=-2N\Pi r$ by $Gr=0$ and reflection, (3) gives
$$
 \begin{split}
 P&=-\frac{\partial_v(\Pi r)}{\epsilon j}
       +2\epsilon m_1 v
       +\epsilon^2\left[2m_1'-(F m_1-m_1')H_2\right],\\
 Q&=(a^*)^{-1}(g/\epsilon).
 \end{split}
 \tag{6}
$$
The Gaussian creation operator has a unique square-integrable inverse on functions with zero Gaussian average. In particular $(a^*)^{-1}H_2=v$.

For a function $D$ write $[D]=\int D/r$. Let $\rho_0$ here denote the **overdamped** stationary density at the current force, characterized by $F\rho_0-\rho_0'=j_0$ constant and $\langle\rho_0\rangle=1$. Set
$$
 e=\rho_0^{-2}-\langle \rho_0^{-2}\rangle,\quad
 c_e=\langle e^2\rangle,\qquad
 c_u=\left\langle \rho_0^{-1}\left(\rho_0'/\rho_0\right)^2\right\rangle .
$$
Both $c_e$ and $c_u$ have strictly positive minima on $[-M,M]$. A constant $\rho_0$ would force $U$ constant. We establish the following estimates:
$$
 \begin{array}{ll}
 [g^2]/\epsilon^2=A-\epsilon^2 c_u+O(\epsilon^3),&
 [Q^2]=A-\epsilon^2 c_u+O(\epsilon^3),\\
 [P^2]=A+O(\epsilon^3 f^2),&
 [e^2]+[C_e^2]\le C,\\
 [g e]/\epsilon^2=-j(c_e+O(\epsilon)),&
 [P C_e]=-j(c_e+O(\epsilon)).
 \end{array}
 \tag{7}
$$

### Expansion in the small parameter

By the stationary analysis,
$$
 r=\rho+\epsilon j v+\epsilon^2 j W,\qquad
 W=\tfrac12 F H_2+O(\epsilon)
$$
where $W$ has zero zeroth and first Hermite coefficients. The errors in this subsection allow two force derivatives. The exact first moment equation, with $W_2=\tfrac12\int W H_2\,d\nu$, gives
$$
 F\rho-\rho'=j+2\epsilon^2 j W_2',\qquad
 A=\langle u\rangle-2\epsilon^2\langle u' W_2\rangle
   =\langle u\rangle+\epsilon^2 c_u+O(\epsilon^3).
 \tag{8}
$$
Here $\rho=\rho_0+O(\epsilon^2)$ and $j=j_0+O(\epsilon^2)$, so $F=m_1-u'/u+O(\epsilon^2)$, and $\langle u' m_1\rangle=0$ by periodicity.

For clarity the expansions needed in the quadratic forms are
$$
 \begin{aligned}
 1/r&=u\left[1-\epsilon m_1 v+
     \epsilon^2(m_1^2v^2-m_1 F H_2/2)\right]+O(\epsilon^3),\\
 g/\epsilon&=v+\epsilon m_1 H_2+\epsilon^2 D_g,\\
 Q&=1+\epsilon m_1 v+\epsilon^2 D_Q,\\
 P&=1+\epsilon(2m_1-F)v+\epsilon^2(2m_1'+D_P).
 \end{aligned}
 \tag{9}
$$
The $D$ terms are uniformly bounded in the weighted spaces of the stationary analysis. At every $x$, $D_g$ is orthogonal to $v$ and $D_Q,D_P$ have Gaussian mean zero. These cancellations follow from (5)–(6) because the odd part of $W$ starts at Hermite degree three, and velocity differentiation of the terms of $W$ of degree at least two cannot give a constant.

Using $\int H_2^2d\nu=2$, $\int v^2H_2d\nu=2$ and $\int v^4d\nu=3$, the coefficients of $\epsilon^2$ in $[g^2]/\epsilon^2$, $[Q^2]$, $[P^2]$ are respectively
$$
 \langle u(m_1^2-m_1 F)\rangle,\quad 0,\quad
 \left\langle u\left[(m_1-F)^2+4m_1'\right]\right\rangle
$$
above the common term $\langle u\rangle$, with $O(\epsilon^3)$ errors. These coefficients equal $O(\epsilon^2),0,c_u+O(\epsilon^2)$, respectively. This proves the first line of (7) and $[P^2]-A=O(\epsilon^3)$ with two derivatives. The boundedness of the spatial costs is immediate. The two mixed forms satisfy
$$
 [g e]/\epsilon^2=-\langle u m_1 e\rangle+O(\epsilon),\qquad
 [P C_e]=\langle u(e'-F e)\rangle+O(\epsilon).
$$
Both leading terms are $-j c_e+O(\epsilon^2)$ by (8) and spatial integration by parts. Both mixed forms vanish exactly at zero force. The first is odd in velocity there, and for the second the equilibrium identity is proved next. The mean value theorem then gives the last line of (7), using that $j/f$ is bounded below.

## 4. Two exact cancellations at equilibrium

In this section evaluate at $f=0$ and let a dot denote differentiation in force there. Write $r_*=e^{-U}/\langle e^{-U}\rangle$, $\mu=\dot j>0$ and let $L$ be the backward generator, the adjoint of $G$ in the reference measure. Stationary reversal gives $G(r_* \Pi h)=r_* \Pi Lh$ by direct differentiation. From $G\dot r=-\epsilon a^* r_*$ we obtain
$$
 \phi=-\Pi\dot r/r_*,\quad L\phi=-\epsilon v,\qquad
 P=\frac{r_* a\phi}{\epsilon\mu},\qquad
 g=\frac{\dot r+r_*\phi}{2\mu}.
 \tag{10}
$$
All identifications of $P,g$ here are at zero force. In particular
$$
 [P C_e]=\frac1{\epsilon\mu}\int a\phi\,C_e
 =-\frac1{\epsilon^2\mu}\int \phi\,G e
 =\frac1{\epsilon\mu}\int v e=0.
$$
Moreover $\int v\phi r_*=\epsilon\mu$. Using $L(\phi^2)=2\phi L\phi+2(a\phi)^2$ gives $\int (a\phi)^2 r_*=\epsilon^2\mu$. This proves $[P^2]=1/\mu=A$ exactly.

For the first derivative, differentiate (3) and test against $\phi$. Since $\int v\dot g=0$,
$$
 \int a\phi\,\dot P=-\int g\,a\phi .
$$
Testing the equation for $\dot r$ against $\phi^2$ gives
$$
 \int\dot r (a\phi)^2
    =\epsilon \int v\phi\dot r-\epsilon\int r_*\phi\,a\phi
    =-\epsilon\int r_*\phi\,a\phi,
$$
because $\phi\dot r$ is even in velocity. Thus
$$
 \left.\frac{d}{df}[P^2]\right|_{0}
 =-\frac{2}{\epsilon\mu}\int g\,a\phi
   -\frac{1}{\epsilon^2\mu^2}\int\dot r(a\phi)^2
 =-\frac1{\epsilon\mu^2}\int\dot r\,a\phi
 =-\frac{\ddot j}{2\mu^2}=\dot A .
$$
The penultimate step is $G\ddot r=-2\epsilon a^*\dot r$ tested against $\phi$. These integrations are legitimate by the weighted estimates in [the stationary analysis](stationary.md). Taylor's formula with the differentiated remainder of Section 3 now gives $[P^2]-A=O(\epsilon^3 f^2)$, completing (7).

## 5. The gain for every time scale

Take $d=\eta j e$ with $\eta\ge0$. Use (2), (4) and (7), noting that the cross terms containing $b'$ integrate to zero. There are constants $c,C>0$, independent of $S,w,f$, such that
$$
 \frac I{\epsilon^2}-A K(S)
 \le -c\epsilon^2 b_0^2
   +C\epsilon^3 f^2\int_0^S b^2
   -c\eta j^2 K(S)+C\eta^2 j^2(\epsilon^{-2}+S).
 \tag{11}
$$
Here the initial mixed term is nonpositive and can be dropped. Equation (4) gives $\int b^2\le2K(S)$. Choose $\eta=\delta K(S)/(\epsilon^{-2}+S)$ for a sufficiently small fixed $\delta>0$. The last two terms are then at most $-c' j^2 K(S)^2/(\epsilon^{-2}+S)$ with $c'>0$.

For $0<S\le1$ the initial gain dominates the error since $b_0^2$ is comparable to $K(S)$ and $|f|\le M$. For $S\ge1$ the spatial gain dominates it because $j^2\ge c'' f^2$ and $K(S)/(\epsilon^{-2}+S)\ge c'''\epsilon^2$ for $\epsilon\le1$. In both ranges we get $I<\epsilon^2 A K(S)$ for nonzero $f$ and sufficiently small positive $\epsilon$. This proves (1) simultaneously over every time and weight.

The argument also gives $I/(\epsilon^2 K(S))\le A-c_0 f^2$ in the limit superior as $S\to\infty$ for some $c_0>0$. By (2) and Cauchy–Schwarz the limit inferior of $\operatorname{Var}Y/(2\epsilon^2 S)$ therefore exceeds $j/f$ by at least $c_1 f^2$ for $f\ne0$, reducing constants if needed. This last assertion does not require an interchange of the small-mass and long-time limits.
