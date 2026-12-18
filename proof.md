# One axial tone of Schwarzschild ringdown

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Research note for review, 18 December 2026.

## 1. The spectroscopy question

At one black-hole mass, allow curvature operators of several degrees to act at once. Can we distinguish their independent Schwarzschild responses just from the inverse angular-momentum expansion of the axial fundamental mode? In particular, does one real coefficient per unknown suffice, taking the coefficients **in order from the start**?

We study formal barrier-top coefficients at first order in the interaction, not the stability of fitting them to noisy data. Our inputs are the order-reduced Schwarzschild equations of Peng and Feng [1]. The unknowns are the three types of response in [1,2], with their low-degree restrictions. They are not individual Wilson coefficients: the kernel in [1, Appendix A] is physically relevant and is quotiented out before our question begins.

Our results, for review:

- At curvature cutoff $D\ge5$ the conjectured minimum number $r_D$ of consecutive fundamental coefficients suffices **through $D=256$**. The computations are over a finite field with rational cross-checks. Below five there are actual failures of the dimension count with this starting point.
- For **every** finite cutoff there is injectivity using only axial data if enough fixed overtones are available. We give explicit linear bounds on the required expansion depth and number of overtones. The proof uses only two layers of classical action variations. Separating these layers from one overtone is the difficulty.
- A diagnostic motivating the question: phase neutrality of an algebraic Weyl interaction can coexist with an axial/polar split at the leading cubic-in-angular-momentum frequency correction. It is important to specify what is meant by a duality criterion.

Feng and Peng [2] recover the responses at **one homogeneous degree** from two parities at fixed overtone. Their argument separates the top two real-frequency scales at that degree. Summing different degrees before measurement removes that separation between degrees. We fix the ADM mass, so no dependence on different masses is available either.

Light-ring arguments and inverse spectral methods provide related but distinct information. See [3,4] for high-frequency polarization and duality, [5] for Schwarzschild expansions, [6,7] for semiclassical inverse and barrier-top theory, and [8,9] for reconstruction and nonuniqueness in other models. In particular a generic inverse theorem for a single, semiclassical-parameter-independent potential with many levels does not supply the finite determinant below.

## 2. Response space

Use the conventions of [1, II–V], with asymptotic time normalized, lengths in units of the ADM mass $M$, and curvature couplings made dimensionless using that same mass. Work on the perturbative vacuum branch about Schwarzschild. Include parity-even polynomials in the Weyl tensor with no independent curvature derivatives, to first order in one bookkeeping parameter $\epsilon$. The dimensionless areal radius is $y=r/M$, and
$$
 s=1/y,\qquad u=s^3,\qquad f=1-2s,\qquad
 Q=s^2 f,\qquad c=1/27,\qquad v=-6s Q .
$$
Use $\partial_y=-s^2\partial_s$, primes for $\partial_y$, and $\mathcal D=f\partial_y=-Q\partial_s$. All expansions are local at $s=1/3$.


Let $\mathcal W=E+iB$ be the complex electric/magnetic Weyl matrix of [1]. Write $\operatorname{tr}\mathcal W^2=X+iP$ and $\operatorname{tr}\mathcal W^3=Y+iH$ (renaming the imaginary cubic invariant to avoid $Q$). A vertical bar indicates evaluation at $(X,Y,P,H)=(6u^2,-6u^3,0,0)$. For an interaction $F$ the response functions are [1, (II.3)–(II.5), (III.5)]
$$
 \begin{aligned}
 F_0&=F|,\qquad \phi=\frac{\partial_u F_0}{96u},\qquad
 \tau=9u F_Y|,\\
 \mu&=\tau+72u^2 F_{PP}|-216u^3 F_{PH}|+162u^4 F_{HH}|.
 \end{aligned}
$$
For each degree $N=3,\ldots,D$ put $m=3(N-2)$ and take
$$
       (\phi,\mu,\tau)_N=s^m(p_N,b_N^{\rm mag},t_N).
$$
The coefficient triples are independent **between** degrees. Within a degree, use this ordered basis:

| Degree | Triples $(p_N,b_N^{\rm mag},t_N)$ |
|:--|:--|
| $3$ | $(1,-48,-48)$ |
| $4$ | $(4,0,0),(0,1,0)$ |
| $5,7$ | $(N,0,-144),(0,1,0)$ |
| $6$ or $N\ge8$ | $(N,0,0),(0,1,0),(0,0,1)$ |

Indeed the $Y$ term at degree three gives $(-3/16,9,9)$, while $XY$ and $X^2Y$ have $t_N/p_N=-144/N$ and the magnetic entry is independently adjustable. The remaining ranks and spanning monomials are in [1, Appendix A.1]. Thus $r_D$, the cumulative dimension, is $1,3,5,8$ for $D=3,4,5,6$, then $3D-11$.


### Phase neutrality is not enough

Here is a reason to use the radial responses rather than assume a universal relation between the parities. Consider
$$
 F_j=(X^2+P^2)^j,\qquad j\ge1\ \text{integer}.
$$
As an algebraic Weyl polynomial it is invariant under $\mathcal W\mapsto e^{i\theta}\mathcal W$. In the plane-wave geometry of [3] the background is of type N (or flat), with $X=P=0$, so for $j>1$ even its quadratic variation vanishes. Yet in the Schwarzschild response convention,
$$
 N=4j,\qquad p_N=N\cdot 36^j/96,\qquad t_N=0,\qquad
 b_N^{\rm mag}=144j\,36^{j-1}.
$$
By [2, (7)–(9)] the coefficients of the leading relative real-frequency changes after division by $\ell(\ell+1)$ are
$$
 E_-=\frac{t_N-b_N^{\rm mag}}{16\,3^{m+2}},
 \qquad E_+=-\frac{t_N+16m p_N}{16\,3^{m+2}}.
$$
Their ratio $E_+/E_-=2j-1$ is one in the special quartic case [3,4] but three already at degree eight (sixteen derivatives). The leading first-order absolute frequency shifts here are of order $\ell^3$. This only tests a criterion based on algebraic phase neutrality or the unmodified plane wave in isolation. We do not identify that criterion with dynamical duality of a deformed system or rule out a refined Penrose-limit prescription.

## 3. Precise radial problem

The following formulas fix the entire input, including coordinate effects. They transcribe [1, (III.11)–(III.12), (IV.6)–(IV.7), (IV.36), (IV.40), (IV.44), (V.2)–(V.5)] and [2, Supplemental Section A]. They may also be taken as definitions.

Define the metric profiles by summing the following per degree, where $\phi_N=p_Ns^m$:
$$
 \begin{aligned}
 B_1&=\sum_N\left[24(N-2)-
 \frac{8(N-2)}{N-1}(6N-7-1/N)s\right]s^3\phi_N,\\
 \delta&=-\sum_N\frac{4(N-2)(3N-5)}{N-1}s^3\phi_N,\\
 G&=B_1+f\delta,\qquad A_1=B_1+2f\delta .
 \end{aligned}
$$
The corrected tortoise derivative is
$\mathcal D_\epsilon=(f+\epsilon G)\partial_y$. All formulas are modulo $\epsilon^2$.
For the total profiles define
$$
 z=f/y-f'/2,\qquad a=-(2\tau/y-\tau')/8,\qquad
 k=2za+\tau z'/4,\qquad B=k-2\mathcal D a .
$$
Let $J=\ell(\ell+1)$ and $V_0=JQ+v$. Write the coefficient of $\epsilon$ in the axial potential as $\Delta V=J^2 W+J Z+Y_0$. It is the polynomial
$$
 \begin{aligned}
 \Delta V={}&(J-2)A_1/y^2+4fG/y^2-(fG)'/y+\mathcal U[\phi]\\
 &-\frac{fJ(J-2)}{8y^4}\mu+\frac{\tau}{8f}V_0^2
   +B V_0-a\mathcal D V_0-\tfrac12\mathcal D^2 k+\tfrac12\mathcal D^3 a ,
 \end{aligned}
$$
where
$$
 \begin{aligned}
 \mathcal U[\phi]={}&-\frac{8 f(y^2-10y+18)}{y^5}\phi'
  +\frac{8 f(y^2-8y+13)}{y^4}\phi''\\
 &-\frac{4 f^2(y-4)}{y^2}\phi'''+f^3\phi''''.
 \end{aligned}
$$
In particular
$$
 W=f s^4(\tau-\mu)/8,\qquad
 Z=s^2 A_1+\tau Qv/(4f)+BQ-a\mathcal D Q+fs^4\mu/4 .
$$
These conventions give the dimensionless spectral equation
$$
       (-\mathcal D_\epsilon^2+V_0+\epsilon\Delta V)\psi=(M\omega)^2\psi .
$$


### Local outgoing branch

Let $h=J^{-1/2}$ and formally set $h=-ig$, $\epsilon=\eta g^2$, $\eta^2=0$. This is only a convenient change of expansion variable, not a continuation claim about exact eigenvalues. Subtracting the normalized equation from $c$ yields
$$
 \begin{aligned}
 \mathcal H_\eta &=-g^2\mathcal D_{\eta g^2}^2+U+g^2v+
                  \eta(W-g^2Z+g^4Y_0),\\
 U&=c-Q=(s-1/3)^2(2s+1/3),\qquad
 \mathcal E=c-h^2(M\omega)^2 .
 \end{aligned}
$$
Use the local well levels of $\mathcal H_\eta$. At $\eta=0$ the $j$-th level is $(2j+1)c g+O(g^2)$, giving the outgoing sign of $\operatorname{Im}\omega$ for positive real $h$, time dependence $e^{-i\omega t}$ and positive real leading frequency. Here and below each $j$ is held fixed. These are precisely the formal oscillator expansions; we need no global continuation or convergence. For clarity, one prescription for computing them is:

1. Set $s=1/3+\sqrt g\,X_0$ and replace $\eta$ temporarily by $\lambda g$ with $\lambda^2=0$. Divide the operator by $g$.
2. At order zero take the $j$-th level of $-c^2\partial_{X_0}^2+X_0^2$ shifted by the scalar $\lambda W(1/3)$. At each higher power of $\sqrt g$, use ordinary nondegenerate perturbation in the Hermite basis with intermediate normalization. Only a polynomial times the same Gaussian occurs at each step. The gaps are nonzero integer multiples of $2c$. Reflection in $X_0$ implements $\sqrt g\mapsto-\sqrt g$, so only integer powers of $g$ occur in each level.
3. The coefficient of $\lambda$ of this divided level is the desired generating function
$$
     [\eta]\mathcal E_j(g,\eta)=\sum_{a\ge0} c_{j,a}g^a .
$$


The factor relating this response to the first-order frequency shift is $-2h^2g^2(M\omega)_{\rm GR}$, with nonzero coefficient at $g^3$. The first $r$ scalar data here and the first $r$ successive frequency-shift coefficients starting at $g^{-3}$ therefore differ by an invertible triangular transformation. Both frequency and damping information are used. At physical $h$ the phases alternate. The expansion is taken in the EFT derivative at zero coupling, never in arbitrarily large $\ell$ at fixed nonzero coupling.

\Needspace{8\baselineskip}

**Question.** Order the columns as in Section 2. Is the $r_D\times r_D$ matrix
$$
                  A_D:\quad \text{responses}\longmapsto
                   (c_{0,0},\ldots,c_{0,r_D-1})
$$
nonsingular for every $D\ge5$?

This is the minimum possible number of real scalar observations for an injective linear map. It is important to start at the same order for every column, even when a leading coefficient vanishes. For $D=3,4$ the corresponding ranks are $0,2$. The cubic leading profile vanishes. Through degree four only one leading profile is available, so the first two rows have combined rank at most one, and the cubic entry in the third row is $-760/59049$.


## 4. Injectivity with several overtones

**Theorem 1.** Put $M_* =3(D-2)$ and $L=M_*+7$. For any $D\ge3$, vanishing of
$$
       c_{j,a},\qquad 0\le j\le L,\quad 0\le a\le L+2
$$
implies vanishing of all response triples. In fact the argument works even on the enlarged space with all three amplitudes independent at every degree.

### 4.1. Extracting the classical action

Fix the ordinary tortoise coordinate $x$, $\partial_x=\mathcal D$. At fixed $s$ the corrected coordinate has expansion $x_\epsilon=x+\epsilon \xi$, where
$$
            \partial_s \xi=G/(s^2f^2),\qquad \xi(1/3)=0 .
$$
Indeed $\partial_s x_\epsilon=-1/[s^2(f+\epsilon G)]$. On using the corrected coordinate as independent variable, the kinetic term is unchanged and the perturbation is multiplication by
$$
       W +g^2 R_2+g^4 R_4,\qquad
       R_2=-Z+\xi\mathcal D Q,\qquad R_4=Y_0-\xi\mathcal D v .
$$
The sign follows from the inverse coordinate change at fixed $x_\epsilon$. The integration constant corresponds to translation. The local coordinate change preserves the oscillator series: order by order it is an invertible substitution on polynomials times the Gaussian in scaled variables, followed if needed by normalization. In what follows $x$ denotes the common coordinate after this identification.

We give details of the formal spectral fact we use. For a well
$$
      -g^2\partial_x^2+U(x)+\lambda R(x)+O(g^2)
$$
with analytic germs and a nondegenerate minimum at zero energy for $\lambda=0$, the coefficient of $g^a$ in level $j$ is polynomial in $j+1/2$ of degree at most $a$. Its top coefficient is $[I^a]B_{\rm cl}(I,\lambda)$, where $B_{\rm cl}$ is the classical energy in terms of the action divided by $2\pi$ (that is, $I=\oint p\,dx/(2\pi)$). This holds also after one derivative at $\lambda=0$. Here the $O(g^2)$ terms have expansions in nonnegative integer powers starting there and analytic coefficients.

To see this, translate to the perturbed minimum and linearly scale the quadratic part to a multiple of $I_0=(p^2+x^2)/2$ in local canonical coordinates. Use Weyl ordering, giving $x,p$ weight one and $g$ weight two. At each weight above two, commutation with the quadratic term divided by $ig$ is exactly the classical rotation generator, up to the frequency. In $x\pm ip$ variables one can divide every nonresonant monomial by its nonzero rotation eigenvalue. Conjugating to remove that part affects higher weights only beyond the cancellation at the current weight: commutators divided by $ig$ reduce the sum of weights by two. Thus at weight $2a$ the remaining symbol consists of $g^b I_0^{a-b}$ terms; there are no odd-weight resonant terms. Constants include the shifted minimum. Modulo explicit factors of $g$ the construction is classical canonical normalization, for which area preservation identifies energy as a function of $I$. This argument can be stopped at any finite weight; compare [6].

Quantization of $I_0^k$ is the $k$-th power of the oscillator action operator plus lower powers with positive powers of $g$, by the Weyl product. Its level value is $g^k$ times a monic polynomial of degree $k$ in $j+1/2$. Hence the top coefficient has the stated form. All finite steps are analytic in the perturbation parameter near zero; taking a derivative is legitimate. Equivalently, after rescaling a first-order parameter to $\lambda g$, translating the minimum acts by the identity plus higher orders in $\sqrt g$ and gives the same formal series as in Section 3. This avoids any inference from a varying overtone limit.


Interpolating the $L+1$ levels at each order through $L$ therefore shows that the variation of $B_{\rm cl}$ for $R=W$ vanishes modulo $I^{L+1}$. If we can prove $W=0$, the exact same argument applies to $R=R_2$ after dividing the response by $g^2$, using the two extra orders. The classical energy function is invertible with nonzero slope at $I=0$. Consequently, in either application, the corresponding action variation at fixed energy $e$ is $O(e^{L+1})$, by implicit differentiation. We still need to show that these variations contain enough information.

### 4.2. Motion of the two turning points

For the change $U\mapsto U+\lambda R$ write
$$
           F_R(s)=-R/\mathcal D U,\qquad
           w=(s-1/3)\sqrt{2s+1/3}.
$$
Here $w$ is a local analytic coordinate with $U=w^2$. This $F_R$ is the displacement at fixed energy of a regular inverse branch of $U$ in tortoise coordinates. It can have a simple pole at $w=0$. The classical action variation is
$$
    -\frac1{2\pi}\int_{x_-(e)}^{x_+(e)}
                 \frac{R(x)}{\sqrt{e-U(x)}}\,dx .
$$
This follows by differentiating $\pi^{-1}\int\sqrt{e-U}\,dx$ between simple turning points for $e>0$; the endpoint singularities in the derivative are integrable. Equivalently one may substitute the coordinate centered at the moving minimum first. In $w$ the integrand, up to a nonzero constant and orientation, becomes $wF_R(s(w))\,dw/\sqrt{e-w^2}$. Its even monomials $w^{2k}$ integrate to strictly positive multiples of $e^k$, and odd monomials vanish. Thus
$$
             F_R(s(w))-F_R(s(-w))=O(w^{2L+1}).                 \tag{1}
$$
This is a constraint on the difference of the two inverse branches. It would not recover a general perturbation.


**Rational branch test.** Suppose a rational function $H(s)$ with numerator and denominator of degrees at most $d,b$ respectively, $d\ge b$, agrees on these two branches up to $O(w^k)$ with $k>2(d+b)$. Then $H\in\mathbb C(Q)$.

In fact the two branches of equal $Q$ are parametrized near the crossing by
$$
        s_1=\frac{1+t}{2(1+t+t^2)},\qquad s_2=t s_1,\qquad t\simeq 1.
$$
The numerator after cross multiplication and clearing powers of the common quadratic denominator has degree at most $2(d+b)$. It vanishes to order at least $k$ at one, since $w(s_1)$ vanishes there and both polynomial denominators before division are regular there. Thus the equality holds identically. The same parametrization covers generic distinct pairs in a cubic fiber: use $t=s_2/s_1$ in $s_1+s_2=2(s_1^2+s_1s_2+s_2^2)$. Hence $H$ equals the average of its three values on a generic fiber, which is symmetric rational in the roots and so rational in $Q$.


### 4.3. The first layer

We have
$$
       F_W=W/\mathcal D Q=-\frac{s(\tau-\mu)}{16(1-3s)} .
$$
By (1) and the rational branch test with $d=M_*+1,b=1$, this function is rational in $Q$. If $\tau-\mu$ has a highest nonzero exponent $m$, then $m>0$ is a multiple of three. The Laurent expansion of $F_W$ at infinity, after removal of a nonzero constant, begins
$$
                s^m(1+1/(3s)+O(s^{-2})).
$$
Lower degrees cannot affect the first correction. A rational function of $Q$ growing as $s^m$ must instead start with a multiple of
$$
           Q^{m/3}=(-2)^{m/3}s^m(1-m/(6s)+O(s^{-2})).
$$
The discrepancy proves $\tau=\mu$, so $W$ vanishes identically. The use of infinity here and below is an algebraic comparison of rational functions, not an extension of the physical approximation to large curvature.

### 4.4. The second layer

Apply (1) to $R_2$. Its displacement and a convenient derivative are
$$
 F_{R_2}=\xi+\frac{Z}{Q Q_s},\qquad
 H=\frac{\partial_s F_{R_2}}{Q_s},\qquad Q_s=\partial_s Q .
$$
Although $\xi$ is a primitive, $H$ is rational. Differentiating (1) with respect to the common $Q=c-w^2$ gives branch agreement to $O(w^{2L-1})$.

For clarity, write $m=3(N-2)$, suppress $N$, and split one term $Z=s^m(p Z_p+t_N Z_t)$ under $\mu=\tau$. Section 3 gives
$$
 \begin{aligned}
 Z_p&=-\frac{8m s^5[(3m+15)s-2m-12]}{(m+3)(m+6)},\\
 Z_t&=-\frac{s^4(m+2)(2s-1)[(2m+8)s-m-3]}4 .
 \end{aligned}
$$
The corresponding $H=s^m(p H_p+t_N H_t)$ has
$$
 \begin{aligned}
 H_p&=\frac{6m[(6m^2+48m+78)s^2-(5m^2+42m+73)s+(m+3)(m+6)]}
 {(m+3)(m+6)(2s-1)(3s-1)^3},\\
 H_t&=\frac{(m+1)(m+2)[(6m+24)s^2-(5m+16)s+m+3]}{16s(3s-1)^3}.
 \end{aligned}
$$
These expressions follow by applying $\partial_s+m/s$ to $Z_p/(Q Q_s)$ and $Z_t/(Q Q_s)$, adding $s^{-m}\xi_s$ in the background column and dividing by $Q_s$. In particular the tortoise change matters.

Since $m\ge3$, the $s$ in the denominator of $H_t$ cancels in the full summand. We may take $d=M_*+2,b=4$. Now $2L-1=2M_*+13>2(d+b)$, so $H$ is rational in $Q$.

Let $m$ be the highest degree exponent with $(p,t_N)\ne(0,0)$. Write the expansion of $H$ at infinity as
$$
          H=s^{m-2}(a_0+a_1/s+a_2/s^2+O(s^{-3})).
$$
Only the highest input exponent contributes to these three coefficients. Since $m-2$ is not divisible by three, a rational function of $Q$ must have $a_0=0$. The next power $m-3$ **is** allowed, but then
$$
                    a_2+(m-3)a_1/6=0
$$
by the same expansion of the leading power $Q^{(m-3)/3}$ as before. If $a_1=0$ the next power is forbidden too. This argument includes $m=3$, where a constant cannot produce an $s^{-1}$ term.

The map from the row vector $(p,t_N)$ to $(a_0,a_2+(m-3)a_1/6)$ is right multiplication by
$$
 \begin{pmatrix}
 \dfrac{2m(m^2+8m+13)}{3(m+3)(m+6)}&
 \dfrac{m(2m^3+15m^2+19m-9)}{27(m+3)(m+6)}\\[6pt]
 \dfrac{(m+1)(m+2)(m+4)}{72}&
 \dfrac{(m-1)(m+1)(m+2)(m+6)}{2592}
 \end{pmatrix}.
$$
Its determinant is
$$
         -\frac{m(m+1)(m+2)^2(m^3+9m^2+19m+1)}
                  {1296(m+3)(m+6)}\ne0 .
$$
This contradicts the choice of $m$. It follows that $\phi=\tau=\mu=0$, proving Theorem 1. $\square$


The step that costs overtones is interpolation in Section 4.1. A single sample at $j=0$ cannot in general separate the highest power of $j+1/2$ from lower powers at the same order. The following approach retains that mixing.

## 5. Fundamental response without eigenfunction fitting

Use $x$ as in Section 4.1 and put $t=s-1/3$. For the unperturbed ground state let $S=-g\mathcal D\log\psi$. Its formal Riccati equation and stable root are
$$
 S^2-g\mathcal D S=U+g^2v-\mathcal E_0,\qquad
 S_0=-t\sqrt{1+2t}.
$$
Here $S_0$ is the constant term of $S$ in $g$, whereas $\mathcal E_0$ denotes the ground energy. The sign ensures $\mathcal D S_0(0)=c$ in the $t$ coordinate. Writing $S=\sum S_i g^i$, the recursion for $i\ge1$ is
$$
 T_i=\mathcal D S_{i-1}+\mathbf1_{i=2}v-\sum_{a=1}^{i-1}S_aS_{i-a},
 \qquad [g^i]\mathcal E_0=T_i(0),\qquad
 S_i=(T_i-T_i(0))/(2S_0) .
$$
Subtracting the constant removes the simple zero in the denominator. The regular logarithmic derivative gives the same branch as the Gaussian prescription: integrating it locally and scaling $t=\sqrt g\,X_0$ gives the decaying Gaussian times a formal series of polynomials with nonzero leading constant. In fact the exponent from $S_0$ starts at $-X_0^2/(2c)$ and the remaining positive orders can be exponentiated term by term. Normalizing the value at the origin to one works for this ground branch.

Let $\mathcal L=\sum g^n\mathcal L_n$ be normalized ground expectation in $dx$, understood term by term by Gaussian integration. Then
$$
       \mathcal L[1]=1,\qquad \mathcal L[2S A-g\mathcal D A]=0 .
$$
This is integration by parts. The perturbation of the eigenvalue is $\mathcal L[W+g^2R_2+g^4R_4]$ by differentiating the eigenvalue equation and using formal self-adjointness. This also follows by applying $\mathcal L$ to the linearized Riccati equation. No integration over an actual divergent outgoing wave is involved.


The expectation relation determines $\mathcal L$ uniquely. We have $\mathcal L_0(F)=F(0)$. For $n>0$ use $A=(F-F(0))/(2S_0)$, giving
$$
 \mathcal L_n(F)=\mathcal L_{n-1}(\mathcal D A)
                     -2\sum_{j=1}^n\mathcal L_{n-j}(S_j A).
$$
Consequently only the jet through degree $2n$ is needed. For speed compute the transpose once, independent of the response column. Represent $\mathcal L_n(F)$ as $[t^{2n}]C_n F$, with $C_0=1$, and $\deg C_n<2n$ for $n>0$. Formal integration by parts on the Laurent residue gives, modulo $t^{2n}$,
$$
 C_n=
 \frac{t\,\partial_t(Q C_{n-1})-(2n-1)Q C_{n-1}
          -2\sum_{j=1}^n t^{2j-1}S_j C_{n-j}}{2 S_0/t}.
$$
Indeed $\mathcal D=-Q\partial_t$, so its residue adjoint is $\partial_t(Q\,\cdot)$. Dividing by $2S_0$ introduces one more pole; dropping the coefficient at $t^{2n}$ enforces $\mathcal L_n(1)=0$. Through order $K$ it is enough to start the square-root expansion with $2K+8$ terms, as the Riccati recursion loses at most two per step and $S_j$ is used through degree at most $2(K-j)$.


## 6. Independent ways of checking the matrix

### Moments and energy differentiation

One can stay at fixed areal radius. Put $L_1=G/f$. Varying the kinetic term gives
$-g^4(2L_1\mathcal D^2+(\mathcal D L_1)\mathcal D)$. Although the perturbed operator need not be symmetric in the original measure, unperturbed left and right ground vectors agree. Applying the unperturbed equation to the first term and integrating the second by parts gives the alternative response
$$
 \begin{aligned}
 [\eta]\mathcal E_0={}&\mathcal L[W]
 +g^2\mathcal L[-Z-2L_1 U]+2g^2\mathcal E_0\mathcal L[L_1]\\
 &+g^4\mathcal L[Y_0-2L_1 v+\tfrac12\mathcal D^2 L_1] .
 \end{aligned}
$$
On the right the energy and expectation are unperturbed. In particular $\xi$ and the inverse coordinate shift need not be used.

A recurrence using neither $S$ nor the adjoint polynomials is as follows. Define
$$
    \mathcal M(F)=\mathcal L(QF)/J_0,\qquad J_0=\mathcal L(Q)=1/\mathcal M(1/Q).
$$
Write $M_k=\mathcal M(t^k)$, $M_0=1$. The scaled Gaussian prescription implies $[g^n]M_k=0$ for $k>2n$. For $A=t^k$, take the expectation of the commutator of the unperturbed operator with $A\mathcal D+(\mathcal D A)/2$. Eliminating $\mathcal D^2\psi$ and integrating by parts yields
$$
 0=\mathcal M\left(2A_s(U+g^2v-\mathcal E_0)
             +A(U+g^2v)_s-\tfrac12 g^2\partial_s(\mathcal D^2 A)\right).
$$
In more detail, before conversion to $s$ the expression inside $\mathcal L$ is
$2(\mathcal D A)(\mathcal E_0-U-g^2v)-A\mathcal D(U+g^2v)+(g^2/2)\mathcal D^3 A$.
Energy differentiation also gives
$$
    (g\partial_g-2)\mathcal E_0=2J_0-2c,
$$
since the kinetic term and $g^2v$ are homogeneous of order two and $U=c-Q$.

At order $n\ge1$, provisionally set $e_n=[g^n]\mathcal E_0$ to zero. Use $k=2n-1$ down to zero. The only current-order moments in the commutator are those from $U=t^2+2t^3$, with coefficients $2(k+1)$ for $M_{k+1}$ and $4k+6$ for $M_{k+2}$. This is triangular. Restoring $e_n$ changes the current-order $M_2,M_1$ by $e_n/2,-3e_n/2$, respectively, and no other moments. Because $1/Q=1/c+t^2/c^2+O(t^3)$, the current-order $J_0$ changes by $-e_n/2$. Thus if $\widehat J_n$ is its provisional coefficient,
$$
           (n-1)e_n=2\widehat J_n \quad (n>1),\qquad e_1=c.
$$
This determines the independent moment scheme completely.


### Direct oscillator calculation

The third method implements the scaled operator of Section 3 with rational arithmetic. Conjugate by $\exp[-X_0^2/(2c)]$. For the correction polynomial $P$ at any positive order the equation is
$$
          -c^2 P''+2c X_0 P'+\text{known polynomial}
                 =\text{scalar correction},
$$
with derivatives in $X_0$. Descending powers and $P(0)=0$ determine both sides. Here we normalize by the central value, which gives the same eigenvalue as intermediate normalization. For the kinetic terms use the identity
$$
        (q\partial_s)^2=q^2\partial_s^2+\tfrac12\partial_s(q^2)\partial_s,
              \qquad q=Q+\epsilon s^2G ,
$$
where $\partial_s(q^2)$ denotes the differentiated coefficient. After scaling and dividing, the first-order change of $q^2$ is $\lambda g^3\,2Qs^2G$. This checks the metric correction independently of a fixed tortoise coordinate.

For the radial inputs to the last two methods, one may integrate rather than substitute the homogeneous solutions. The equations [1, (III.9)–(III.10)] become
$$
 \partial_s\delta=-4\phi'',\qquad
 \partial_s(B_1/s)=\frac{U_b}{2s^4}+
                \frac8s\bigl(f\phi''+(f'/2-fs)\phi'\bigr),
 \quad U_b=\sum_N \frac{48(N-2)}N s^6\phi_N .
$$
The primitives vanish at $s=0$ by mass and time normalization; primes are still $y$ derivatives. After this integration we evaluate the potential polynomial at $J=0,1,-1$ to get its three coefficients. These are interpolation points, not physical angular modes.

## 7. Finite theorem and certificate

**Theorem 2 (computer assisted).** In the above model $A_D$ is nonsingular for $5\le D\le256$.

The following describes the finite computation sufficiently to reproduce it without a resonance solver. Use the basis in Section 2 and the order in its table, increasing $N$. Form the first $757$ fundamental coefficients for each of the $757$ basis columns through degree 256 by Section 5, reducing all arithmetic modulo the prime $1\,000\,003$. Matrices for smaller cutoffs are northwest submatrices. For each $D=5,\ldots,256$ take the leading determinant of size $r_D$. There are no zero residues.


Here are selected residues; the full list is in the companion file `minors.csv`.

| $D$ | $r_D$ | Determinant modulo $1\,000\,003$ |
|--:|--:|--:|
| 5 | 5 | 117070 |
| 6 | 8 | 574672 |
| 7 | 10 | 697204 |
| 8 | 13 | 109814 |
| 256 | 757 | 815859 |

The prime is checked by trial division. The denominators in the Section 5 route come from small constants, $N,N-1$, the square-root Taylor recursion, the units $2S_0/t$ and $Q f$ at the origin, and termwise integration of the coordinate shift. No denominator vanishes modulo this prime: the integer indices divided by are at most $2\cdot757+16$ and the relevant unit constants are $-2$ and $1/81$. Thus every nonzero residue proves a nonzero rational determinant. The dimension is the number of independent inputs, so full rank suffices. $\square$

To accelerate the list calculation split a matrix into an initial square block and its complement at a requested dimension. Recurse on that block first. For an invertible initial block $A$, the remaining prefix determinants are $\det A$ times the corresponding leading determinants of the Schur complement $D'-CA^{-1}B$ in standard block notation. This is just block elimination on each prefix; no pivot is allowed to exchange a prefix with its complement. Ten cutoffs were also checked by direct determinant and rank.


### Checks and limits

The moment computation in Section 6 agreed in all $573\,049$ entries modulo the same prime. Its array dot products use signed 64-bit arithmetic only after bounding them by $(2K+10)p^2<2^{62}$ for $K=756$, $p=1\,000\,003$ and reducing all inputs to nonnegative residues; other steps use modular polynomial arithmetic or arbitrary precision. This is a cross-check, not a second physical derivation of the radial inputs. Direct rational oscillator recursion through cutoff 16 gave all 1,369 entries in agreement after reduction, including the small-cutoff rank failures checked over the rationals. Omitting the kinetic change is detectable already at $g^3$ on all 14 background columns tested.

The unperturbed coefficients through $g^7$ agree with the gravitational row of Table 1 of [5], converting $\ell+1/2=(i/g)\sqrt{1-g^2/4}$. In the common null direction of the two leading parity shifts in [2], $\mu=\tau=-16m\phi$ at one degree, the value of $Z/Q$ at the peak agrees with their Supplemental (A.4). Section 4.4 was checked by symbolic differentiation and separately by polynomial division at eleven degrees, including $m=3$. The examples and computational steps are documented in the companion guide.

The leading-minor identity reduces the question at the next cutoff to a small Schur complement, but its entries still involve the entire preceding inverse and higher coefficients. The classical action argument does not control that inverse. In particular there is no assertion of uniformly well-conditioned extraction, and the finite computation neither establishes nor rules out a later singularity. A zero residue alone would not prove a rational zero. An exact nonzero kernel vector at any allowed cutoff would refute the proposed bound on the required data, though it need not be invisible to higher orders.

## 8. Sources

1. J. Peng and X.-H. Feng, [Universal Master Equations for Schwarzschild Perturbations in Higher-Curvature EFTs](https://arxiv.org/pdf/2612.05362v1), 3 December 2026. Response map, master equations, scope of boundary equivalence, and Appendix A.
2. X.-H. Feng and J. Peng, [What Schwarzschild Ringdown Can and Cannot Reveal about Gravity](https://arxiv.org/pdf/2611.40829v1), 30 November 2026. Especially (5)–(11), the degree-six example and Supplemental Section A.
3. I. Bah, E. Berti, V. De Luca, B. Ganchev and D. Pereñiguez, [Gravitational electric-magnetic duality at the light ring and quasinormal mode isospectrality in effective field theories](https://arxiv.org/pdf/2605.03018v1), (19)–(24) and discussion.
4. P. A. Cano and M. David, [Isospectrality in Effective Field Theory Extensions of General Relativity](https://arxiv.org/pdf/2407.12080v2), especially the quartic example and discussion.
5. S. R. Dolan and A. C. Ottewill, [On an Expansion Method for Black Hole Quasinormal Modes and Regge Poles](https://arxiv.org/pdf/0908.0329v2), Section 3 and Table 1.
6. Y. Colin de Verdière and V. Guillemin, [A semi-classical inverse problem I: Taylor expansions](https://arxiv.org/pdf/0802.1605v1). See the discussion of classical versus quantum normal forms.
7. J.-F. Bony, S. Fujiié, T. Ramond and M. Zerzeri, [Barrier-top resonances for non globally analytic potentials](https://arxiv.org/pdf/1610.06384v1). Context for resonance asymptotics, not a claim here about exact EFT poles.
8. S. H. Völkel, N. Franchini, E. Barausse and E. Berti, [Constraining modifications of black hole perturbation potentials near the light ring with quasinormal modes](https://arxiv.org/pdf/2209.10564v2).
9. N. J. L. S. Lobos and E. T. Rodulfo, [Photon sphere jet equivalence and the non-uniqueness of black-hole thermodynamics](https://arxiv.org/pdf/2607.20573v2). Formal scalar data and global nonuniqueness in a broader metric setting.

The question, mixed-degree analysis and finite checks are submitted for review. Our results take the cited order-reduced equations as inputs. We do not derive the full metric field equations or identify every physically inequivalent action from the spectra.
