# Long transverse waves and small axial pulses

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Physics Commons PC-90357, 19 December 2026.

## 1. Results

Consider the [square lattice of #3302][issue] in physical time $t$. Put
$$
 s=\sinh\kappa,\qquad C=\cosh\kappa,\qquad T=\kappa/s,\qquad
 \xi_n=\kappa n-st,\qquad H(x)=\operatorname{sech}^2x,
 \qquad V_n=1+s^2H(\xi_n).
$$
Let $(Lw)_n=w_{n+1}$, $\Delta=L+L^{-1}-2$. For $\ell=4\sin^2(q/2)$ the equation is
$$
             \ddot w=(\Delta-\ell)(Vw).                               \tag{1}
$$
Here and below multiplication precedes **both** differences. Write $M_{\kappa,\ell}$ for evolution for time $T$ followed by $L$. Growth means an eigenvalue of modulus greater than one on ordinary square-summable displacement and velocity pairs. The change from the scaled time of [1] is a similarity at fixed $\kappa$. We may start at $t=0$: covariance $V_n(t+T)=V_{n-1}(t)$ makes the relative maps at different starting times conjugate by evolution between the starting times.

**Theorem.**

1. There exists $\kappa_0>0$ such that there is **no growth** for $0<\kappa\le\kappa_0$ and **every** $0<\ell\le4$.
2. For every finite $B>0$ there is an $\ell_B>0$ with no growth on $0<\kappa\le B$, $0<\ell<\ell_B$. On compact subintervals of $0<\kappa<\infty$, the only two multipliers near the unit circle in the auxiliary weighted space of §2 satisfy
   $$
      \mu_\pm=1\pm i\sqrt{\frac{\kappa\coth\kappa-1}{3}}\sqrt\ell+O(\ell),
       \qquad
      |\mu_\pm|=1-\frac{\coth\kappa}{3}\ell+O(\ell^2).                  \tag{2}
   $$
   These need not be eigenvalues in the unweighted space.
3. There exists $\ell_0>0$ such that for **every** $0<\ell<\ell_0$ the proposed diagram holds over **all** $\kappa>0$. Growth occurs exactly for $\kappa>K_-(\ell)$, where $K_-$ is real analytic, strictly decreasing and
   $$
             K_-(\ell)=12/\ell+13/3+O(\ell).
   $$
   At the other end there is an increasing large-amplitude threshold
   $$
             K_+(\ell)=15/(4-\ell)+2/5+O(4-\ell).
   $$
   For $\ell<4$ sufficiently close to four, the latter criterion is asserted only for $\kappa$ above a fixed large constant.

The constants delimiting the proved regimes are not numerical certificates of onset. What remains is the bounded, intermediate-amplitude region away from $\ell=0$, including the alternating mode there and the single-minimum assertion. The estimates do not rule out extra windows in that region. This is a partial result.

[issue]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3302
[prior]: https://github.com/DelicateNorman/transverse-pulse-band/blob/a7d2f570ceaf70bd19b8143561b2ba00ce1df5ed/proof.md


The reference two-dimensional Toda problem [2] has a constant transverse term after Fourier transformation. The bond problem of [3] also differs from (1). We use the ideas of a transformation to the zero solution at $\ell=0$ and a KP-II limit, but verify the spectral steps below for (1). In particular, simply substituting $\sqrt\ell$ for the transverse frequency of [2] would miss part of (2).

## 2. A weighted exterior test

Take the Hilbert space $\mathcal X_\kappa$ of pairs with norm obtained by multiplying each site by $e^{\kappa n}$ and taking the ordinary $\ell^2$ norm. Denote the relative map for $V=1$ by $M^0$. On this weighted space the free symbol for the squared time exponent is
$$
        2\cosh(-\kappa+i\theta)-2-\ell .
$$
The absolute real part of its square root is at most $2\sinh(\kappa/2)$: at $\ell=0$ use $2\sinh((-\kappa+i\theta)/2)$, and subtraction of a nonnegative real cannot increase the bound. Consequently the norm of the $j$-th power of $M^0$ is bounded by
$$
 C_\kappa(1+j)\exp\{j[-\kappa+2T\sinh(\kappa/2)]\}.
$$
Use the hyperbolic sine and cosine formula for each oscillator, allowing a zero frequency by integration. The exponent is strictly negative. In the original space there is a polynomial bound by the same calculation at weight zero.

The difference of the relative maps is compact on either space by Duhamel's formula and uniform decay of $V_n-1$ as $|n|\to\infty$ over one cell. It maps either space into their intersection: multiplication by $V-1$ has this property and finite-time evolutions are bounded and consistent on the two spaces. Thus for $|\mu|>1$ the identity
$$
   x=(\mu-M^0)^{-1}(M_{\kappa,\ell}-M^0)x
$$
transfers eigenvectors in either direction. The Neumann series agree componentwise. No transfer **on** the unit circle is used.


## 3. The gap at zero transverse frequency

We give the one-dimensional argument to avoid any assumption that a transverse stability theorem for a different operator applies. This is the linearized Bäcklund method; compare [2, §§2,5].

Put $f_n=\log\cosh \xi_n$, $R=\Delta f=\log V$, $x_n=f_n-f_{n-1}$. Then $\ddot f=V-1$. On the weighted space $L-I$ is invertible by a geometric series. At $\ell=0$ write $w=(L-I)X$ (here $X$ denotes a variation of $x$). Then
$$
     \ddot X=(1-L^{-1})V(L-1)X .
$$
To see the relation to the free wave, introduce a second chain $y$ and set
$$
 u_n=e^{x_n-y_{n-1}},\quad v_n=e^{y_n-x_n},\qquad
 \dot x_n=u_n+v_n-2C,\qquad \dot y_n=u_{n+1}+v_n-2C.                    \tag{3}
$$
Our $x$ and $y=0$ solve this system, by $e^{x_n}=C+s\tanh \xi_{n-1}$ and $e^{-x_n}=C-s\tanh \xi_n$. Differentiating (3) gives $\ddot x_n=v_nu_{n+1}-u_nv_{n-1}$ and $\ddot y_n=u_{n+1}v_{n+1}-u_nv_n$, the two Toda equations. Thus the linearized first-order system
$$
 \begin{aligned}
 \dot X_n&=(u_n-v_n)X_n+v_nY_n-u_nY_{n-1},\\
 \dot Y_n&=u_{n+1}X_{n+1}-v_nX_n+(v_n-u_{n+1})Y_n
 \end{aligned}                                                        \tag{4}
$$
takes solutions of the displayed $X$ equation into free waves $\ddot Y=\Delta Y$ whenever the data are compatible. Indeed evolving (4), a bounded linear system, solves both second-order equations with the prescribed data by uniqueness.

At a fixed time the first row requires solving $v_nY_n-u_nY_{n-1}=g_n$. After weighting, the forward recurrence multiplier is $e^\kappa u_n/v_n$, tending to $e^{-\kappa}$ on the left and $e^{3\kappa}$ on the right. There is a unique square-summable weighted solution on the left through index zero by summing forward from $-\infty$, and on the right down to index one by summing backward from $+\infty$, leaving just the equation at index one. On both tails the kernels are bounded by geometric sequences, and traversing finitely many indices costs only a constant. Thus solvability imposes one continuous scalar condition, nontrivial because $g_1$ is free. When solvable, the second row gives $\dot Y$ uniquely.

Consequently the compatible $X$ data form a closed hyperplane; they map by a bounded operator into free data. This map intertwines the relative maps because the coefficients of (4) repeat after shift. Its kernel has dimension at most one: for zero free data we have $u_{n+1}X_{n+1}=v_nX_n$ and the first equation determines $\dot X$.

The spectral radius of the weighted free map is below one. By compact perturbation, outside that radius the spectrum of the weighted pulse map consists only of isolated eigenvalues of finite algebraic multiplicity (analytic Fredholm alternative, applied using the free resolvent, with invertibility at infinity). On the sum of generalized eigenspaces for $|\mu|\ge1$, intersect with the compatible hyperplane. This intersection has codimension at most one in the sum and is annihilated by the map to free data: it is invariant and killed by a polynomial in the pulse map whose roots are outside the free spectrum. Hence the whole sum has dimension at most two.


Return to $w$. Two solutions are $p=\partial_t R$ and $q_1=\partial_\kappa R$ (partial derivative at fixed $n,t$). We use the same letters for their displacement-velocity pairs when applying a map. They belong to the weighted space and
$$
      M_{\kappa,0}p=p,\qquad M_{\kappa,0}q_1=q_1+\gamma p,\qquad
      \gamma=-T'(\kappa)=\frac{\kappa C-s}{s^2}>0.                     \tag{5}
$$
These follow by differentiating the explicit relative return, including the variation of the time $T$. The pair for $p$ is nonzero, so (5) accounts for both dimensions. This proves a spectral gap around the unit circle except for this Jordan block.


## 4. Splitting in the site model

### Two dual solutions

Use
$$
 A_n=-s(1+\tanh\xi_n),\qquad B_n=(n-Ct)(1+\tanh\xi_n).
$$
These are $\partial_t f$ and $\partial_\kappa f$ with affine corrections chosen to vanish on the left. In particular
$$
        \Delta A=p,\quad \Delta B=q_1,\quad
        \ddot A=Vp,\quad\ddot B=Vq_1 .
$$
They and their velocities are in the dual weighted space. For $D=A,B$ set
$$
               \omega_D(w)=\sum_n(D_n\dot w_n-\dot D_n w_n).
$$
The pairing is bilinear. It is conserved on solutions at $\ell=0$ by summation by parts. The matrix of pairings with the two columns in (5) is
$$
            \begin{pmatrix}0&d_0\\-d_0&b_0\end{pmatrix},
                   \qquad d_0=-4s^2,\quad b_0=4C.                   \tag{6}
$$

To verify (6), moving $\Delta$ between factors gives the zero and antisymmetry of the off-diagonal entries; the boundary terms in these operations vanish as $A,\dot B$ are asymptotically constant with exponentially small differences and $\dot A$ decays. However $\omega_B(q_1)$ is the right minus left limit of
$B_n\dot B_{n+1}-\dot B_n B_{n+1}$. At the right $B_n\sim2(n-Ct)$ and $\dot B_n\to-2C$ with exponentially small errors times polynomials. This gives $4C$, **not zero**.

For the remaining entry use
$$
 \mathcal H=\sum_n\left\{\tfrac12(\dot f_{n+1}-\dot f_n)^2+V_n-1-R_n\right\}
          =2s C-2\kappa.
$$
Indeed, with $u_n^*=\tanh\xi_n$,
$$
 (u_{n+1}^*-u_n^*)^2
       =2(C/s)(u_{n+1}^*-u_n^*)-H(\xi_n)-H(\xi_{n+1}),
$$
and $\sum\Delta f=2\kappa$ by the limiting slopes. Differentiation gives
$\partial_\kappa\mathcal H=\sum_n(-p_n\dot B_n+\dot A_n q_{1,n})=-\omega_A(q_1)$:
the correction to $\partial_\kappa\dot f$ is constant in $n$, and $\sum p_n=0$. Termwise differentiation follows from exponential tails locally in $\kappa>0$. This proves (6).

### Two-dimensional perturbation

Let $U(t)$ carry initial data to time $t$ at $\ell=0$. Use the columns $P(t)=(p(t),q_1(t))$ and the two dual rows
$$
        D(t)=\binom{b_0\omega_A/d_0^2-\omega_B/d_0}{\omega_A/d_0}.
$$
Then $D(t)P(t)=I$, $D(t)U(t)=D(0)$. After one step the shifted $A,B$ transform as in (5), including velocities. Thus $D(0)M_{\kappa,0}=J D(0)$ with $J=\left(\begin{smallmatrix}1&\gamma\\0&1\end{smallmatrix}\right)$. For example $D(T)=J^{-1}D(0)L$ by the shifted pairing formulas. Hence $P(0)D(0)$ is the spectral projection at one: its range is the whole Jordan space, it commutes with $M_{\kappa,0}$ and the rest of the spectrum is separated as above.


The relative map is analytic in $\ell$ by finite-time evolution. Transfer the isolated spectral subspace back to two coordinates with $D(0)$, taking the moving basis $P_\ell$ to be the Riesz projection of $P(0)$ normalized by $D(0)P_\ell=I$. The matrix is
$$
             J+\ell J Z+O(\ell^2),\qquad
        Z=\int_0^T D(t)\begin{pmatrix}0&0\\-V&0\end{pmatrix}P(t)\,dt.   \tag{7}
$$
In fact the varying basis contributes zero at first order since $D(0)P'_0=0$; use the evolution variation formula on the remaining term.

Writing $\int\sum$ for summation over all sites and integration over $[0,T]$, we need
$$
 I=\int\sum A Vp=-4s^3/3,\qquad
 B_*=\int\sum (B Vp-A Vq_1)=4s C.
$$
For the first use $A\ddot A$, integrate by parts, and cancel the endpoint sums by the shift. Since $\dot A=s^2H(\xi_n)$, the integral of $\sum\dot A^2$ equals $s^3\int_{\mathbb R}H^2=4s^3/3$ by tiling. For the second, integrate the derivative of $B\dot A-A\dot B$ **on a finite range** first. Its values at $T$ are those at zero shifted by one site to the right (the additions proportional to $A$ cancel). The difference of sums therefore tends to the left limit zero minus the right limit $-4sC$. The integrands are summable, though this primitive has a nonzero right limit.

Consequently
$$
 \gamma Z_{21}=-\gamma I/d_0=-(\kappa\coth\kappa-1)/3,\qquad
 \operatorname{tr} Z=-b_0 I/d_0^2+B_*/d_0=-2\coth\kappa/3 .
$$
The discriminant of the reduced characteristic polynomial is $4\gamma Z_{21}\ell+O(\ell^2)$. Its roots are conjugate for small positive $\ell$, with product $1+\ell\operatorname{tr}Z+O(\ell^2)$. This proves (2). The rest stays strictly inside by norm perturbation and the gap. All these arguments are uniform on compact $\kappa$ intervals: conjugate the weight to a fixed Hilbert space, use norm continuity of the coefficients after rescaling the time interval to $[0,1]$, and cover by finitely many resolvent neighborhoods. The two strict first-order signs are uniform there. This argument alone does not cover $\kappa\downarrow0$.


## 5. Small pulses: restricting all possible instabilities

Suppose there is a growing multiplier. By §2 its eigenvector belongs to $\mathcal X_\kappa$. Choose $\lambda$ by $e^{\lambda T}=\mu$ with
$$
          \operatorname{Re}\lambda>0,\qquad
          |\operatorname{Im}\lambda|\le\pi/T .
$$
The associated solution can be written $w_n(t)=e^{\lambda t}W(\kappa n-st)$. Indeed this defines $W$ on the successive cells by $0\le t\le T$; the multiplier condition matches both values and first derivatives at the joins. Then $e^x W(x)\in H^2(\mathbb R)$ by integration of the weighted displacement, velocity and acceleration norms over one period. We only need this direction.

On the space $L^2_1=\{W:e^xW\in L^2(\mathbb R)\}$ take the Fourier transform after weighting. Let
$$
 p=-1+i\xi,\quad \theta=\kappa\xi,\quad
 B=2\cosh(\kappa p)-2,\quad
 D=(\lambda-sp)^2+\ell-B.
$$
The symbol $p$ represents the unweighted derivative $\partial=\partial_x$ conjugated by the weight. The profile equation reads
$$
              W=m_\kappa(\partial)\,[H W],\qquad
              m_\kappa(p)=\frac{s^2(B-\ell)}{D}.                     \tag{8}
$$
The notation $p,B,D$ from here on concerns only the profile problem. We derive estimates uniformly as $\kappa\downarrow0$. Inequalities with an unspecified constant in this section have absolute constants for all sufficiently small $\kappa$.


### A square in the free denominator

First suppose $0\le\ell\le4$, $\operatorname{Re}\lambda\ge0$ and keep the imaginary-part restriction. Write $a=s+\operatorname{Re}\lambda$, $b=\operatorname{Im}\lambda-s\xi$, $X=C-\cos\theta>0$. Then $|B|=2X$ and
$$
 \begin{aligned}
 \operatorname{Re}D&=a^2-s^2+\ell+X^2+\sin^2\theta-b^2,\\
 \operatorname{Im}D&=2a(b-b_*),\qquad b_*=-s\sin\theta/a .
 \end{aligned}                                                        \tag{9}
$$
In particular $D\ne0$. Let $Y=\ell+X$, $Z=\ell+X^2$. We have $s^2\lesssim Y$, $\sin^2\theta\le2X$, $Z\lesssim Y$, and $|b-b_*|\le |D|/(2s)$. Since $a\ge s$ and $|b_*|\le|\sin\theta|$,
$$
        a^2-s^2+Z
         \le |D|+2|b_*||b-b_*|+|b-b_*|^2
         \lesssim |D|\sqrt Y/s+|D|^2/s^2 .
$$
It follows that $|D|\gtrsim sZ/\sqrt Y$: either the first term suffices or $|D|\gtrsim s\sqrt Z$, which suffices too. Thus
$$
          |m_\kappa|\lesssim s\,Y^{3/2}/Z\lesssim s\,Z^{-1/4}.        \tag{10}
$$
The last inequality uses $Y^2\lesssim Z$.

For $|\theta|\le 2\pi-1/5$ we have $X\gtrsim\kappa^2+\theta^2$ by compactness of this interval away from any nonzero period. For $|\theta|\ge 2\pi-1/5$, the chosen logarithm gives
$$
 |b|\ge (s/\kappa)(|\theta|-\pi),\qquad
 |D|\ge a^2+b^2-(2C+2+4)\gtrsim 1+\theta^2
$$
since $(\pi-1/5)^2>8$. In particular the other Fourier periods do not create a further set of possible singularities. Altogether
$$
 |m_\kappa|\lesssim
 \begin{cases}
 (\ell/\kappa^4+(1+\xi^2)^2)^{-1/4}, &|\theta|\le2\pi-1/5,\\
 \kappa^2/(1+\theta^2), &|\theta|\ge2\pi-1/5 .
 \end{cases}                                                         \tag{11}
$$

Since $\|H\|_\infty=1$, a nonzero solution of (8) requires some $|m_\kappa|\ge1/2$. At that frequency (11) forces $\xi=O(1)$ and $\ell=O(\kappa^4)$. Then $|D|=O(\kappa^4)$, so $b-b_*=O(\kappa^3)$ and (9) gives $a^2-s^2=O(\kappa^4)$. Consequently $\operatorname{Re}\lambda=O(\kappa^3)$, $b=-\sin\theta+O(\kappa^3)$, and $\operatorname{Im}\lambda=b+s\xi=O(\kappa^3)$. All possible instabilities therefore lie on the scales
$$
            \lambda=\kappa^3\Lambda,\qquad \ell=\kappa^4\delta,
             \qquad |\Lambda|+\delta=O(1).                            \tag{12}
$$


### Norm limit and its analytic neighborhood

On bounded sets of scaled parameters with $\operatorname{Re}\Lambda\ge0$ and real $\delta\ge0$, (8) converges in operator norm to the same equation with
$$
 m_0(p)=\frac{p^2}{D_0(p)},\qquad
 D_0(p)=p^2/3-p^4/12-2\Lambda p+\delta .                             \tag{13}
$$
Indeed on bounded frequencies Taylor expansion gives these limits for numerator and denominator divided by $\kappa^4$, with the limiting denominator separated from zero by (9) and the lower bound following it. On the tails (11) suffices. This is the KP-II scaling; compare [3, §3], but the convergence here is for the multiplier of the site model.

We need the convergence also on a **fixed complex neighborhood of $(0,0)$**. At these zero scaled parameters the lower bound is $|D|\gtrsim\kappa^4(1+\xi^2)^{3/2}$ on the first region of (11) and $|D|\gtrsim1+\theta^2$ on the other. The change is
$$
           -2s p\kappa^3\Lambda+\kappa^6\Lambda^2+\kappa^4\delta .
$$
For $|\Lambda|,|\delta|$ sufficiently small this is at most half the zero-parameter lower bound in each region, since $\kappa^4|p|\lesssim\kappa^4+\kappa^3|\theta|$. The numerator changes only by $-s^2\kappa^4\delta$, which preserves a uniformly small tail. This proves the assertion and convergence of all fixed-order parameter derivatives on smaller polydisks.

Write $A_\kappa=I-m_\kappa(\partial)H$ including at $\kappa=0$. These operators are identity minus compact: the multiplier tends to zero at high frequency, $H$ tends to zero at infinity, and truncating both gives a Hilbert–Schmidt operator after weighting. Hence each has Fredholm index zero.


## 6. Explicit exclusion for the limit

We show $A_0$ invertible for $\operatorname{Re}\Lambda\ge0,\ \delta\ge0$ except at $(0,0)$. If $A_0W=0$, set $F=\partial^{-2}W$ using the bounded inverse of $\partial$ on the weighted line (symbol $p^{-1}$). Then
$$
          F''''+(12H-4)F''+24\Lambda F'-12\delta F=0 .                \tag{14}
$$
In fact $W$ has two weighted derivatives by (13), so $F$ has four. At infinity the polynomial
$$
                R(r)=r^4-4r^2+24\Lambda r-12\delta
$$
has just one root with $\operatorname{Re}r<-1$, counted with multiplicity. There is no root on the line by (13), the parameter region is connected, and at $(0,0)$ the roots are $-2,0,0,2$.

For that unique root a nontrivial solution at the right end is
$$
            F_r(x)=e^{rx}\big(3r^2\tanh x-6\Lambda-r^3-2r\big).         \tag{15}
$$
Indeed substituting $e^{rx}(A+\tanh x)$ in (14) and removing $e^{rx}$ gives
$R(r)(A+\tanh x)+4H(3Ar^2+6\Lambda+r^3+2r)$.


The weighted solution space at $+\infty$ has dimension at most one. For detail, take the vector of $F$ through $F'''$ multiplied by $e^x$. Its system has a constant hyperbolic matrix with one stable dimension plus a decaying matrix. Any weighted solution gives a bounded vector by the Sobolev bound on half-lines. From a sufficiently large starting point, integrate the stable projection forward from that point and the unstable projection backward from infinity. The two integral operators involving the decaying matrix have combined sup norm below one, by the integrable exponential bounds on the two free propagators and smallness of the matrix on this tail. Thus the stable component at the starting point determines every bounded solution. In particular (15) spans the required space.


For weighted integrability at $-\infty$ the constant in parentheses there must vanish. This requires
$$
        6\Lambda=-r(r+1)(r+2),\qquad
        4\delta=-r^2(r+2)^2.                                         \tag{16}
$$
The second identity follows from $R(r)=0$. Thus $r(r+2)=\pm2i\sqrt\delta$, and the real-part choice of the root gives
$$
   r=-1-\sqrt{1\pm2i\sqrt\delta},\qquad
   \Lambda=\frac{\pm i\sqrt\delta}{3}\sqrt{1\pm2i\sqrt\delta},           \tag{17}
$$
using the square root with positive real part. For $\delta>0$ both choices have strictly negative real part in $\Lambda$, as claimed. At $(0,0)$ the kernel is one-dimensional: $W_*=H'$ works since $H''=4H-6H^2$. Conversely for small $\delta>0$ the values in (17) really are singular points of the limiting equation on the complex polydisk: (16) cancels the left constant and $\operatorname{Re}(r+2)>-1$, giving integrability at both ends, and $W=F_r''$ is nonzero.

## 7. Resolving the double point uniformly

The preceding exclusion by itself would not control $\ell/\kappa^4\to0$. We give the local argument. At the origin $A_0=I-G^{-1}H$ with $G=1/3-\partial^2/12$. Its range is annihilated by the continuous functional
$$
                     f\longmapsto\int_{\mathbb R} H W_* f .
$$
Indeed $G W_*=H W_*$; moving $G$ by integration by parts is legitimate with opposite weights, since $W_*$ decays as $e^{-2|x|}$ and $G^{-1}$ takes the weighted space into its second Sobolev space. This nonzero functional spans the cokernel by index zero. Applied to $(\partial_\delta A_0)W_*=G^{-1}\partial^{-2}W_*$ it gives
$$
                \int W_*\partial^{-2}W_*=-\int H^2=-4/3 .             \tag{18}
$$
Here $\partial^{-2}W_*=-\int_x^\infty H(t)\,dt$, bounded also at the left.

Choose a fixed real splitting of the domain into $\mathbb C W_*$ and a closed complement, and the range space into $\operatorname{Ran} A_0(0,0)$ and a line. The complement-to-range block is invertible and stays so on a fixed smaller polydisk for all small $\kappa$. Eliminate it. This gives one analytic scalar $f_\kappa(\Lambda,\delta)$, real on real inputs, vanishing exactly at singularity, converging with derivatives to $f_0$. Its $\delta$ derivative at the limiting origin is nonzero by (18): the off-diagonal blocks at that point vanish. Solving gives
$$
                          \delta=g_\kappa(\Lambda)
$$
with the same convergence and reality. These local assertions hold in uniform neighborhoods: e.g. take a small circle about zero in $\delta$ with just the one simple limiting zero inside at $\Lambda=0$. On shrinking the $\Lambda$ disk and taking $\kappa$ small, Rouché gives exactly one simple zero inside; the contour formula for the zero gives analytic convergence.


For all small $\kappa>0$ we have **exactly** $g_\kappa(0)=g_\kappa'(0)=0$. Write $U_\kappa(x)=\log(1+s^2H(x))$ and
$$
 W_0=U_\kappa',\qquad
 W_1=\frac{\partial_\kappa U_\kappa+(x/\kappa)U_\kappa'}{s/\kappa-C}.
$$
Both profiles are in the weighted space. The perturbations $W_0(\xi_n)$ and $W_1(\xi_n)+t W_0(\xi_n)$ solve (1) at $\ell=0$ by the two differentiations in (5). Hence the profile pencil in (8) applied to $W_0+\kappa^3\Lambda W_1$ vanishes to order at least two at $\Lambda=0,\delta=0$: the constant and linear terms are exactly the two solution equations obtained by expanding $e^{\kappa^3\Lambda t}(W_0+\kappa^3\Lambda W_1)$. Free inversion is analytic here. The kernel vector $W_0$ has nonzero first component in the splitting since the complementary block is invertible. Elimination therefore gives $f_\kappa(\Lambda,0)=O(\Lambda^2)$ for each such $\kappa$, proving the assertions.

The explicit branch (17) gives $g_0(\Lambda)=-9\Lambda^2+O(\Lambda^3)$. Thus $-g_\kappa(\Lambda)/\Lambda^2$ has a nonvanishing analytic square root near zero with positive value at zero, uniformly, by analytic convergence. Invert
$$
          \Lambda\sqrt{-g_\kappa(\Lambda)/\Lambda^2}=\pm i\sqrt\delta .
$$
The derivative of the left side at zero tends to three, so the inverse exists and converges analytically on a common smaller disk. Its series has real coefficients. By expanding (17), the resulting two branches have
$$
             \Lambda_\pm=\pm i b_\kappa\sqrt\delta
                               -a_\kappa\delta+O(\delta^{3/2}),
             \qquad b_\kappa,a_\kappa\longrightarrow1/3 .
$$
The remainder is uniform, so neither branch enters $\operatorname{Re}\Lambda\ge0$ for positive sufficiently small $\delta$.


If there were a sequence of growing multipliers with $\kappa\downarrow0$, use (12) and pass to a convergent subsequence of the scaled parameters. Norm convergence and §6 force the limit to be $(0,0)$, since invertibility is open. But the local inversion just excluded that possibility. This proves assertion 1, and completes assertion 2 in combination with §4.

## 8. Joining to high amplitudes

We use the large-pulse theorem and its determinant estimates [1, §§2–4]. We detail the parameter regularity needed in joining the regimes. In the notation of the [pinned note][prior], let $z$ denote the reciprocal multiplier and $d=2+\ell$. Write
$$
 \nu=\sqrt{9/4+\ell}-1/2,\quad
 \beta=-2\sin(\pi\nu)/\pi,\quad
 \alpha=\cos(\pi\nu)-\beta(\gamma_{\rm E}+\psi(\nu+1)),
$$
where $\gamma_{\rm E}$ is Euler's constant and $\psi$ the digamma function. The weighted determinant of [1] at $z=-1$ has the form
$$
   f(-1,\ell)=A(\ell)-\kappa B(\ell)+E(\kappa,\ell),
   \quad A=1+(2-2\alpha)(1/d+1/d^2),\qquad B=\beta/d.                     \tag{19}
$$
Here $E$ and its $\ell$ derivative are exponentially small up to polynomial factors as $\kappa\to\infty$. For large real $\kappa$ there are two edges $l_-(\kappa),l_+(\kappa)$, the two zeros of (19) in $[0,4]$, with growth exactly in between, not at the edges. Also $l_-\sim12/\kappa$, $4-l_+\sim15/\kappa$. The large-pulse theorem alone need not imply that the edges are monotone in $\kappa$.


### A derivative in the pulse parameter

Fix a large real $k$, use the weight $r=e^{k/4}$ of [1] **frozen** at $k$, and allow complex $|\kappa-k|\le1/4$. Integrate in the scaled time along $\tau=\kappa u$, $-1/2\le u\le1/2$, with the velocity coordinate still $\partial_\tau w$. The estimates leading to (19) remain uniform there. Here is a verification, writing $P(k)$ for possibly different polynomial bounds and allowing $\ell$ in a fixed small complex neighborhood of $[0,4]$.

- The background $\operatorname{csch}^2\kappa$ is $O(e^{-2k})$. For $n\ne0$, $|\operatorname{Re}\kappa(u-n)|\ge(k-1/4)(|n|-1/2)$, so the omitted site potentials are uniformly $O(e^{-k})$. These bounds also give norm analyticity of the sequence of multipliers by uniform approximation after subtracting the constant background.
- At zero the single-site transfer for $w''+d\operatorname{sech}^2\tau\,w=0$ is analytic in the strip $|\operatorname{Im}\tau|<\pi/2$. In the free interaction coordinates using $F(v)=\left(\begin{smallmatrix}1&v\\0&1\end{smallmatrix}\right)$, the generator is bounded by $O((1+|\tau|)^2e^{-2|\operatorname{Re}\tau|})$ on $|\operatorname{Im}\tau|\le1/4$. Its norm integral on the segment is uniformly bounded. Deform the full segment to the real axis with vertical connectors at the endpoints. These and the omitted infinite real tails have interaction norm integrals $O(P(k)e^{-k})$. Thus the scattering approximation (4) of [1] with free factors $F(\kappa/2)$ still holds with that error. In particular the limiting scattering coefficients in (19) are unchanged.
- During each partial step the center and its two receivers in the one-site model have propagator norm at most $rP(k)$ in the weighted sequence sup norm: adding $1/d$ times the center to a neighbor cancels its forcing before weighting. All other sites are free. The integrated norm of the omitted generator is at most $rP(k)e^{-k}$. The Duhamel series therefore costs at most $r^3 P(k)e^{-k}$ before shifting, and $r^2P(k)e^{-k}$ after. After shifting the only unsuppressed block is the one from the center to the right receiver, shifted back to the center. Every other block of the ideal relative step has a factor at most $1/r$ from the weights and shift. In particular the complementary inverse at $z=-1$ remains a convergent Neumann series.

Thus the same two-by-two reduction gives (19) holomorphically on that disk with $|E|\le P(k)e^{-k/4}$. On real overlaps the center determinant agrees for any two such weights: starting with a supported center input, each term of the complementary Neumann series ending at the center is independent of the conjugating weight. Indeed evolution and projection are consistent in the intersection of the weighted spaces, and the center itself has weight one. Cauchy's estimate now gives $|\partial_\kappa E|\le P(k)e^{-k/4}$ at the real center $k$.


### Inversion at both ends

At either edge $B=\Theta(1/\kappa)>0$, so the $\kappa$ derivative of (19) is strictly negative there. Its $\ell$ derivative has sign negative at the lower edge and positive at the upper edge by $B'(0)=1/3$, $B'(4)=-1/15$. The edges are therefore real analytic and strictly decreasing and increasing respectively for $\kappa$ sufficiently large.

Take a fixed large $B_0$ from which these statements and the band theorem hold. By assertions 1 and 2, for sufficiently small $\ell>0$ there is no growth anywhere up to $B_0$. Shrink the $\ell$ range so $\ell<l_-(B_0)$. Above $B_0$ the lower edge crosses this value exactly once and the upper edge stays above it. This gives the claimed global left threshold including stability at equality. The upper edge can likewise be inverted near four in the large-$\kappa$ region; we make no analogous stability assertion below $B_0$ near four.

At either threshold $\kappa=A/B+E/B$, with the last term smaller than any power of the endpoint distance. Near zero put $u=\nu-1$, so $\ell=u(3+u)$, $\beta=2u+O(u^3)$ and
$$
     A/B=\frac{d+(2-2\alpha)(1+1/d)}{\beta}
         =\frac{8+6u+O(u^2)}{2u+O(u^3)}
         =\frac{12}{\ell}+\frac{13}{3}+O(\ell).
$$
Near four use $v=2-\nu$, $4-\ell=v(5-v)$, $\beta=2v+O(v^3)$. The numerator is $6+2v+O(v^2)$, giving $15/(4-\ell)+2/5+O(4-\ell)$. These expansions use $\gamma_{\rm E}+\psi(2)=1$, $\gamma_{\rm E}+\psi(3)=3/2$. This proves assertion 3.


## 9. Checks and references

The proof is analytic. The accompanying programs independently check identities and signs; none of the estimates for infinite sequences use a numerical truncation. For example, two open windows with direct physical-time integration gave the following diagnostics for the conjugate pair near one. The estimated quantities are $(\operatorname{Im}\mu)^2/\ell$ and $(1-|\mu|)/\ell$, extrapolated linearly to zero from $\ell=10^{-5},2\cdot10^{-5}$. The entries below are the limiting coefficients from (2), rounded for comparison.

| $\kappa$ | Squared imaginary coefficient | Modulus deficit coefficient |
|---:|---:|---:|
| 0.6 | 0.039072 | 0.620675 |
| 1.5 | 0.219062 | 0.368264 |
| 3 | 0.671636 | 0.334990 |
| 7 | 2.000004 | 0.333334 |
| 13 | 4.000000 | 0.333333 |

The larger-window diagnostic differed by less than $2\cdot10^{-7}$ from the unrounded predictions in these samples. Replacing $-\ell Vw$ by $-\ell w$ was detected at every amplitude. These finite-window observations are not assertions about unweighted interior eigenvalues.

1. X. Zhang and Z. Cui, [PC-90357][issue], [A transverse instability band for a square lattice][prior], especially §§2–4, for the high-pulse theorem and (19).
2. T. Mizumachi, [Transverse linear stability of line solitons for 2D Toda](https://arxiv.org/pdf/2505.06768v1), (8)–(9), (37)–(41), (67) and §5. Transformation method and related spectral problem.
3. Y. Yamazaki, [Linear asymptotic stability of line solitary waves in two-dimensional Fermi–Pasta–Ulam lattices](https://arxiv.org/pdf/2612.03489v1), (1), §3, (30) and Proposition 12. Related bond problem and KP-II scaling.
