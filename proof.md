# Two lengths of a vacuum tube

## Does the ordering reverse exactly once?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Equal proposers. Question and partial results for review.

Consider the same collisionless tube in two experiments. In the first, count what fraction of molecules entering one end get through. In the second, stop feeding molecules and measure the asymptotic decay rate of the surviving population. Convert both measurements to lengths using the usual one-dimensional diffusion formulas.

We propose a question about the **number of crossings** of these two lengths as the physical tube length varies. The radius is one. All molecules have speed one, even after diffuse reflection.

**Results in this note.** For a short tube the decay measurement gives the smaller length. For long tubes both lengths grow as
$$
                 L+\tfrac34\log L+O(1),
$$
but the decay length eventually exceeds the transmission length. Their difference tends to a constant between $0.19555$ and $0.19556$. The proof identifies a common boundary correction and removes it without evaluating the half-line problem.

A separate finite-length certificate proves opposite strict signs at $L=86$ and $L=87$. Hence at least one crossing is in that interval. The evidence does not exclude other crossings, even within that interval.

The clock is essential. The principal eigenvalue per collision is a useful intermediate quantity, but treating the flight time as constant would define a different experiment.

\newpage

# Exact question

Take the open right circular cylinder of radius one, $0<x<L$ in the axial coordinate, with $L$ any positive real. The ends absorb. At every side collision the new unit direction $v$ is independent of the incident direction and has density
$$
                  (n\cdot v)_+/\pi
$$
per unit solid angle, with $n$ the inward normal. Flights are straight, unit speed, without sticking or intermolecular collisions. Rim events have probability zero.

* **Transmission.** Start uniformly on the aperture at zero and use the same inward cosine law. Write $T(L)$ for the probability of exiting at $L$.
* **Escape.** Start uniformly in volume with an independent isotropic direction. Let $\tau$ be the time to absorption and define
$$
           \gamma(L)=-\lim_{t\to\infty}t^{-1}\log\Pr(\tau>t).
$$
We justify this limit below.

With the infinite-tube axial diffusivity $D=2/3$ in these units, define
$$
 \ell_s=\frac{4D}{T(L)},\qquad
 \ell_e=\pi\sqrt{\frac{D}{\gamma(L)}},\qquad
 \Delta(L)=\ell_e-\ell_s .
$$
The first formula equates diffusive flux $D/\ell$ for a unit density drop with transmitted incident flux $T/4$. The second equates the decay rate with the lowest absorbing diffusion rate $\pi^2D/\ell^2$.

**Prove or disprove:** Is there exactly one $L>0$ with $\Delta(L)=0$? Count distinct lengths, including any tangential coincidences. Equality at a rounded numerical value is not required for a proof by bracketing.

\newpage

# From directions to flights

In an infinite cylinder let $s$ be the signed axial displacement between side hits and $\phi\in[0,2\pi)$ the change in azimuth. Write
$$
       b=2\sin(\phi/2),\qquad d=(s^2+b^2)^{1/2}.
$$
The distance $d$ is the elapsed time. Both normal cosines are $b^2/(2d)$. The second converts surface area to solid angle after division by $d^2$. Hence the joint density against $ds\,d\phi$ is
$$
                w(s,\phi)=\frac{b^4}{4\pi(s^2+b^2)^2}.
$$
Successive pairs are independent by rotation and translation symmetry. In a finite tube a putative hit outside the interval is replaced by absorption on the way to it.

For $s\ge0$ put $t=\sqrt{s^2+4}$. The even axial density and two of its tail integrals are
$$
 \begin{aligned}
 p(s)&=\int w(s,\phi)\,d\phi
       =\tfrac12(1-s(s^2+6)/t^3),\\
 q(s)&=\int_s^\infty p(y)\,dy=2g(s)/t,\\
 g(s)&=\int_s^\infty (y-s)p(y)\,dy=2/(s+t)^2.
 \end{aligned}
$$
For the first identity expand $b^4/(s^2+b^2)^2$ in powers of $s^2/(s^2+b^2)$. The angular mean of $1/(s^2+b^2)$ is $1/(st)$ for $s>0$ by the half-angle substitution; differentiate for the squared denominator. Verify the tail formulas by differentiation at positive $s$ and decay at infinity.

\newpage

# Diffusion and the incoming flux

Substitute $s=b u$ in the flight law. The moment of $d^k s^j$ for the nonnegative even $j$ used here separates as
$$
 \frac1{4\pi}\int_0^{2\pi} b^{1+k+j}\,d\phi
       \int_{\mathbb R} u^j(1+u^2)^{k/2-2}\,du.
$$
In particular the law has mass one,
$$
      \mathbb E d=2,\quad \mathbb E d^2=16/3,\quad
      \mathbb E s^2=8/3,\quad a:=\mathbb E s^2/2=4/3 .
$$
Thus $D=a/\mathbb E d=2/3$. For example, apply the independent-increment functional central limit theorem at collision indices, then the law of large numbers for the clock, whose rescaled inverse tends to deterministic linear time. Linear interpolation across the last flight has vanishing diffusive effect since $d$ has finite second moment. The displacement and clock of one flight need not be independent.

## First side hit from the left

Between visible surfaces the cosine transition density per receiving area is symmetric in the two points, by the two-cosine formula. A side ring $dx$ has area $2\pi dx$; a flight from that ring reaches the left end with probability $q(x)$. By reciprocity, from the aperture of area $\pi$ the first side hit therefore has density $2q(x)$ on $(0,L)$.

The remaining probability, for direct transmission, is $2g(L)$ since $g(0)=1/2$. The same statements hold after reflection about the midpoint. The density of incoming positions is not a delta function one mean free path from the opening.

\newpage

# The steady variational problem

Let $u$ equal zero to the left of the interval and one to its right. Minimize
$$
 \mathcal E(u)=\int_0^\infty p(s)
                \int_{\mathbb R}(u(x+s)-u(x))^2\,dx\,ds
$$
over the intervening $L^2(0,L)$ values. Write $E_L$ for the minimum. With $K$ convolution by $p$ restricted to the interval, $A=I-K$ and $b_R(x)=q(L-x)$, the quadratic is
$$
              \tfrac12+\langle u,Au\rangle-2\langle b_R,u\rangle .
$$
Indeed the constant term is the cost of a unit step, $g(0)$. The row sums of $K$ are at most $1-2q(L)$, so $A\ge2q(L)I$.

The unique minimizer satisfies $Au=b_R$: it is the probability of exiting to the right just after a side reflection at $x$. Absorption is almost sure by the uniform one-step exit bound. Symmetry gives $u(L-x)=1-u(x)$.

Using the first-hit decomposition on page 4,
$$
 \begin{aligned}
 T(L)/2 &=g(L)+\int_0^L q(x)u(x)\,dx\\
        &=\tfrac12-\langle b_R,u\rangle=E_L .
 \end{aligned}
$$
In particular $\ell_s=a/E_L$. These identities include flights that pass directly from one opening to the other.

For zero exterior values the same energy is simply $\langle v,Av\rangle$. We use $\mathcal E(f,v)$ for its bilinear polarization, including for finite-energy $f$ with constant, possibly different, exterior values.

\newpage

# The continuous clock

For $\lambda\ge0$ let $K_\lambda$ have kernel
$$
 k_\lambda(x-y)=\int_0^{2\pi} w(x-y,\phi)\exp(\lambda d)\,d\phi
$$
on $(0,L)$, with $d$ from page 3. Its largest eigenvalue $\rho_L(\lambda)$ is simple with a strictly positive continuous eigenfunction. Indeed the compact symmetric kernel is continuous by domination and positive everywhere. A maximizing function can be made nonnegative, then is strictly positive by the equation; a sign-changing maximizer would improve strictly on taking its absolute value. This also gives simplicity and the spectral radius property.

At zero the radius is below one. It increases continuously and strictly to infinity by positivity and a test on flights with $b\ge1$. Let $\lambda_*$ be the unique root at one and $v$ its positive eigenfunction. On the closed interval $v$ is bounded above and away from zero.

## A change of path law

Starting at a side reflection at $x$, sample only further side hits $y=x+s\in(0,L)$ with probability element
$$
                   w(s,\phi)e^{\lambda_* d}v(y)/v(x)\,ds\,d\phi.
$$
The root equation normalizes it. The time of the $n$th such hit tends to infinity almost surely: at each step there is a uniformly positive conditional probability of $b\ge1$, hence elapsed time at least one.

On any finite path under this law the original probability element is recovered by the factor $e^{-\lambda_* S_n}v(x)/v(x_n)$, where $S_n$ is its accumulated time. This identity also applies at the first hit time beyond a prescribed time by summing over its finite index.

\newpage

# Escape rate and short tubes

Put $H=\sqrt{L^2+4}$. Every flight within the cylinder, even an initial or terminating segment, takes at most $H$. The probability from a side reflection of having a subsequent side hit at time at least $t>0$ before absorption lies between positive multiples of $e^{-\lambda_* t}$: stop the changed path on page 6 at its first such time, between $t$ and $t+H$.

This supplies a lower bound on survival. For $t>H$, survival also requires a side hit at or after $t-H$ by time $t$, giving a matching upper bound. The bounds are uniform in the first side position. Starting in volume changes only constants: a first side hit has positive probability and occurs within $H$ if it occurs at all. Consequently
$$
                         \gamma(L)=\lambda_* .
$$

Both length functions are continuous for positive $L$. Scale the operators to the unit interval; their continuous kernels vary in norm on compact parameter ranges. Use the inverse for the steady problem and strict crossing in $\lambda$ for escape.

**Short tubes.** Direct transmission gives $T(L)\to1$ as $L\downarrow0$. For every fixed $\lambda$, the kernel is bounded by $e^{\lambda H}/2$, so $\rho_L(\lambda)\to0$. Thus $\gamma(L)\to\infty$ and
$$
                         \Delta(L)\to-8/3 .
$$
In fact for $0<L\le1/4$, $\gamma$ exceeds $3\pi^2/32$ since $(L/2)\exp((3\pi^2/32)H)<1$. This makes $\ell_e<8/3\le\ell_s$ throughout that range.

\newpage

# What survives subtraction?

**Long-tube result.** As $L\to\infty$,
$$
 \Delta(L)\ \longrightarrow\
 \frac38\int_0^1
   \frac{2(\cos(\pi t)-1)+\pi(1-t)\sin(\pi t)}{t}\,dt .
$$
The proof compares two trial functions with unit boundary slopes in magnitude:
$$
 \begin{aligned}
 f(x)&=\min(L,\max(0,x)),\\
 v(x)&=(L/\pi)\sin(\pi x/L)\,{\bf1}_{(0,L)}(x).
 \end{aligned}
$$
From now on $v$ denotes this trial, not an eigenfunction. Set $N=\|v\|_2^2=L^3/(2\pi^2)$ and let $\mu$ be the bottom eigenvalue of $A=I-K$ on the finite interval.

We will show, with the **same** finite number $B$ independent of length, that
$$
 \begin{aligned}
 L^2 E_L &=\mathcal E(f)-2B+o(1),\\
 N\mu &=\mathcal E(v)-2B+o(1),\\
 \gamma &=\mu/2+o(L^{-3}).
 \end{aligned}
$$
The factor $L^2$ in the first line changes the imposed difference from one to $L$. The second line uses a zero exterior. An error merely $O(1)$ in either line would obscure the crossing sign.

Each end produces a nonzero residual even for very large $L$. We control it in the dual of the flight energy. This allows approximation by a fixed, compactly supported correction before increasing the tube length, without assuming a finite third absolute moment of the flight displacement.

\newpage

# A boundary functional of finite norm

On compactly supported $L^2$ functions on the right half-line extended by zero to the left, take the norm $\mathcal E^{1/2}$. This is a norm since zero energy forces a constant. Complete the space in this norm.

The functional $G(u)=\int_0^\infty g(x)u(x)\,dx$ is bounded here. To verify it, write $I_j=[j,j+1)$, $m_j$ for the mean of $u$ on it and $m_{-1}=0$. Positivity of $p$ on $[-2,2]$ gives
$$
 \sum_{j\ge0}\left(\int_{I_j}|u-m_j|^2+
                       |m_j-m_{j-1}|^2\right)\le C\mathcal E(u).
$$
Use pairs within one bin for its variance and pairs in adjacent bins for the mean differences, with Jensen's inequality. Hence $\|u\|_{L^2(I_j)}\le C\sqrt{j+1}\,\mathcal E(u)^{1/2}$ by telescoping. Since $g(x)=O((1+x)^{-2})$, the resulting series for $G$ converges absolutely.

Let $w$ represent $G$ in the completion by the Riesz theorem and set $B=\mathcal E(w)$. Given $\varepsilon>0$, choose a compactly supported $w_0$ with
$$
 \|G-\mathcal E(w_0,\cdot)\|_{\mathcal E^*}<\varepsilon,\qquad
                  |\sqrt{\mathcal E(w_0)}-\sqrt B|<\varepsilon .
$$
Only this approximation is needed. We do not require $w$ itself to be square integrable on the whole half-line. On functions supported in $(0,L)$ the bin estimate also gives $\|u\|_2\le C L\sqrt{\mathcal E(u)}$ for $L\ge1$.

\newpage

# The steady correction

Write $G_l(u)=\int_0^L g(x)u(x)\,dx$, $G_r(u)=\int_0^L g(L-x)u(x)\,dx$ for interval functions extended by zero outside. Put $R_L w_0(x)=w_0(L-x)$ on the line.

For either sign the dual energy norm on interval functions satisfies
$$
       \|G_l\pm G_r\|_{\mathcal E^*}^2\to 2B .
$$
Indeed $w_0\pm R_Lw_0$ is supported in the interval for large $L$ up to null sets. Its energy pairing represents the sum or difference up to dual error $2\varepsilon$ by page 9 and reflection. Its squared norm tends to $2\mathcal E(w_0)$: the two compact supports separate, and the cross term tends to zero by decay of $p$ and finite $L^1$ norms. Let $\varepsilon$ decrease after taking the length limit.

## Exact residual of the clipped ramp

The linear function $x$ is fixed by convolution with $p$ since the mean displacement vanishes. Clipping on the left adds $g(x)$ to that convolution for $0<x<L$; clipping on the right subtracts $g(L-x)$. Thus
$$
            \mathcal E(f,u)=-G_l(u)+G_r(u).
$$
Minimize $\mathcal E(f+u)$ over zero-exterior corrections $u$. Completing the square in the energy inner product gives
$$
          L^2 E_L=\mathcal E(f)-\|-G_l+G_r\|_{\mathcal E^*}^2 .
$$
This is the first claim of page 8.

For the sine trial the end errors have equal signs. More significantly the minimizing quadratic is shifted by an eigenvalue. We next justify why that shift leaves the same order-one correction.

\newpage

# A spectral gap on the complement

Let $V$ consist of interval functions orthogonal in $L^2$ to $v$. We need
$$
 \mu L^2\to a\pi^2,\qquad
 \liminf_{L\to\infty} L^2\inf_{0\ne u\in V}
         \frac{\mathcal E(u)}{\|u\|_2^2}\ge4a\pi^2 .
$$
Here is a compactness proof. Use unitary Fourier transform for functions with frequency $\xi$ in radians, and let $P(\xi)=\int e^{i\xi s}p(s)\,ds$. The symbol $1-P$ satisfies
$$
 c\min(\xi^2,1)\le1-P(\xi)\le a\xi^2,\quad
 1-P(\xi)\sim a\xi^2\quad(\xi\to0).
$$
Use the second moment, strict positivity off zero of $1-P$, and decay of $P$ at infinity.

Scale each unit vector to $U(t)=\sqrt L\,u(Lt)$, supported in $[0,1]$. Then $L^2\mathcal E(u)$ is the integral of $|\widehat U(\xi)|^2 L^2(1-P(\xi/L))$. For bounded scaled energy the Fourier mass at $|\xi|>K$ is $O(K^{-2})$ for $L>K$. This and common support imply $L^2$ precompactness along $L\to\infty$ by the translation compactness criterion.

Pass to a strong limit and use uniform symbol convergence on bounded frequency sets. The lower limit is at least $a\int |U'|^2$, with finite energy forcing $U\in H^1_0(0,1)$ by zero extension. Orthogonality, when imposed, passes to the limit. The first two Dirichlet frequencies give both lower bounds. Testing with the first sine gives the matching first upper bound by dominated convergence.

\newpage

# The sine residual

For a test $u\in V$ the uncut sine contributes zero to the energy pairing with $u$: its convolution is a multiple of itself, by evenness of $p$. For the actual cut sine we claim
$$
        \mathcal E(v,u)=-G_l(u)-G_r(u)+o(1)\sqrt{\mathcal E(u)}
$$
uniformly on $V$.

Indeed at distance $t>0$ beyond either end, the uncut sine is $-(L/\pi)\sin(\pi t/L)$. Replacing the missing negative continuation by the linear approximation in the convolution costs pointwise at most
$$
 C\int_0^\infty p(x+t)\min(t^3/L^2,t)\,dt
$$
for the left correction, with $x$ replaced by $L-x$ for the other end. The linear continuation contributes $g(x)$ and $g(L-x)$ to the two changes in convolution. The displayed bound is $O((1+\log L)/L^2)$ uniformly for $0<x<L$, since $p(s)=O((1+|s|)^{-4})$. Its $L^2$ norm times the factor $CL$ on page 9 is $o(1)$, as claimed.

## The shifted norm

On $V$ put $Q(u)=\mathcal E(u)-\mu\|u\|_2^2$. By page 11, for all large lengths
$$
                \tfrac12\mathcal E(u)\le Q(u)\le\mathcal E(u).
$$
Consequently the residual estimate is valid also with $\sqrt{Q(u)}$ on the right. Norm equivalence alone would not give the exact limit for the dual norm. We use the compact approximation once more.

\newpage

# Why the two ends contribute equally

For fixed $w_0$ from page 9 write $z=w_0+R_L w_0$, and let $z_V$ be its $L^2$ projection onto $V$. Near each end $|v|$ is bounded by the distance to that end. Thus $\langle z,v\rangle=O_{w_0}(1)$ and
$$
       \|z_V-z\|_2=O_{w_0}(L^{-3/2}).
$$
The energy norm of this difference also vanishes since $A\le2I$. Moreover $Q(z_V)\to2\mathcal E(w_0)$ by support separation and $\mu\to0$.

The functional $Q(z_V,\cdot)$, using polarization, approximates $G_l+G_r$ on $V$ up to dual $Q$-error $O(\varepsilon)+o(1)$. Indeed page 10 handles the unprojected energy pairing, projection costs $o(1)$, and
$$
       \mu|\langle z_V,u\rangle|
               \le C_{w_0}\mu L\sqrt{Q(u)}=o(1)\sqrt{Q(u)}.
$$
It follows by page 12, sending $\varepsilon\to0$ last, that $\|\mathcal E(v,\cdot)|_V\|_{Q^*}^2\to2B$.

Minimizing $\mathcal E(v+u)-\mu\|v+u\|_2^2$ over $u\in V$ gives zero. It is nonnegative everywhere, and the positive first eigenfunction can be rescaled to have projection $v$ on its span (the span of the trial sine). Completing the square therefore gives
$$
        N\mu=\mathcal E(v)-\|\mathcal E(v,\cdot)|_V\|_{Q^*}^2 .
$$
This proves the second assertion of page 8.

\newpage

# Returning to physical time

Write $J_j(s)=\int_0^{2\pi} d^j w(s,\phi)\,d\phi$. On the interval, for $0\le\lambda\le C/L^2$,
$$
          K_\lambda=K+\lambda J_1+O(\lambda^2)
$$
in operator norm, using the same symbol for restricted convolution. The exponential remainder is bounded by $\lambda^2 e^{\lambda H}J_2/2$, with bounded row integrals by page 4.

The nonnegative kernel $J_1$ has full mass two. For a zero-extended unit vector $u$ we have
$$
 0\le 2-\langle u,J_1u\rangle
        \le C h\mathcal E(u)+C h^{-2}\qquad(h\ge1).
$$
Indeed write the difference as a displacement energy with weight $J_1$. For $|s|\le h$ the weight is bounded by $(h+2)p(s)$; the remaining mass is $O(h^{-2})$ by the tail of $p$. For the ground state of $A$ take $h=L^{2/3}$. The right side is $O(L^{-4/3})$.

Testing with that state for the lower bound and using the mass bound for the upper gives
$$
 1-\mu+\lambda(2-O(L^{-4/3}))
   \le \rho_L(\lambda)\le1-\mu+2\lambda+O(\lambda^2).
$$
The lower inequality uses $e^x\ge1+x$ and positivity of the state. It first puts the root below $\mu$ for large $L$. At the root we now get $\gamma=\mu/2+O(L^{-10/3})$. This proves the third assertion of page 8 with room to spare.

\newpage

# Trial energies at two scales

Take the ramp and sine trials on page 8 with $L=1$. Write $F_f(t),F_v(t)$ for the squared $L^2$ norms of their increments by $t\ge0$. For the length-$L$ trials the increment integrals are $L^3 F_j(s/L)$. Put $c_f=1$ and $c_v=1/2$, their respective unit-scale derivative square integrals.

The following second derivatives hold for $0<t<1$:
$$
 \begin{aligned}
 F_f''(t)&=2(1-t),\\
 F_v''(t)&=(1-t)\cos(\pi t)-\sin(\pi t)/\pi.
 \end{aligned}
$$
Both vanish for $t>1$ and both functions and their first derivatives vanish at zero. Indeed integrate the derivative over a sliding interval, square and integrate in the base point. Two derivatives in $t$ give twice the autocorrelation of the derivative. For the sine this involves $\cos(\pi x)$ on the unit interval, zero outside. This argument also covers the non-square-integrable ramp.

Thus for each trial
$$
 F_j(t)=c_j t^2-t^3/3+O(t^4)\quad (0\le t\le1).
$$
Write $\delta_j=\mathcal E(j)-a c_j L$ for the length-$L$ energy discrepancy. Then
$$
 \delta_j=L^3\int_0^\infty p(s)
           [F_j(s/L)-c_j(s/L)^2]\,ds
          =-\log L+O(1).
$$
Use $p(s)=3s^{-4}+O(s^{-6})$ at infinity: up to $s=L$ the cubic gives the logarithm and the fourth-order error costs $O(1)$. Above $L$ the bracket grows at most quadratically, also costing $O(1)$.

\newpage

# A positive residual difference

By the three estimates on page 8, expanding the reciprocal and inverse square root respectively gives
$$
 \ell_s=L-(\delta_f-2B)/a+o(1),\qquad
 \ell_e=L-(\delta_v-2B)/a+o(1).
$$
Indeed $N=L^3/(2\pi^2)$ and the discarded quadratic corrections are $O(\log^2 L/L)$. The clock error is $o(L^{-3})$ in the rate, hence $o(1)$ in the length.

Set $W(t)=F_f(t)-F_v(t)-t^2/2$. Subtract and change variables to $t=s/L$. Since $L^4 p(Lt)\le C t^{-4}$ and $W$ is $O(t^4)$ at zero and $O(t^2)$ at infinity, dominated convergence yields
$$
       \lim\Delta(L)=\frac3a\int_0^\infty W(t)t^{-4}\,dt
                    =\frac1{2a}\int_0^1 W'''(t)t^{-1}\,dt.
$$
Three integrations by parts are allowed: $W,W',W''$ are continuous at one and the boundary terms vanish at zero and infinity by page 15. The third derivative is zero beyond one. Inserting the two formulas there gives the integral on page 8.

## Checking the sign

Removing the factor $3/8$, the integral equals
$$
 -2+\sum_{k\ge1}(-1)^{k+1}\frac{\pi^{2k}}{(2k)!}
                  \left(\frac{2k}{2k-1}-\frac1k\right).
$$
Expand the cosine and sine and integrate the term $-\pi\sin(\pi t)$ directly. The positive magnitudes decrease for $k\ge2$ by the factorial ratio and the bracket lying between $1/2$ and $1$ there. Partial sums through 20 and 21 bracket the result; **audit.py** encloses the scaled value in $(0.19555,0.19556)$.

\newpage

# Finite-length sign certificates

An eventual sign does not give a numerical threshold. We give a separate certificate based on piecewise constant cells and strict interval comparisons. Its purpose is to prove signs at **fixed** lengths, including a nearby pair on opposite sides. It does not infer monotonicity between tested values.

## Testing one rate

From pages 2 and 5, define
$$
 \lambda_s=\pi^2D/\ell_s^2=3\pi^2 E_L^2/8 .
$$
Then $\Delta>0$ precisely if $\rho_L(\lambda_s)>1$; $\Delta<0$ precisely if $\rho_L(\lambda_s)<1$. The directions follow from strict increase of $\rho_L$. We will bracket $E_L$ and use the lower endpoint for proving a positive difference, the upper endpoint for a negative one.

Divide $(0,L)$ into $n$ equal cells of width $h=L/n$. Let $P_h$ be orthogonal projection to cell averages, on the interior only. For any interior $H^1$ function,
$$
                 \|u-P_hu\|_2^2\le (h/\pi)^2\|u'\|_2^2
$$
by the Neumann inequality on each cell. Jumps at the two ends are allowed.

A useful derivative bound is $|p'|\le c p$ with $c=4/3$ almost everywhere. Indeed at $s>0$, with $t=\sqrt{s^2+4}$, $y=s/t$ and $p=2g(2+y)/t^2$, the negative log derivative is nonnegative by the angular integral and at most
$$
            2(1+y)/t=(1+y)\sqrt{1-y^2}\le 3\sqrt3/4 .
$$
The last maximum is at $y=1/2$.

\newpage

# Bounding the transmission

The exact steady minimizer $u$ solves $u=p*u$ inside, using its prescribed exterior extension. Differentiate the convolution and subtract the constant $u(x)$ inside the derivative integral, since $\int p'=0$. Cauchy–Schwarz with the density $p$ gives
$$
 \int_0^L |u'|^2\,dx\le 2c^2 E_L.
$$
The factor two accounts for both directions in the displacement energy. Differentiation is valid weakly since $p'\in L^1$ and $u$ is bounded.

Write $E_h$ for the minimum with cellwise constant interior. Testing with the projected exact minimizer leaves just the error quadratic by stationarity. Since $A\le2I$,
$$
       E_L\le E_h\le (1+4c^2(h/\pi)^2)E_L .
$$

## A posteriori algebra

In cell coordinates let $K_h$ be the averaged convolution, $A_h=I-K_h$ and $b_h$ the cell averages of $b_R$. For any real trial vector $x$ set
$$
 r_h=A_h x-b_h,\qquad
 J=\tfrac12+h\,x^\top(r_h-b_h).
$$
Then
$$
 \frac{J-h\|r_h\|_{\rm Eucl}^2/(2q(L))}
      {1+4c^2(h/\pi)^2}
                 \le E_L\le J .
$$
In fact $J-E_h=h r_h^\top A_h^{-1}r_h$ and compression preserves $A_h\ge2q(L)I$. The lower bound must be positive before squaring.

In **certify.py** a floating point conjugate-gradient solve suggests $x$. All terms of the displayed enclosure, including the matrix product, are recomputed with ball arithmetic. Solver accuracy is not assumed.

\newpage

# Bounding the decay operator

At a tested rate $\lambda$ let $z=\lambda\sqrt{L^2+4}<4$. For $|s|\le L$ the tilted density satisfies
$$
     |k_\lambda'(s)|\le e^z |p'(s)|\le c e^z p(s)
$$
almost everywhere. At positive $s$, differentiating the angular integrand multiplies the untilted derivative by $e^{\lambda d}(1-\lambda d/4)$. Both kernels are even and continuous at zero, and the bound gives weak differentiability there.

Suppose $\rho=\rho_L(\lambda)\ge1$ with a unit eigenvector $v$. Extend by zero. The row sum estimate for the difference of operators gives
$$
 \mathcal E(v)=1-\langle v,Kv\rangle
                \le\|K_\lambda-K\|\le 2\lambda e^z ,
$$
since $J_1$ has mass two. Differentiate $\rho v=K_\lambda v$ in the interior. Integrate the kernel derivative over displacements $[-L,L]$, subtracting $v(x)$ by oddness. As on page 18 we obtain
$$
 \|v-P_h v\|_2^2\le 2(h/\pi)^2 c^2e^{2z}\mathcal E(v)
                \le \chi:=4(h/\pi)^2c^2\lambda e^{3z}.
$$

For $\chi<1$ the largest compressed eigenvalue is at least $1-2\chi/(1-\chi)$. Indeed writing $e=v-P_hv$, the projected Rayleigh quotient is at least $\rho(1-2\|e\|^2/(1-\|e\|^2))$ by expansion and $\|K_\lambda\|=\rho$. If the asserted lower bound is negative it is automatic by positivity. We will use the contrapositive. To show $\rho>1$ a compression lower bound suffices directly.

\newpage

# A polynomial in flight time

Rather than integrate a growing exponential with a small argument, compress the nonnegative kernel
$$
              p+\lambda J_1+\lambda^2 J_2/2
$$
to a symmetric matrix $M_h$. The difference from the full compressed kernel is entrywise nonnegative and has norm at most
$$
     \epsilon=\lambda^3 e^z(4+6\log L)/6
                        \qquad (L\ge1).
$$
Indeed the third moment kernel $J_3(s)$, which need not have finite mass on the line, is bounded by $2$ and by $3/|s|$. Use $d\ge b$ or $d\ge |s|$ in $\int b^4/(4\pi d)\,d\phi$, then integrate up to displacement $L$. Apply the exponential remainder and the row sum bound.

For any strictly positive vector $u$, form $r_i=(M_hu)_i/u_i$. Their minimum and maximum bound the Perron eigenvalue of $M_h$ by multiplying the component inequalities by a positive left eigenvector. This gives two tests:

* At the lower bound on $\lambda_s$, certify $\Delta>0$ if every $r_i>1$.
* At the upper bound on $\lambda_s$, certify $\Delta<0$ if every $r_i+\epsilon+2\chi/(1-\chi)<1$, with $\chi<1$.

The first uses the positive Perron vector for comparison to the exact compressed kernel. The second uses page 19 if the true operator radius at the tested parameter were at least one. Monotonicity in the rate then gives the desired strict signs.

A floating point symmetric eigensolve only suggests a vector. After taking componentwise absolute values, strict positivity and the appropriate inequalities are verified with enclosing arithmetic.

\newpage

# Integrating the cells exactly

Let $F$ be an even second primitive of a displacement kernel, with zero derivative at zero. The entry at cell distance $j$ is
$$
        [F((j+1)h)+F((j-1)h)-2F(jh)]/h
$$
by integration over a pair of cells. This includes $j=0$; a cusp in $F$ would create an incorrect diagonal. For $p$ use $g(s)+s/2$ for $s\ge0$, extended evenly. The averages of $q$ on successive cells are $(g(jh)-g((j+1)h))/h$, reversed for $b_R$.

For $J_1$ take
$$
 F_1(s)=\int_0^{2\pi}\frac{b^2\sqrt{s^2+b^2}}{4\pi}\,d\phi,
$$
as two differentiations show. Its derivative vanishes at zero by domination. For $s>0$, put $m=4/(s^2+4)$ and $t=\sqrt{s^2+4}$. Then
$$
 F_1(s)=\frac{4t}{3\pi m}
       [(1+m){\bf E}(m)-(1-m){\bf K}(m)],\quad F_1(0)=16/(3\pi).
$$
The complete elliptic integrals use the parameter, not modulus. To verify this, put $D_x=1-m\sin^2 x$. The angular integral becomes $4t/\pi$ times the integral of $\cos^2 x\sqrt{D_x}$ over $[0,\pi/2]$. Integrating the derivative of $\sin x\cos x\sqrt{D_x}$ gives
$$
 3\int D_x^{3/2}dx=2(2-m){\bf E}(m)-(1-m){\bf K}(m)
$$
over those limits. Substitute $\cos^2 x=(D_x+m-1)/m$.

\newpage

# The second moment diagonal

For $s\ge0$ division by $s^2+b^2$ in the angular integral gives
$$
          J_2(s)=1-\frac{s^2}{2}+\frac{s^3}{2\sqrt{s^2+4}} .
$$
An even second primitive is obtained on this half-line as
$$
 F_2(s)=\frac{s^2}2-\frac{s^4}{24}
     +\frac{s\sqrt{s^2+4}(s^2-14)}{24}
     -3\operatorname{arsinh}(s/2)+\frac{8s}{3}.
$$
Indeed its derivative is
$$
  s-s^3/6+(s^2+4)^{3/2}/6-2\sqrt{s^2+4}+8/3 .
$$
This vanishes at zero. Omitting the last linear term in $F_2$ leaves all off-diagonal entries unchanged but subtracts $16/3$ from each diagonal entry. This error can overwhelm the sign signal.

## Interval products

With column $c_0,\ldots,c_{n-1}$ the averaged matrix has entries $c_{|i-j|}$. Multiply the polynomial with coefficients
$$
       c_{n-1},\ldots,c_1,c_0,c_1,\ldots,c_{n-1}
$$
in ascending order by the polynomial with the trial vector as coefficients. Coefficients $n-1$ through $2n-2$ of the product are the required matrix-vector result, using zero-based indices.

The verifier uses Arb balls via python-flint for these polynomials, the primitives and all acceptance comparisons. The floating point Fourier products and residual tolerances used to generate proposals are unnecessary for the logic of acceptance. Failure to prove an inequality, including at a coarse mesh, gives no opposite sign conclusion.

\newpage

# A crossing between 86 and 87

All lengths below are in radii. The following calls of **certify.py** completed the indicated strict tests. The last column gives approximate least signed margins in the component tests of page 20, for scale only. The code requires every margin to be strictly positive before rounding.

\begin{center}
\begin{tabular}{rrrrr}
$L$ & cells & bits & sign of $\Delta$ & margin \\ \hline
80 & 12,000 & 128 & $-$ & $3.07\,10^{-7}$ \\
85 & 40,000 & 128 & $-$ & $4.95\,10^{-8}$ \\
86 & 115,000 & 128 & $-$ & $4.79\,10^{-9}$ \\
87 & 40,000 & 128 & $+$ & $2.86\,10^{-8}$ \\
90 & 18,000 & 128 & $+$ & $1.08\,10^{-7}$ \\
85 & 50,000 & 192 & $-$ & $5.20\,10^{-8}$ \\
86 & 130,000 & 192 & $-$ & $4.98\,10^{-9}$ \\
87 & 48,000 & 192 & $+$ & $3.17\,10^{-8}$ \\
\end{tabular}
\end{center}

For example the 130,000-cell check puts $T(86)$ between $0.0291782248$ and $0.0291782341$. The tested rate is about $0.00078775112$; the exponential and projection penalties are about $2.68\,10^{-9}$ and $6.09\,10^{-10}$, respectively.

By continuity there is at least one length with equal inferred values in $(86,87)$. The finite tests alone do not exclude further reversals at arbitrarily large lengths. The long-length result on page 8 excludes that last possibility without a numerical cutoff. Combining these facts still leaves the proposed uniqueness question.

\newpage

# Only finitely many coincidences

There is a useful strengthening of continuity. The two functions are real analytic for positive lengths. We give details because a sign test alone need not detect all coincidences.

In coordinates scaled to the unit interval the displacement argument is $s=L(y-x)$ and kernel integration carries a factor $L$. For $L$ in a small complex neighborhood of a positive $L_0$, the real part of
$$
                  L^2(y-x)^2+b^2
$$
is bounded below by $c_{L_0}((y-x)^2+b^2)$. The angular integrand with the positive-real-part square root therefore extends holomorphically in $L,\lambda$, with a locally uniform bound away from the irrelevant null singularity where $y=x$ and $b=0$. The same bound holds up to that null set. Integration and the Cauchy formula give analytic dependence in operator norm. The function $q(Lx)$ is analytic as well from page 3.

This proves the claim for the static inverse by a local Neumann series. For the tilted kernel the simple top eigenvalue depends analytically locally: integrate the resolvent around a small isolating circle, using the same Neumann argument. The rank-one spectral projection applied to the old eigenvector gives an analytic eigenvector branch. For the normalized positive real eigenvector $V$,
$$
               \partial_\lambda \rho_L
                     =\langle V,\partial_\lambda K_\lambda V\rangle>0
$$
in physical interval coordinates. The implicit function theorem applies to the rate.

Since the two signs near zero and infinity are strict, all zeros lie in a compact subinterval of $(0,\infty)$. Analyticity and nonidentity imply that their number is finite. The number of zeros of odd multiplicity is odd. Nothing here rules out a zero of even multiplicity.

\newpage

# A test at the ends

Let $U=(I-K)^{-1}q$ on $(0,L)$ with the left source $q(x)$, so $U(x)=u(L-x)$. The right-end value means its interior trace. For the normalized eigenvector $V$ at $\lambda=\gamma$ put
$$
                     M=\langle V,\partial_\lambda K_\gamma V\rangle,
$$
where the derivative denotes the rate parameter derivative evaluated at $\gamma$. Then
$$
             E_L'=-U(L)^2,\qquad \gamma'=-V(L)^2/M .
$$

To see the first formula write $E_L=1/2-\langle q,U\rangle$ by reflection. Differentiate at fixed physical position as the upper endpoint moves. The derivative solves
$$
               (I-K)\dot U=p(\cdot-L)U(L).
$$
By self-adjointness the integral derivative of $\langle q,U\rangle$ is $q(L)U(L)+U(L)(KU)(L)=U(L)^2$. Likewise at fixed $\lambda$ the differentiated eigenvalue equation paired with the eigenvector gives $\partial_L\rho_L=\rho_L V(L)^2$, using the moving upper limit. Implicit differentiation at the root gives the second formula.

These differentiations follow also by extending the integral equations slightly past the endpoint, using their right sides (dividing by $\rho_L$ for the eigenfunction). The scaled solutions are analytic in length in $L^2$ and continuously differentiable in position by convolution with the Lipschitz kernels; the integral representations allow differentiation at fixed interior positions and passage to endpoint values.

At a crossing, therefore,
$$
 \frac{\Delta'}{\ell_s}=\frac{V(L)^2}{2\gamma M}-\frac{U(L)^2}{E_L}.
$$
Positivity at every coincidence would suffice for uniqueness. Both terms are positive individually, which does not settle their difference.

\newpage

# Numerical diagnostics

**Independent geometry.** The script **audit.py** integrates the flight law in angle and against the triangular difference weight for a pair of cells. Across three mesh widths, six separations and the three time moments, all 54 comparisons with the second primitives differed by less than $10^{-10}$. Independently separating the chord and axial slope recovered mass one and the three moments on page 4. The limiting difference evaluated by quadrature was about $0.1955537100$, consistent with the series enclosure.

**Direct exponential tilt.** The script **compare.py** uses piecewise linear product integration and angular quadrature of the exponential increment. It solves for the escape root directly and computes transmission from first-hit flux. Some extrapolations from $n$ and $2n$ panels are:

\begin{center}
\begin{tabular}{rrrr}
$L$ & $n$ & $T$ & $\Delta$ \\ \hline
1 & 80 & 0.671984 & $-0.70242$ \\
8 & 80 & 0.225263 & $-0.41718$ \\
32 & 256 & 0.072654 & $-0.14770$ \\
64 & 512 & 0.038545 & $-0.03860$ \\
96 & 768 & 0.026280 & $+0.01283$ \\
128 & 1024 & 0.019948 & $+0.04377$ \\
256 & 2048 & 0.010171 & $+0.10115$
\end{tabular}
\end{center}

Before extrapolation the mesh shift in the difference at 96 exceeded $0.049$, larger than the apparent signal. These numbers are not certificates.

For $L=1,8,32,86$ we also checked $T'$ and $\gamma'$ from page 25 against centered differences in length. After two-grid extrapolation the relative discrepancies were below $4\cdot10^{-8}$ in this run. These are checks of factors and signs, not derivative bounds.

\newpage

# Related results and scope

[Comets, Popov, Schütz and Vachkovskaia](https://arxiv.org/abs/math/0612799v4), equation (3), give the general random-reflection transition density. Their [finite random tube paper](https://arxiv.org/abs/1004.1206v1), Theorems 2.9 and 2.10, treats lifetimes, crossing probabilities and conditional times under invariance and geometric hypotheses. The Milne length discussed there uses a mean lifetime after injection. The present escape observable is a **late-time exponential rate**, not that mean.

The steady calculation has an extensive history. See [Yamamoto, Hara and Hirose](https://doi.org/10.1143/JPSJ.49.1157) on asymptotic free molecular flux in a long circular tube and [Matuda](https://doi.org/10.3131/jvsj2.58.311) on the history of Clausing's equation (indexed abstracts checked). We do not claim priority for a steady long-tube expansion. [Lee and coauthors](https://arxiv.org/abs/2612.28149v1) discuss finite-length conductance, geometry and accommodation. A conductance approximation alone is insufficient to resolve the small difference here.

## Remaining question

We found no earlier statement or answer for the number of equalities in the pair of experiments on page 2. A solution could prove a crossing direction directly, or combine global estimates with interval tests that cover the remaining lengths and isolate roots. A disproof could certify additional disjoint crossings or rigorously identify an additional contact.

The unit-speed condition matters even for the initial ensemble. Introducing arbitrarily slow molecules can alter late survival, and introducing specular reflections can permit unusually many consecutive grazing flights of a related direction. Neither change is allowed. The question has no adjustable wall accommodation, surface pattern or cross-section.
