# Twenty instruments are necessary for spherical timing

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

**Theorem.** For [PC-91068](https://github.com/OpenRSI-Foundation/physics-commons/issues/9467) the unrestricted minimum number of tangent Michelsons satisfies
$$
                            20\le N_{\min}\le24 .
$$
The new assertion is impossibility at 19, including repeated sites and arbitrary arm rolls. The minimum within this interval remains open.

## Problem and inputs

For each of $N$ ideal equal-noise instruments at a unit site $n_i$ let $a_i,b_i$ be orthonormal tangent arms and $D_i=a_i a_i^\top-b_i b_i^\top$. The required identity is
$$
 \frac1N\sum_i (D_i:H)^2(\tau+n_i\cdot v)^2
 =\frac25\tau^2\operatorname{tr}(H^2)+
 \frac{22|v|^2\operatorname{tr}(H^2)-24|Hv|^2}{105},
$$
for all $\tau\in\mathbb R$ and $v\in\mathbb R^3$, unit wave directions $k$, and real symmetric trace-free strains $H$ with $Hk=0$. The colon denotes the entrywise inner product.

We use the 24-instrument construction in [our proposal, Sections 4–6](https://github.com/DelicateNorman/spherical-timing-array/blob/0f3b661fd36cae0b88e3a1648913459449b411e1/proof.tex) and the unrestricted lower bound of 19 in [Denis Titov, #11012](https://github.com/DTitovAI/physics-commons-research/blob/43ba8f8d9ce2371684499e9d3e50c5a40059d7cb/pc-91068/proof.md). Rotational restrictions were obtained by [Yue Ma, #12620](https://github.com/OpenRSI-Foundation/physics-commons/issues/12620) and [Titov, #13610](https://github.com/OpenRSI-Foundation/physics-commons/issues/13610). We impose no such restrictions.

At 18 the complementary projection in Titov's argument has rank one. At 19 we retain the inner products of the two-dimensional complementary vectors. We use them in products with positive kernels that mix several angular orders in a single rotation representation. This yields a separating polynomial of degree at most 13 in the site inner product and six in each of two angle cosines. A finite certificate verifies its sign on the entire allowed region.

\newpage

# 1. A second system of unit vectors

We recall the moment and projection reductions in Sections 1–3 of the proposal and Section 1 of Titov's lower bound. Choose arm signs to give right-handed frames $R_i=(a_i,b_i,n_i)$. All entries of
$$
                    D\otimes D\otimes n^{\otimes j},\quad 0\le j\le2        \tag{1}
$$
have empirical averages equal to their rotation averages. Indeed the target is the rotation average by the proposal, Section 2. For fixed delay parameters the difference on any plane of trace-free diagonal strains in a fixed basis is a binary quadratic vanishing on all three zero-eigenvalue lines. It is therefore zero. Diagonalizing and polarizing gives (1). By contraction using $D^2=I-nn^\top$ and $D:D=2$, site polynomials through degree four are integrated exactly.

Put $E=[n]_\times D=ab^\top+ba^\top$ and $C=\sqrt{3/2}\operatorname{Sym}(D\otimes n)$ with symmetrization by averaging over the three placements. Stack rows in orthonormal tensor coordinates,
$$
 \Phi_i=(\sqrt{5/2}D_i,\sqrt{5/2}E_i,\sqrt7\,C_i).
$$
The three blocks have dimensions 5, 5 and 7, using symmetric trace-free tensors of orders two and three. Each of $D/\sqrt2,E/\sqrt2,C$ has unit norm. By rotation averaging on these irreducible spaces the block covariances are scalar, cross terms of unequal orders vanish, and the $D,E$ cross term vanishes by its zero trace. All are covered by (1), so $\Phi^\top\Phi=N I_{17}$.

Assume henceforth $N=19$. Let $K=\Phi\Phi^\top$ and
$$
                  H_0=\frac{19 I_{19}-K}{2}.
$$
Since $K/19$ is a projection with diagonal $17/19$, $H_0$ is the Gram matrix of unit vectors $u_i\in\mathbb R^2$. Thus
$$
             h_{ij}:=u_i\cdot u_j=-K_{ij}/2\quad(i\ne j),
             \qquad |K_{ij}|\le2\quad(i\ne j).                       \tag{2}
$$
Also $H_0\Phi=0$. We use the full Gram condition along with (2).

\newpage

# 2. Coordinates and fixed averages

Use Titov's pair coordinates from Sections 2–3 of his proof. Write
$$
 R_i^\top R_j=R_z(\alpha)R_y(\beta)R_z(\gamma),\quad
 t=\cos\beta=n_i\cdot n_j,\quad x=\cos X,\quad y=\cos Y,
 \quad X=2(\alpha+\gamma),\quad Y=2(\alpha-\gamma).
$$
Use $0\le\beta\le\pi$ and any valid angles at the endpoints. Set
$$
 a=(1+t)^2/4,\quad b=(1-t)^2/4,\quad
 A=ax,\quad B=by,\quad U=a\sin X,\quad V=b\sin Y.
$$
Direct contraction gives
$$
\begin{aligned}
 d=D_i:D_j/2=A+B,\qquad &e=E_i:E_j/2=A-B,\\
 p=E_i:D_j/2=U+V,\qquad &q=D_i:E_j/2=-U+V,\\
 C_i:C_j&=(3t-2)A+(3t+2)B .
\end{aligned}
$$
For the last line expand the placements to get $td+(D_i n_j)\cdot(D_j n_i)$. It follows that the off-diagonal polynomial for $h$ is
$$
 K(t,x,y)=(21t-4)ax+(21t+14)by,\qquad h=-K(t,x,y)/2.                \tag{3}
$$
The domain to be checked is the cube $[-1,1]^3$ subject to $c=4-K^2\ge0$. The diagonal has $K=17$, $h_{ii}=1$. **Only off the diagonal** may $h_{ij}$ be replaced by (3).

Write $\langle\cdot\rangle$ for the average over all ordered pairs, including the diagonal. Define
$$
 z=2abxy,\qquad r=a^2(2x^2-1),\qquad s=b^2(2y^2-1),\qquad L=a^2+b^2+z .
$$
Then the twelve columns used in the certificate and their full means are
$$
\begin{aligned}
 G&=(t,t^2,t^3,t^4,z,tL,t^2 L,r,s,tr,ts,t^2(r+s+z)),\\
 \mu&=(0,1/3,0,1/5,0,0,22/105,0,0,0,0,0).
\end{aligned}                                                       \tag{4}
$$

\newpage

## Removing the diagonal

For clarity, the means follow from
$$
 L=d^2+(p^2+q^2)/2,\quad r+s+z=d^2-(p^2+q^2)/2,\quad r-s=de+pq.
$$
With $i$ fixed, (1) gives rotation averages for $d^2,p^2$ times $1,t,t^2$. In the double sum $q^2$ is treated by exchange. Products $de,pq$ involve one $D_j$ and one $E_j$, so their means with $1,t$ follow as well. Under rotation averaging the Euler angles $\alpha,\gamma$ are independent uniform, with $t$ uniform on $[-1,1]$. Thus $r,s,z$ have zero conditional means. For the empirical mean of $z$ subtract $(1+6t^2+t^4)/8$ from $L$. This proves (4) including the separated $tr,ts$ entries.

Use the following centered off-diagonal polynomials:
$$
       \widetilde G=G+\frac{G(1,1,1)-19\mu}{18}.
$$
Each has zero average on the $19\cdot18$ ordered pairs of different instruments. Three more such polynomials are
$$
 r-s+1/18,\qquad h(ax-by)+1/18,\qquad h(ax+by)+1/18 .                  \tag{5}
$$
Indeed $r-s$ has zero full mean and diagonal value one. The last two entries follow from $H_0\Phi=0$ by taking the inner products with the $E$ and $D$ blocks. In both cases the full sum using $h_{ij}$ is zero and the diagonal value before centering is one.

In particular multiplying the scalar $h$ by suitable kernels gives additional exact constraints. We next give a family of inequalities from the same Gram matrix.

\newpage

# 3. Mixed rotation kernels

For $k=0,1$, take an integer $0\le l\le10$ and a sign $\eta=\pm1$. Use the increasing index list
$$
 \mathcal I=\{0\le m\le l:m\equiv 2k\pmod4\}
$$
with zero removed when $\eta=-1$. For real coefficients $b_m$ take the following vector in the symmetric tensor power of order $2l$ of $\mathbb C^2$. Write $V_m$ for the **sum** of coordinate tensors with $l+m$ first factors and $l-m$ second factors, one copy of each distinct ordering. Define
$$
 W_0=V_0,\qquad W_m=V_m+\eta V_{-m}\quad(m>0),\qquad
 W=\sum_{m\in\mathcal I} b_m W_m .
$$
These raw vectors are orthogonal, with squared norms
$$
 B_m=(2-\mathbf1_{\{m=0\}})\binom{2l}{l+m}.
$$
In particular $\|W\|^2=\sum B_m b_m^2$.

Use the rotation representation $\mathcal R_l$ induced on this space by the usual two-to-one cover. Explicitly the lifts of $R_z(\alpha),R_y(\beta)$ are
$$
 \begin{pmatrix}e^{-i\alpha/2}&0\\0&e^{i\alpha/2}\end{pmatrix},
 \qquad
 \begin{pmatrix}\cos(\beta/2)&-\sin(\beta/2)\\
 \sin(\beta/2)&\cos(\beta/2)\end{pmatrix}.
$$
Conjugation on traceless Hermitian matrices with diagonal $(z,-z)$ and upper entry $x-iy$ gives the corresponding spatial rotations. The sign of a lift disappears at even tensor order. In particular the function
$$
        P(t,x,y)=\Re\langle W,\mathcal R_l(R_i^\top R_j) W\rangle
$$
has diagonal value $\|W\|^2$. The full sum of $h_{ij}^k P$ is nonnegative. It is the squared norm of
$$
                \sum_i u_i^{\otimes k}\otimes\mathcal R_l(R_i)W ,
$$
with exponent zero denoting scalar one. Consequently
$$
                h^k P+\|W\|^2/18                                    \tag{6}
$$
has nonnegative off-diagonal average. The product with $h$ uses the same complementary vectors for all instruments at once.

\newpage

## Explicit polynomials

For $m\ge |n|$ among the indices or their negatives define
$$
 R_{mn}(t)=\sum_{j=0}^{l-m}(-1)^j
 \binom{l-n}{l-m-j}\binom{l+n}{j}
 \left(\frac{1+t}{2}\right)^{(m+n)/2+l-m-j}
 \left(\frac{1-t}{2}\right)^{(m-n)/2+j}.
$$
Here $m\ge0$. For the middle rotation the raw matrix entry from $V_n$ to $V_m$ equals
$\binom{2l}{l+n}R_{mn}$. Indeed for each input string choose $j$ of its $l+n$ first factors to become second factors, and $m-n+j$ of the remaining type to become first factors. The sign is $(-1)^{m-n+j}=(-1)^j$. The number of input strings supplies the binomial prefactor. This explains why that prefactor uses the **input** index when $m\ge n$.

For $m\ge n\ge0$ in $\mathcal I$ put $p=(m+n)/4$, $q=(m-n)/4$, and let $T_j(\cos\theta)=\cos(j\theta)$. Write
$$
 \begin{aligned}
 U_{mn}={}& R_{mn}(t)T_p(x)T_q(y)\\
          &+\mathbf1_{\{n>0\}}\eta R_{m,-n}(t)T_q(x)T_p(y),\\
 P_{mn}={}&(2-\mathbf1_{\{m=0\}})\binom{2l}{l+n} U_{mn}.
 \end{aligned}                                                      \tag{7}
$$
Extend $P_{mn}$ by symmetry. Then $P=\sum b_m b_n P_{mn}$ with both orders counted.

To verify this, the raw middle matrix is symmetric on the even indices since inversion negates the angle and every relevant sine exponent is even. Simultaneous negation of both indices gives the same matrix entry by swapping first and second factors. The two outer rotations supply phases whose real parts are $\cos(m\alpha+n\gamma)$ and $\cos(m\alpha-n\gamma)$ for the two sign patterns. Symmetrizing the first cosine in $m,n$ gives $T_p(x)T_q(y)$ and the second gives $T_q(x)T_p(y)$. When $n=0<m$, only the pair of output signs is used. When both vanish there is one term. These cases give (7), including its normalization.


\newpage

# 4. The separating polynomial

Use the attached [witness.json](witness.json) with common scale $Q=10^{11}$. Form a polynomial $F(t,x,y)$ as follows.

* Divide the twelve integers in **base** by $Q$ and take the dot product with $\widetilde G$.
* For each **fixed** row $(k,l,m,\eta,w)$ add $(w/Q)(h^k U_{mm}+1/18)$. The three allowed index tuples $(0,4,4,-1)$, $(1,2,2,-1)$ and $(1,2,2,1)$ correspond exactly to (5).
* Each of the 28 **positive** rows $(k,l,\eta,\mathbf v)$ adds (6) with $b_m=v_m/Q$ in the increasing order of $\mathcal I$. All these contributions are added with coefficient one. Negative entries within $\mathbf v$ are allowed because the entire quadratic form comes from one squared norm.

By construction the off-diagonal average of $F$ is nonnegative for any solution at 19. The certificate below proves
$$
 F(t,x,y)<0\quad\text{if}\quad -1\le t,x,y\le1,\qquad 4-K(t,x,y)^2\ge0.    \tag{8}
$$
This is the contradiction. In particular there is no restriction to separate sites or to a generic chart.

The dimensions needed for the sign test are small. For (7) the degree in $t$ is at most $l$, and each cosine polynomial has degree at most five. Multiplication by $h$ adds at most three in $t$ and one in either cosine. Thus $(13,6,6)$ bounds the degrees of $F$ by variable. The constraint polynomial $c$ has degrees at most $(6,2,2)$.

The numerical search imposed sampled constraints and added positive kernels using negative eigendirections of empirical rotation matrices. Search precision, optimality and the choice of sample points play no role in (8).

\newpage

# 5. Checking all rotations

Run [verify.py](verify.py) with the instructions in the accompanying README. It forms $F,c$ over the rationals and checks (8) using the common tensor Bernstein degrees $(13,6,6)$. First map the unit cube to $[-1,1]^3$ by $u\mapsto2u-1$ in each variable. In univariate degree $d$ a power $u^j$ contributes $\binom ij/\binom dj$ at Bernstein index $i$. This follows from the binomial theorem. Apply that conversion along all three axes.

## Upper bounds by integers

For each polynomial separately divide all coefficients by their largest absolute value and multiply by $2^{49}$, a positive rescaling. Round every new coefficient **upward** to an integer. The two resulting arrays give upper bounds in the common nonnegative basis. If a box is inconclusive, split it at the midpoint of one coordinate, cycling through $t,x,t,y$. Repeated adjacent averages form the two de Casteljau triangles for restriction of the Bernstein coefficients to the children. At each step use integer ceiling $(a+b+1)\mathbin{//}2$ with floor division. This preserves upper bounds even for negative integers. Every value remains within $\pm2^{49}$, so these averages are safe in signed 64-bit arithmetic. Conversion and the later product comparisons use unbounded integers or exact rationals.

Let $p_i,c_i$ denote the two arrays on one box. If $\max c_i<0$ there is no feasible point. If $\max p_i<0$ the conclusion holds throughout. Otherwise require $c_i<0$ whenever $p_i\ge0$ and set
$$
                     L=\max_{p_i\ge0} p_i/(-c_i).
$$
If $-p_j>Lc_j$ for every $c_j>0$, choose $\lambda>L$ sufficiently close to $L$. Then $p_i+\lambda c_i<0$ for every index. The Bernstein partition of unity implies the same strict sign for the rescaled polynomial combination, proving (8) on that box. If the test fails subdivide. Failure at the depth limit is an error.

This gives 2,610 terminal boxes with maximum depth 20. Together with the earlier exclusion through 18 and the existing example at 24 it proves the theorem. This certificate is specific to 19, and gives no exclusion at 20.

\newpage

# 6. A second calculation

The supplementary [cross.py](cross.py) evaluates the rotation coefficients without the ordered-index formula (7). It then reconstructs the entire polynomial in Bernstein coordinates and checks its sign with a separate tree, without rounding.

For $b=\tan(\beta/2)$, fix a single output string with $l+m$ first factors. The sum of entries to this string over all inputs with $l-n$ second factors equals the coefficient of $w^{l-n}$ in
$$
                  (1-bw)^{l+m}(b+w)^{l-m}/(1+b^2)^l .
$$
This uses the two rows of the rotation matrix in Section 3. Multiplying by $\binom{2l}{l+m}$ sums over output strings. Now use both positive and negative weights in the vector $W$ and include the real part of the phases
$$
            e^{i(m+n)X/4} e^{i(m-n)Y/4}.
$$
This computation uses no ordering of the two weights and no Jacobi or Chebyshev coefficients. It gives an independent check of the mixed terms and their normalization.

Choose the fourteen arguments $b=i/3$ for $0\le i\le13$, and use the same half-angle tangent rule with seven values for each of $X,Y$. The cosines and sines are rational and the cosines distinct on each axis. All $14\cdot7\cdot7=686$ values agree exactly with the polynomial of Section 4. The test uses the polynomial (3) throughout, including outside the physical off-diagonal region.

Inverting the three Bernstein evaluation matrices over the rationals gives the two coefficient arrays. After clearing denominators use direct binomial sums for midpoint subdivision. For example, on the left child a line of coefficients $a_j$ in degree $d$ becomes
$$
          2^{d-i}\sum_{j=0}^i\binom ij a_j,\qquad 0\le i\le d,
$$
with a harmless common scaling by $2^d$. Reversing the line and the outputs gives the right child. Cycling through $y,t,x,t$ gives 996 terminal boxes at maximum depth 17. All are separated. Eight further tests check rejection of malformed or insufficient certificates.

The numerical design search at larger sizes is inconclusive. Neither certificate treats an unknown instrument count as a continuous parameter.
