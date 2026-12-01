# A dimension-independent pinching estimate

**Theorem.** Let $M^n\subset S^{n+1}(1)$ be a complete smooth minimal hypersurface without boundary. If $S=|h|^2$ is constant and $S>n$, then
$$
 S>\frac85\,n .
$$
This includes closed hypersurfaces. The certified endpoint is $t_0=3/8$ for $t=(S-n)/S$. All norms below count ordered indices. The proof has four outer spectral variables independent of dimension. The [certificate report](REPORT_CODEX_GAP.md) gives the exact run output and reproduction command.

## 1. Curvature identities and the maximum principle

Work in a principal orthonormal frame at the point in question. Write $\lambda_i$ for the eigenvalues of the second fundamental form, $f_j=\sum\lambda_i^j$, $H_{ijk}=h_{ij;k}$, and $K_{ijkl}=h_{ij;kl}$, with the **last** index differentiated last. The trace of $h$ vanishes, $S=f_2$, and Codazzi makes $H$ symmetric in all three slots. Put
$$
 A=\sum\lambda_i^2 H_{ijk}^2,\quad B=\sum\lambda_i\lambda_j H_{ijk}^2,
 \quad C=\sum\lambda_i H_{ijk}^2,\quad D_l=\sum_i\lambda_i^2 H_{iil}.
$$
All unconstrained repeated indices in sums run from 1 to $n$. The two traces of $H$, with weights 1 and $\lambda_i$, vanish by minimality and constancy of $S$.

Here are details of the curvature computation. Use
$$
 R_{sikl}=\delta_{sk}\delta_{il}-\delta_{sl}\delta_{ik}
                 +h_{sk}h_{il}-h_{sl}h_{ik}.
$$
The difference of derivatives in the order $kl-lk$ acts on each covariant slot $i$ by contracting $R_{sikl}$ into that slot. Using Codazzi, commute in $\sum_k h_{ik;jk}$. The reversed term is zero by the derivative of minimality. The curvature terms in a diagonal frame are diagonal, with entry $\sum_k(\lambda_i-\lambda_k)(1+\lambda_i\lambda_k)=(n-S)\lambda_i$. Hence
$$
 \Delta h=(n-S)h,\qquad |H|^2=S(S-n)=tS^2,\qquad t=1-n/S.
$$
The second formula follows by differentiating $S$ twice.

For clarity the next Bochner calculation is included. To compare $\sum_l h_{ij;kll}$ with $(\Delta h_{ij})_{;k}$, first differentiate the commutator on $h$ in $l$, then commute on the three-tensor $h_{ij;l}$. After contraction with $H_{ijk}$, the four equal curvature terms on the first two slots total $4(|H|^2+B)$. Indeed each is
$$
 \sum H_{ijk} H_{sjl}R_{sikl}
 = |H|^2+B-\sum_j\big[(\sum_i H_{iij})^2+(\sum_i\lambda_iH_{iij})^2\big].
$$
The curvature on the third slot gives $(n-1)|H|^2-A$ by Gauss. The differentiated curvature contributes $2(B-A)$, since $\sum_l R_{sikl;l}=(\lambda_i-\lambda_s)H_{sik}$, again by Codazzi and minimality. Applying $\Delta |H|^2=0$ now gives the Peng–Terng identity
$$
 |K|^2=S(S-n)(S-2n-3)+3(A-2B).
$$

Let $U=\operatorname{Sym}K$, where symmetrization averages permutations. By Codazzi and the commutator, $K=U$ off the index patterns $iikk$ with $i\ne k$. On the six permutations there are two values, each three times, with
$$
 K_{iikk}-K_{kkii}=r_{ik}=(\lambda_i-\lambda_k)(1+\lambda_i\lambda_k).
$$
Consequently $|K|^2-|U|^2=\tfrac34\sum_{ik} r_{ik}^2$. Minimality, the Hessian of $S$, and the derivative of $|H|^2$ give respectively
$$
 \sum_i U_{iikl}=-\tfrac12 tS\lambda_k\delta_{kl},\qquad
 \sum_i\lambda_i U_{iikl}=-\sum_{ij}H_{ijk}H_{ijl}
       -\tfrac12\delta_{kl}(S+\lambda_k f_3-S\lambda_k^2),\qquad
 \sum_{ijk}H_{ijk}U_{ijkl}=-\tfrac32\lambda_l D_l.
$$
Indeed the first two corrections are the sums of $r_{ik}/2$ with the respective trace weights. For the last, $\sum H_{ijk}K_{ijkl}=0$ and the correction is $3\sum_i H_{iil}r_{il}/2$, equal to $3\lambda_lD_l/2$ by the two zero traces of $H$.

Choose $k=7/5$ and $F=S f_4/4-k f_3^2/6$. At a maximum $\nabla F=0,\ \Delta F\le0$. In the complete case $F$ is bounded above, and Ricci is bounded below by Gauss and bounded $S$. Apply the standard Omori–Yau Laplacian maximum principle. Along its sequence, the gradient tends to zero and the Laplacian has nonpositive upper limit. In fixed dimension the ordered principal curvatures, $H$ and $K$ are bounded by the identities just proved. Choose diagonal frames and take a convergent subsequence of their arrays. All the following conditions hold exactly on the limiting arrays. A choice of local unit normal suffices, since $F$ is even.

## 2. Dimensionless variables

Write
$$
 \tau=1/n,\quad x_i=\lambda_i/\sqrt S,\quad y=H/(\sqrt t\,S),
 \quad u=U/S^{3/2},\quad m_j=\sum_i x_i^j,\quad p=m_3,\quad h=m_4.
$$
Hereafter $h$ as a scalar denotes $m_4$. We have $\sum x_i=0,\ \sum x_i^2=\|y\|^2=1$. Set
$$
 \phi_i=x_i^2-px_i-\tau,\quad v=\sum\phi_i^2=h-p^2-\tau,\quad
 W=\sum x_i^2\phi_i^2,\quad Q=(v+4W)/6.
$$
The vectors $1,x,\phi$ are mutually orthogonal. Define
$$
 a=\sum x_i^2 y_{ijk}^2,\quad b=\sum x_i x_j y_{ijk}^2,\quad c=\sum x_i y_{ijk}^2,
 \quad d_l=\sum_i x_i^2y_{iil},\quad z=a+2b,\quad j=\sum_l x_l^2 d_l^2 .
$$
The normalized curvature identity becomes
$$
 P=|u|^2=t(2t-1)+3t(a-2b)-\tfrac32 v-(3t-\tfrac32t^2)\tau. \tag{1}
$$
In fact $\sum r_{ij}^2/(2S^3)=h-p^2-(1+t)/S=v+t^2\tau$.
The gradient condition and the Laplacian condition give
$$
 \sum_i(x_i^3-kp x_i^2)y_{iil}=0,\qquad
 L_F=2a+b-2kp c-3k\sum_l d_l^2-h+kp^2\le0. \tag{2}
$$
For the calculation differentiate $\operatorname{tr}((h_{ij})^s)$, meaning the trace of the matrix power. Its first derivative is $s\operatorname{tr}(h^{s-1}\nabla h)$ in matrix notation. The product rule gives $\Delta f_3=3(n-S)f_3+6C$ and $\Delta f_4=4(n-S)f_4+4(2A+B)$, with $\nabla_l f_3=3D_l$. This yields $\Delta F=t S^4 L_F$.

## 3. The polynomial multiplier bound and its optimization

Identify a vector with its diagonal matrix when used as a two-tensor. Put $T(X,Y)=\operatorname{Sym}(X\otimes Y)$. Contraction of the six placements of a pair gives
$$
 6\langle T(X,Y),T(Z,H)\rangle
 =(X\cdot Z)(Y\cdot H)+(X\cdot H)(Y\cdot Z)+4\sum_iX_iY_iZ_iH_i. \tag{3}
$$
The first two terms pair the same two slots. Each of the four crossed placements requires all four diagonal indices to coincide.

Here is also a symbolic optimum for *all* degree-two multipliers, including repeated spectra. Take the six rows $T(X,Y)$ with $X=1,x$ and $Y=1,x,x^2$. Let $M$ be their Gram matrix from (3) and $B_0$ the column of contractions with $u$. Their two rows of contractions against a test polynomial $Y$ are
$$
 -\tfrac t2\sum x_iY_i,\qquad
 \tfrac12\sum Y_i(x_i^2-px_i-(1-t)\tau)-t\sum_iY_i\sum_{ab}y_{abi}^2 .
$$
Thus only $m_0,\ldots,m_6,1,c,a$ enter. For any maximal independent principal submatrix indexed by $I$, optimal coefficients there are $M_I^{-1}(B_0)_I$, with zero elsewhere. The exact lower bound is $-\det\left(\begin{smallmatrix}0&(B_0)_I^T\\(B_0)_I&M_I\end{smallmatrix}\right)/\det M_I$. This follows by completing the square in $2s^TB_0-s^TMs$. Dependent rows have matching right-hand sides since the contractions are genuine. Equivalently $P\ge B_0^TM^+B_0$. This formula specifies the coefficients by rational operations separately on every rank stratum and requires no regularization.

Explicitly drop the duplicate $T(x,1)=T(1,x)$ and order the remaining rows by the pairs of powers $(0,0),(0,1),(0,2),(1,1),(1,2)$. In that basis the upper triangle of $6M$ and the right-hand side are
$$
 \begin{pmatrix}
 2n(n+2)&0&2n+4&4&4p\\
 &n+4&(n+4)p&4p&1+4h\\
 &&(n+4)h+1&4h&p+4m_5\\
 &&&2+4h&2p+4m_5\\
 &&&&h+p^2+4m_6
 \end{pmatrix},\qquad
 B_0=\begin{pmatrix}0\\-t/2\\-tp/2\\-tc\\(v+t\tau)/2-ta\end{pmatrix}.
$$
This supplies the full five-coefficient symbolic optimizer from the preceding determinant formula. The actual certificate below needs only selected directions in this space.

A smaller family already suffices for the certificate. Set $T=T(x,\phi)$, $R=T(x,1)$, and choose $0\le L\le2$. Formula (3) gives
$$
 |T|^2=Q,\quad |R|^2=(n+4)/6,\quad \langle T,R\rangle=2v/3,
 \quad \langle u,T\rangle=v/2-t(a-pc-\tau),\quad \langle u,R\rangle=-t/2 .
$$
Optimize the coefficient of $R$ after subtracting $LT$. There is also an orthogonal test $Y=\operatorname{Sym}(y\otimes (x_ld_l)_l)$. Its norm squared is at most $j$, because symmetrization is an orthogonal projection. The two traces of $y$ give $\langle R,Y\rangle=0$ and $\langle T,Y\rangle=j/2$ by placing the last slot in either factor. The third trace constraint on $u$ gives $\langle u,Y\rangle=-3j/2$. Orthogonal projection of $u-LT$ now yields
$$
 P\ge L v-2Lt(a-pc-\tau)-L^2Q
 +\frac{6\tau}{1+4\tau}(t/2+2Lv/3)^2+\frac{(3+L)^2}{4}j. \tag{4}
$$
Terms with $j=0$ follow directly by omitting the zero test.

The verifier may also use $LT+N T(x,x)$ in this same degree-two space. Set $Q_c=2\sum_i x_i^3\phi_i/3$ and $Q_x=(1+2h)/3$. By (3) these are the cross Gram entry and the squared norm of $T(x,x)$. Its pairings with $u,R,Y$ are $-tc,2p/3,0$, respectively. In (4) this adds $-2tNc-2LNQ_c-N^2Q_x$ to the right-hand side and replaces $Lv$ in the trace square by $Lv+Np$. The basic test has $N=0$.

## 4. Cubic trace estimates

Use the nonnegative weights $y_{ijk}^2$ of total mass one on ordered triples. Write $s=x_i+x_j+x_k$. Then $c=\mathbb E s/3,\ z=\mathbb E s^2/3$. Split the components into the group of triples with three distinct indices and groups indexed by $l$, containing the permutations of $iil$. A pure triple $lll$ belongs to group $l$. In each group, $a,b,c,z$ mean the corresponding contributions to the full expectations. Write $N_l=\sum_i M_i y_{iil}^2$ with $M_l=1$, $M_i=3$ for $i\ne l$. Distinct triples together with these groups exhaust the norm. Only group $l$ contributes to $d_l$.

Fix $l$, write $X=x_l,\ r=X^2,\ f=r-pX-\tau,\ D=1+2\tau+2r$, and define
$$
 V_l=v+2 f^2/D,\qquad \omega_l=(1+2\tau)/D,\qquad
 B_l=X+2(k-1)p-4Xf/D.
$$
For every real $s_0$, the following two estimates hold:
$$
 3d_l^2\le V_l N_l,\qquad
 \frac13\sum_i M_i(2x_i+X-s_0)^2y_{iil}^2
 \ge \left(4\omega_l+\frac{(B_l-s_0)^2}{V_l}\right)d_l^2. \tag{5}
$$
Here is a proof also giving the convention at zero. For row coordinates $q_i$ with norm $\sum M_iq_i^2$, contraction by a vector $H$ has coefficients $H_i/\sqrt{M_i}$ in orthonormal coordinates. For $H=\sqrt\tau\,1,x,\phi$, three times their Gram matrix is
$$
 \operatorname{diag}(1,1,v)+2(\sqrt\tau,X,f)^T(\sqrt\tau,X,f).
$$
The leading block has inverse $I-2ee^T/D$ with $e=(\sqrt\tau,X)^T$. The last Schur complement equals $V_l$. On $q_i=y_{iil}$ the contractions equal $(0,0,d_l)$. On $q_i=(2x_i+X-s_0)y_{iil}$ they equal $(0,2d_l,[X+2(k-1)p-s_0]d_l)$ by (2). Projecting in the two blocks proves (5). If $V_l=0$, then $d_l=0$, and the lower bound zero suffices. The verifier never divides by $V_l$.

Orient the normal so that one coordinate $m\ge0$ has largest absolute value. Its index is called the distinguished index. Write
$$
 R_0=m^2,\quad u_2=1-R_0,\quad u_3=p-m^3,\quad u_4=h-m^4,
 \quad w=\sqrt{\min(R_0,u_2,\sqrt{u_4})}.
$$
All other coordinates have absolute value at most $w$. In particular the entire spectrum lies in $[-w,m]$. A further upper bound $3d_l^2\le V_l^*N_l$ is available. If $D_*=(kp-m)u_2-u_3\ne0$, take
$$
 V_l^*=\min\left(V_l, \frac{(m+w)^2u_2(u_2u_4-u_3^2)+2r(X-m)^2(u_2X-u_3)^2}{D_*^2}\right). \tag{6}
$$
Otherwise take $V_l^*=V_l$. In fact $g(x)=x(x-m)(u_2x-u_3)$ contracts against $y_{iil}$ to $D_*d_l$ by (2). In its squared norm, the distinguished term vanishes and $\sum_i g(x_i)^2\le(m+w)^2u_2(u_2u_4-u_3^2)$, by expanding the remaining squared centered factor with weights $x_i^2$. Apply weighted Cauchy–Schwarz with $3/M_i=1+2\delta_{il}$. This proves (6).

One more projection uses the gradient directly. Put
$$
 g(x)=x^3-kp x^2-\tau(1-k)p-(h-kp^2)x .
$$
The vector of its values is orthogonal to $1,x$ and has zero contraction with the row $y_{iil}$. The same leading-block Schur complement used in (5), now for the two vectors $\phi,g$, has diagonal entries $V_l$ and $B=\|g\|^2+2g(X)^2/D$ and off-diagonal entry $C=3Q_c/2-kpv+2f g(X)/D$. Here
$$
 \|g\|^2=m_6-2kp m_5+k^2p^2h-\tau(1-k)^2p^2-(h-kp^2)^2.
$$
Consequently $V_l^*$ can be decreased to $\min(V_l^*,V_l-C^2/B)$ when $B>0$. If $B=0$, positivity gives $C=0$ and this subtraction is omitted. This also proves that a row with $C^2>BV_l$ is impossible, regardless of its cubic mass.

## 5. The scalar exclusion test

Fix $L\in[0,2]$ and $0\le\alpha\le4+4L/3$. Subtract the right side of (4) from (1), divide by $t>0$, and subtract $\alpha L_F$. The result must be nonnegative. Its value is
$$
 H+\chi a+2(\alpha k-L)p c-\beta z
     +\sum_l(3\alpha k-Jr)d_l^2,\tag{7}
$$
where the $r$ inside the sum means $x_l^2$, and
$$
 \begin{split}
 \beta&=3+\alpha/2,\quad \chi=6+2L-3\alpha/2,\quad J=(3+L)^2/(4t),\\
 H&=2t-1+\alpha(1-k)p^2+\alpha v
 -[(3/2+L)v-L^2Q]/t\\
 &\quad +(\alpha-3+3t/2-2L)\tau
 -6\tau(t/2+2Lv/3)^2/[t(1+4\tau)] .
 \end{split}
$$
For an additional multiplier $N$ as above, replace $(\alpha k-L)p$ throughout the linear term and all centers by $(\alpha k-L)p+N$. Add $(2LNQ_c+N^2Q_x)/t$ to $H$ and use $Lv+Np$ in its trace square. The following formulas are written for $N=0$ with these substitutions understood for other choices.

We give upper bounds for (7) per unit group mass. In particular, all groups use the **same** $L,\alpha$ at a given spectral point.

Put $e(X)=(m-X)(X+w)\ge0$. Using $X^2=(m-w)X+mw-e(X)$ and completing the square in $s$ gives center and additive constant
$$
 s_0=[(\alpha k-L)p+\chi(m-w)/2]/\beta,\qquad
 C_0=\chi mw+\beta s_0^2/3 .
$$
The three-distinct group has upper bound
$$
 H+\min\{C_0,\ \chi/3+(\alpha k-L)^2p^2/(3\beta)\}.\tag{8}
$$
The second bound uses $a\le1/3$ per unit mass for distinct indices, since their squared eigenvalues sum to at most one. The verifier sharpens the numerator $\chi$ in this second bound to $\chi\min(1,R_0+\sqrt{2u_4})$. The three largest squared eigenvalues include the distinguished one, and the next two have sum at most $\sqrt{2u_4}$ by Cauchy–Schwarz.

For a repeated group, one may retain a fraction $0\le q\le1$ of the exact identity $a=z/2-Xc+rN_l/2$ within that group. It follows by expanding $s=2x_i+X$, with $a$ per triple equal to $(2x_i^2+r)/3$. Bound the remaining fraction of $a$ by the preceding secant inequality, retaining at least $e(X)/3$ per unit mass. For any $q$ such that $b_0=\beta-q\chi/2>0$, put
$$
 s_q=\frac{(\alpha k-L)p+\chi[(1-q)(m-w)-qX]/2}{b_0},\qquad
 C_q=b_0 s_q^2/3+\chi[(1-q)mw+qr/2-(1-q)e(X)/3].
$$
The remaining negative square has coefficient $-b_0/3$ on $\sum_i M_i(2x_i+X-s_q)^2y_{iil}^2$. Apply (5) and (6). An upper bound per unit mass of this group is
$$
 H+C_q+\tfrac13\max\{0,\min[A_lV_l-b_0(B_l-s_q)^2,\ A_l V_l^*]\},\qquad
 A_l=3\alpha k-4b_0\omega_l-Jr.\tag{9}
$$
Indeed a negative net coefficient of $d_l^2$ contributes at most zero. For a positive net coefficient, apply either of the two upper bounds on $d_l^2/N_l$, dropping the negative square when using (6). If $V_l>0$, the positive part of the first alternative inside the minimum can also be multiplied by $V_l^*/V_l$: apply the sharper norm bound to the full net coefficient of $d_l^2$. If $V_l=0$, (9) also bounds the contribution. The choices $q=0,1,1/2$ are sufficient for the check. They can differ between groups because (9) already bounds each group's contribution to the same expression (7).

For fixed spectral data the bounds (8) and (9) are nondecreasing in $t>0$. Indeed $Q\le v/2$: the unit vectors $x,\phi/\sqrt v$ are orthogonal, so their coordinate products have sum zero and absolute sum at most one. The sum of squares of the products is at most $1/2$, by separating their positive and negative parts. This proves $W\le v/2$, including $v=0$. Thus $(3/2+L)v-L^2Q\ge0$. In the last line of $H$ the combined coefficient of $t$ is $\tfrac32\tau(1-1/(1+4\tau))\ge0$, and the coefficient of $1/t$ is nonpositive. For a nonzero $N$, the code first verifies $(L^2/2-3/2-L)v+2LNQ_c+N^2Q_x\le0$ on the entire box. This gives the same sign of the inverse-$t$ term after the substitution, and $Lv+Np$ is independent of $t$. Finally $J$ decreases as $t$ increases. Consequently strict negativity at the certified endpoint excludes every $0<t\le t_0$.

## 6. Spectral constraints and the verifier

The four outer variables are $(m,p,h,\tau)\in[0,1]\times[-1,1]\times[0,1]\times[0,1/3]$. The inner variable $X$ is either $m$ or lies in $[-w,w]$. These bounds include all $n\ge3$. All radicals in the test are nonnegative roots of polynomial expressions, so this is a fixed-dimensional semialgebraic problem, including its continuous face $\tau=0$. No division by $\tau$ is needed.

The normalized measure $\sum_i x_i^2\delta_{x_i}$ is a probability measure with moments $m_2,\ldots,m_6$ through degree four. Its Hankel matrix is positive semidefinite by integrating squares, as is the matrix for any subcollection of atoms. Here is precisely how the verifier controls the two higher moments without assigning them independent ranges. Their combination $W=\sum x_i^2(x_i^2-px_i-\tau)^2$ satisfies
$$
 0\le W\le\min\{v/2,\ R_0\phi_m^2+w^2(v-\phi_m^2)\},
 \qquad \phi_m=R_0-pm-\tau.
$$
The second bound splits off the distinguished coordinate. For the additional multiplier and the cubic gradient projection, write $u_5=m_5-m^5$ and use $|u_5|\le w u_4$ and $m^6\le m_6\le m^6+w^2u_4$. Cauchy–Schwarz for $x$ and $x^2$ after subtracting their means on the tail with weights $x_i^2$ gives
$$
 |u_2 u_5-u_3u_4|^2\le (u_2u_4-u_3^2)(u_2w^2u_4-u_4^2).
$$
This is the covariance minor of the tail Hankel matrix with the preceding sixth-moment upper bound. Additionally $|Q_c|\le 2\sqrt{hW}/3$ by Cauchy–Schwarz on $x^2,x\phi$. Formula (6) similarly bounds a sixth-degree square by the conditional variance on the remaining atoms. These bounds preserve correlations between $m_5$ and $m_6$.

For each subcollection, write $s_j=\sum x_i^j$ over that subcollection. The checks use
$$
 s_3^2\le s_2s_4,\qquad s_4\le s_2^2,\qquad 2s_2s_4-s_3^2\le s_2^3 .
$$
The first is the order-one Hankel minor. For the last, normalize to $s_2=1$. Then $s_4-s_3^2=\sum_{i<j}x_i^2x_j^2(x_i-x_j)^2\le2\sum_{i<j}x_i^2x_j^2=1-s_4$. Scaling and the zero case finish the proof. In particular $0\le v\le(1-p^2)/2-\tau\le1/2$. On every tail, $s_4\le R_0s_2$ because $x_i^2\le R_0$ throughout. The code applies these conditions to the full spectrum, the remainder after removing $m$, and the remainder after removing both $m$ and an independently indexed $X$. Equal-valued coordinates may have distinct indices. Additional bounds are $h\le R_0,\ |p|\le m,\ \phi_i^2\le v(1-\tau-x_i^2)$. The last follows from projection of the $i$-th coordinate vector away from the two orthonormal vectors $\sqrt\tau\,1,x$. This projection also gives $x_i^2+\tau\le1$.

The verifier bisects closed boxes. It discards a box only on a proved infeasibility or when a single choice $L,\alpha$ gives a strictly negative upper endpoint in (8) and a strictly negative upper endpoint in (9) for every possible $X$. The closed inner intervals cover $[-w,w]$, including both ends. The distinguished index is checked separately. After the inner support checks, the secant bound may use the smaller certified upper bound for the magnitude of negative coordinates from the surviving intervals. All earlier norm estimates using the initial $w$ remain valid. The proof uses only the sign of the upper endpoint, with no numerical tolerance. A surviving box at the depth limit makes the program fail. The checks and subdivision rules are in [check_gap.cpp](check_gap.cpp), with the reproducible invocation in [the report](REPORT_CODEX_GAP.md).

For $n=2$, the principal curvatures are $\lambda,-\lambda$ with constant $\lambda^2=S/2>0$. The two independent zero traces of $H_{iil}$ force $H_{11l}=H_{22l}=0$ for each $l$, which exhausts the symmetric cubic in dimension two. Simons then gives $S=n$. For $n=1$ minimality gives $S=0$. For $n\ge3$ the delivered verifier returned COVERED at $t_0=3/8$ on all of $0\le\tau\le1/3$. It visited 9,518,711 boxes and reached maximum depth 38. The point supplied by the maximum principle would satisfy (7), whereas its containing box gives strictly negative upper bounds for every cubic group. Thus $t>3/8$ and $S/n=1/(1-t)>8/5$. This concludes the proof.
