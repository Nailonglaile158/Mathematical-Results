# Exact capacity of a square grid under horizontal and vertical strip constraints

**Nailonglaile158 · Research note · Draft**

How many ones fit in a binary square matrix if every strip of consecutive rows or columns has a prescribed capacity? Boundary effects matter even for a 3 × 3 grid. If any two consecutive rows contain at most three ones, six ones would force the first and last rows to be full. Then any two consecutive columns contain four ones, a contradiction.

## 1. Result

Let the side length be $b$, let $1\le w\le b$ be an integer, and take an integer $0\le r\le bw$. A strip consists of any $w$ consecutive rows, or any $w$ consecutive columns. There is no wraparound. Each cell holds at most one point. Write $b=qw+s$ with $0\le s<w$, and put $h=(q+1)s$.

**Theorem.** The largest total number of points subject to the per-strip bound $r$ is

$$
K(r)=qr+\min\left\{r,sb,\left\lfloor\frac{qr+h^2}{2q+1}\right\rfloor\right\}.
$$

Some maximizing configuration has exactly $r$ points in **every** strip.

Equivalently, for a prescribed $0\le k\le b^2$, the smallest achievable worst strip count is

$$
R(k)=\max\left\{\left\lceil\frac{k}{q+1}\right\rceil,
\left\lceil\frac{k-sb}{q}\right\rceil,
\left\lceil\frac{(2q+1)k-h^2}{2q(q+1)}\right\rceil\right\}.
$$

Indeed, deleting points preserves feasibility, so $R(k)\le r$ exactly when $k\le K(r)$. Solving the three bounds gives the displayed inverse.

## 2. Upper bound

Use zero-based indices. Cover an axis with $q$ disjoint strips and a remainder of $s$ rows. This gives $k\le qr+\min(r,sb)$. Let $H$ be the union of the intervals $[jw,jw+s)$ for $0\le j\le q$. The complement of each individual interval tiles with $q$ strips. Each interval thus accounts for at least $k-qr$ points. The rows indexed by $H$ contain at least $(q+1)(k-qr)$ points, and so do the corresponding columns. Their intersection has at most $h^2$ cells. Therefore

$$
2(q+1)(k-qr)\le k+h^2.
$$

This proves the third bound. For $s=0$ the ordinary tiling bound suffices.

## 3. Construction with simultaneous equality

Put $D=2q+1$, $l=b-h=q(w-s)$, $a=(q+1)s^2$ and $c=bw-q(w-s)^2$. Then $c-a=Ds(w-s)$. Split each axis into $H$ and its complement. In the four resulting rectangles use the totals

$$
\begin{pmatrix}X&Z\\ Z&Y\end{pmatrix}.
$$

Choose the following integer values.

- If $r\le a$, take $X=(q+1)r$ and $Y=Z=0$.
- If $a<r<c$, divide $q(r-a)=Dj+\delta$ with $0\le\delta<D$. Take $X=h^2-\delta$, $Z=q(r-a-j)$ and $Y=0$.
- If $r\ge c$, take $X=h^2$, $Z=hl$ and $Y=q(r-c)$.

In the middle case $s\ge1$, so $h^2\ge D-1$. For $d=r-a$, the function $d-\lfloor qd/D\rfloor$ is nondecreasing from zero to $(q+1)s(w-s)$ as $d$ runs from zero to $c-a$. Thus $0\le Z\le hl$. In the last case $q(bw-c)=l^2$. All four totals fit in their rectangles.

For clarity, the three terms in the minimum for $K(r)-qr$ take over in the stated order. The fractional expression before rounding equals $r$ at $a$ and $sb$ at $c$, and has slope $q/D$ strictly between zero and one. If $t=K(r)-qr$, substitution gives

$$
X+Z=(q+1)t,\qquad Y+Z=q(r-t).
$$

In the middle case $t=a+j$, by the division above. These identities give total $K(r)$.

Fill each rectangle arbitrarily with the required number of ones. Within either row class, if two row sums differ by at least two, move a one from the larger row to an empty position in the smaller row in the same column. Such a column exists. The sum of squared row sums decreases, so eventually the sums within each class differ by at most one. Balance columns in the same way. These moves preserve the rectangle totals and the second pass preserves all row sums.

The $h$ balanced row sums in $H$ can now be permuted into $q+1$ identical lists of length $s$ and sum $t$. Indeed the two possible degrees are the floor and ceiling of the class average, and the multiplicity of each is divisible by $q+1$. Likewise the other sums form $q$ identical lists of length $w-s$ and sum $r-t$. Omit the empty list when $s=0$. Alternate the two lists, ending with the first. Every consecutive $w$ entries sum to $r$. Independently order the columns the same way. This proves the theorem.

## 4. Relation to earlier work and checks

Prescribed binary matrix margins are classical. See [Gale (1957), §3](https://msp.org/pjm/1957/7-2/pjm-v7-n2-p04-p.pdf#page=9) and [Brualdi (2001)](https://files.ele-math.com/articles/mia-04-13.pdf). Here the margins are chosen to fit overlapping intervals. No priority claim is made. Cyclic strips, balanced source usage across receivers and connectivity are different constraints.

~~~sh
python3 -B raw_search.py > raw_search.log
python3 -B verify.py
~~~

The first program searches small cases independently of the formula. The second compares 490 capacity instances through side seven and checks larger constructions and arithmetic identities. The proof above uses degree balancing. The code also supplies a direct cyclic filling procedure.

## 中文导读

当横条和竖条同时受限时，同一个格子只能用一次。公式第三项正是从两组条带的交叠面积得来的。先按四块安排点数，再调整行列顺序，就能让每条合法条带都刚好达到上限。这里证明存在这样的最优摆法，其他最优摆法未必如此。边界不绕回，每格最多放一个点。
