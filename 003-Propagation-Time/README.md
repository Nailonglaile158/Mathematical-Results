# Sharp onset of outward motion in second-order cellular automata

**Nailonglaile158 · Research note · Draft**

A pattern may shrink to an empty frame, then return. When must at least one horizontal edge start moving outward at unit speed? This note treats the start of sustained motion and the time at which a simple sufficient test recognizes it.

## 1. A test on single columns

Consider finite binary patterns on the infinite square lattice, identified with sets of occupied sites. Take any finite pair $X_0,X_1$ other than two empty patterns. Use the recurrence

$$
X_{t+1}=X_{t-1}\oplus F(X_t),
$$

where $\oplus$ is symmetric difference. The translation-invariant local map $F$ has horizontal radius at most one, finite vertical radius and $F(\varnothing)=\varnothing$. There are no inputs or noise.

Let $W$ be the horizontal width of $X_0$, counting both extreme columns and assigning width zero to the empty pattern. Let $T$ be the earliest $t\ge1$ from which all frames are nonempty and a fixed side moves outward by exactly one column at every step. Put $T=\infty$ if this never happens.

**Theorem.** The following statements are equivalent.

1. All admissible pairs satisfy $T\le 1+\lceil W/2\rceil$.
2. For each nonempty finite pattern $A$ on column zero, $F(A)$ meets both columns $-1$ and $1$.

Under condition 2, the upper bound is attained at every width. For $W>0$, equality holds exactly when $X_n$ is empty for $n=\lceil W/2\rceil$.

**Proof.** Assume condition 2. When the present right edge is at least as far right as the previous one, only the present edge column can contribute to the next column outside it. That contribution is nonempty by condition 2, and the old frame cannot cancel it. Nothing farther right can appear. The edge advances one unit and the same argument repeats. The left side is symmetric. An empty preceding frame allows both sides to advance.

Let $S$ be the first time $t\ge1$ with a nonempty current frame and at least one side satisfying that comparison. Before it, any nonempty current frame must lie strictly inside the preceding horizontal span, losing at least two columns of width. An empty frame is followed by a copy of its nonempty predecessor, since the recurrence is reversible. For $W=0$ we have $S=T=1$. For $W>0$, after $n$ strict contractions positive width is impossible, so $T\le S\le n+1$. Reaching this last time requires an empty frame at $n$, and that empty frame also precludes any earlier sustained motion.

For sharpness, start backward with $X_n$ empty and any finite pattern of width $W-2(n-1)$ at $n-1$. The reverse recurrence is identical. Both sides expand at unit speed on the way back, giving exactly width $W$ at time zero.

Conversely, if one side fails the single-column test, choose $X_0=F(A)$ and $X_1=A$. Then $W\le2$ and $X_2$ is empty. Thus $T\ge3$, contradicting statement 1. This proves necessity.

## 2. Application

In the motivating example, denote the current center, left, right, up and down bits by $c,l,r,u,d$. The local output is

$$
l\oplus r\oplus ((c\oplus r)\land(u\oplus d)).
$$

On an exterior column it copies the adjoining edge column. The test therefore succeeds. An empty horizontal row remains empty under this map. A single moving point can have constant width, so one edge moving outward need not imply widening.

## 3. Counting the two onset times

Assume condition 2 and fix a band of $h\ge1$ rows preserved by $F$. Allow **every** pair of initial patterns in an $m$-column rectangle of this band except the double empty pair. The evolution itself is not cropped. Put $q=2^h$, the number of possible column words. Count ordered pairs with positions fixed.

**Claim.** The joint counts for $(T,S)$ depend only on $m,h$. They do not depend on which rule satisfying these hypotheses is used.

An outward unit step guarantees the comparison at the next frame, hence $T\le S\le T+1$. Let $A_m$ count $S\ge2$ and $G_m$ count $(T,S)=(1,2)$. Set both counts to zero for nonpositive widths. For positive widths,

$$
A_m=q^m-1+(q-1)^2\sum_{b=1}^{m-2}(m-b-1)q^b(q^b-1).
$$

The first term accounts for an empty second frame. Otherwise the old span has width $b+2$, nonzero endpoints, arbitrary interior, and the current nonempty frame fits in its interior. This gives the sum.

$$
G_m=\sum_{b=1}^{m-2}(m-b-1)g_b,
\quad g_1=q^2(q-1)(q-2),\quad
g_b=(q-1)^2(q^2-4)q^{2b-2}\quad(b\ge2).
$$

To see this, a unit step during strict contraction requires a current endpoint immediately inside the old endpoint. In that case precisely one of the $q-1$ nonzero old endpoint words cancels the exterior response. For $b=1$ the two sides share the current column, giving $q(q-1)((q-1)^2-1)$ choices. For $b\ge2$ each side contributes $(q-1)^2(q-2)q^{b-1}$ choices before counting the old interior. Subtract the overlap $(q-1)^2(q-2)^2 q^{b-2}$ from twice this number and multiply by $q^b$.

The count for $(1,1)$ is $q^{2m}-1-A_m$. For $s\ge2$ let $d=m-2(s-2)$. The other counts are

$$
N(s-1,s)=G_d,\qquad N(s,s)=A_d-A_{d-2}-G_d.
$$

Indeed, if $S\ge3$, the pair $(X_1,X_2)$ fits in the rectangle with one column removed at each end. Its two times each decrease by one. Conversely any such smaller pair with comparison time at least two reconstructs $X_0=X_2\oplus F(X_1)$ with both exterior columns nonempty. Band preservation keeps the reconstruction inside the allowed rows. This bijection proves the recurrence and the claim.

## 4. Checks and context

~~~sh
python3 -B check.py
~~~

For a 4 × 2 window the counts for (1,1), (1,2), (2,2), (3,3) are respectively 62,904, 1,920, 696 and 15. The script also tests a rule whose output leaves the band. Its counts differ. These are mathematical update steps, not physical scheduling times.

For a related edge propagation argument under linearity and left/right permutivity see [Gajardo, Nesme and Theyssier, Proposition 5.11](https://arxiv.org/pdf/1603.07215#page=22). We make no priority claim for the criterion or counting formulas.

## 中文导读

把前一帧的宽度记为 W。从第 0 帧开始编号，最迟在第 1+⌈W/2⌉ 帧，至少一侧会开始持续向外移动。这里允许图案先消失一帧，也允许整个图案平移。实际起步时刻 T 有时比通过边界比较确认它的时刻 S 早一帧。

只要满足单列条件、演化不会跑出选定的行带，并且把矩形内所有可能的初始帧对都算进去，换规则也不会改变整张起步时间统计表。具体哪一个图案在何时起步，仍可能改变。
