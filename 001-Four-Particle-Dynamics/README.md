# Four-particle orbits and probe scattering

Read the [manuscript](paper.pdf) together with the [clarification of Theorem 3](schedules.md). The latter supersedes the schedule wording in the PDF. The PDF is a research draft.

## Four encounters or a periodic orbit

Consider the infinite square lattice with the alternating Margolus partitions defined in §2. A singleton crosses its block diagonally, a diagonal pair moves to the other diagonal, and the other block patterns stay fixed. Count each spacetime vertex with at least two incoming particles once, including separate vertices at the same time.

For one to four particles, the draft proves that any fifth encounter forces the initial configuration to be in the periodic square family. Four encounters can occur without periodicity. The five-particle analysis concerns one incident particle added to that family, not arbitrary configurations of five particles.

The diamond orbit, compact mirror and collision examples are classical. Compare [Margolus (1984), Figs. 11–13](https://fab.cba.mit.edu/classes/862.19/notes/computation/Margolus-1984.pdf#page=9) and [Toffoli and Margolus (1987), chapter 18](https://people.csail.mit.edu/nhm/cam-book.pdf#page=219). The focus here is the exhaustive classification, the finite upper bound and the outcomes after a prescribed incidence.

## Two clarifications

- Fix the gaps between launches. The first launch time may vary with the initial incidence. The planned offsets still include launches cancelled after disruption.
- At step 32, without either extra input cell, the central 12 × 12 window of background 4 matches the branch with the added cell at (−14, −12). For background 44 it matches the branch with the added cell at (−14, −14). The other branch in each case has an empty window. These are selected examples.

## Checks

~~~sh
python3 -B check.py
python3 -B series.py
~~~

The incidence check through side 32 counts 11,968 cases, including 64 preserving reflections, 1,984 disruptions and 9,920 free passages. See the [supplement](supplement/) for the original tables and additional checks.

## 中文说明

这里的相遇按地点和时刻计数。同一时刻在两个地方发生碰撞，计为两次。方形振荡本身早有记录。本文关心所有不超过四颗粒子的初态能否穷尽分类。重复发射时，固定的是发射间隔，首次发射时间须按相位调整。两组实验样例不能推断一般背景下的成功率。
