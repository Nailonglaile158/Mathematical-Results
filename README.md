# Mathematical Results · 数学研究笔记

Three working papers by **Nailonglaile158**. These are public research drafts for independent checking. They have not been peer reviewed. No claim of priority is made.

| Study | Question | Evidence |
|---|---|---|
| [01 · Four-particle dynamics](001-Four-Particle-Dynamics/) | Does a fifth encounter force a periodic orbit? | Manuscript, schedule clarification, selected experimental data and simulation code |
| [02 · Strip optimization](002-Strip-Optimization/) | How many points fit when every horizontal and vertical strip has a cap? | Capacity formula, construction and independent small-grid search |
| [03 · Propagation time](003-Propagation-Time/) | When must a finite pattern start moving outward? | Sharp bound, single-column criterion and a counting argument |

## 中文导读

1. **四粒子**　最多四颗粒子在指定规则下运动。如果出现第五次相遇，它们从一开始就在方形循环里。加入一颗探针后，探针折返也可能伴随原图案解体。
2. **条带极值**　在方格纸上放点，每个格子至多一点。每段连续几行或几列能覆盖的点数都受限。这里求最多能放多少点，以及如何摆放。
3. **传播时间**　有限图案可能先缩小，再开始持续外移。我们给出最迟启动时间，并研究为什么不同规则可以有相同的启动时间统计。

## Reproduction and scope

Start with the README in each directory. Run the Python scripts from their own directory with Python 3.12 and assertions enabled. No network or third-party packages are required. The optional flight check in the first supplement also uses C++17. Finite checks can expose errors. General claims depend on the proofs.

## Research process and attribution

The researcher directed the investigation and decided when to revisit a design. Gemini assisted with experimental planning, GPT/Codex with implementation, mathematical arguments, literature searches and drafting, and AGY with selected independent experimental checks. The new mathematical extensions include substantial AI-generated work. The public drafts remain subject to author review. AI-assisted checks are not independent human peer review.

Please cite the specific study, repository URL and commit used. Code is under the [MIT License](LICENSE). Text, original figures and original data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) by Nailonglaile158, except where separately credited. Referenced third-party works retain their own terms.
