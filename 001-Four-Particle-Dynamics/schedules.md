# Clarification of Theorem 3 · Relative launch schedules


Fix an integer L≥2s and a nonempty finite or infinite sequence of planned relative launch times 0=δ₀<δ₁<⋯. Each gap is even and greater than 2L. For each admissible first incidence (y,τ), choose t₀≥0 with t₀+L≡τ (mod 2s). Keep y fixed during that trial. At time t₀+δᵢ add a particle on the incoming edge from the west at (−L,y). No probe is present before its launch. Cancel all remaining launches upon the first disruption.

Use the entire plan, including any cancelled launches, to define

R = { (δᵢ/2) mod s | i is a planned index },    r = |R|.

**Theorem 3.** For each such plan, exactly (s−r)(s−r−1) of the s(s+1) first incidences give free passage at every launch. Exactly two give preserving reflections throughout if r=1, and none do if r>1. Every other first incidence leads to disruption at a finite launch.

**Proof.** The parity of t₀ agrees with that of y−L, so all planned insertions are at active vertices. By the next launch a reflected particle has passed the source and a transmitted one has passed the far side of the square. Each travels outward at unit speed and cannot be caught. In a destructive case the last encounter occurs within L+2s≤2L steps of launch, before the next planned insertion. Thus until disruption each new probe sees the original orbit with entry phase τ+δᵢ modulo 2s.

On a boundary, all entries must have the unique preserving phase for that row. This happens exactly when the first entry has that phase and R={0}. On an interior row put x=(τ−y)/2 modulo s, dividing the even integer before reduction. By Theorem 2, an offset j disrupts the square if x+j or x+y+j vanishes modulo s. If a disruptive offset belongs to the plan, the first such index is finite, even for an infinite plan.

The map (y,τ) ↦ (x,x+y) is a bijection from interior incidences to ordered pairs of distinct residues modulo s. Their difference recovers y in {1,…,s−1}, and then τ≡2x+y (mod 2s). Both entries must avoid −R, giving (s−r)(s−r−1) surviving pairs. □

Among arbitrary plans, disruption for every first incidence requires r>1 and s−r≤1. Every set of offsets containing zero can be realized by adding sufficiently large multiples of 2s to the gaps. The minimum is therefore s−1 for s≥3 and two for s=2. For s=1 disruption is impossible. For an infinite train with constant even spacing T>2L, the offsets instead form a subgroup of size s/gcd(s,T/2). For s≥2 such a train guarantees disruption exactly when gcd(s,T/2)=1. Every launch gives a preserving reflection exactly when the first does and 2s divides T.
