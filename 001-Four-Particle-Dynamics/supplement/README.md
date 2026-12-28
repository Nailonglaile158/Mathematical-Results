# Supplement to Four-particle orbits and probe scattering

All checks run locally. Use Python 3.9 or newer with assertions enabled. The flight check also needs a C++17 compiler available as c++ or specified by CXX. No third-party Python packages or internet connection are needed. Run in this directory.

~~~sh
python3 -B archived.py
python3 -B square.py
python3 -B rays.py
python3 -B trains.py
python3 -B flight.py
python3 -B serial_probes.py
~~~

The scripts stop on a failed check. Results in tables/ are frozen. Temporary compiled files are isolated. The directory computed/ is created when needed for regenerated tables.

## What each check establishes

|Sections|Program|Check and expected output|
|---|---|---|
|2.1, 4.1 and 5|square.py|Relates the incoming-edge rule to every local pattern in both partitions. Follows one representative of each side length through 32. Checks all 728 incidences for sides 1 through 12. The totals are 24 reflect, 264 break and 440 pass. For cases 4 and 44, checks all four detector words per reading and the next local crops against repeat.csv.|
|2.2 and 3|flight.cpp called by flight.py|An event calculation on the plane finds exact integer intersections, stopping only on repetition with phase or absence of all future intersections. It checks the period and the rectangle criterion across nested initial windows. Among 17,178,876 four-site supports in the largest window, 630 are periodic and 11,012 have exactly four encounters. The stepwise comparison uses the original rule for every support of one through four cells in the 6 by 6 window and for 144 sharpness examples. It checks for wrap before using the torus rule on a plane problem.|
|4.1|rays.py|Checks all five outgoing positions and directions after the last encounter and excludes future meetings on the 132 boundary and 132 interior disruptions.|
|4.2|trains.py|Regroups the single-incidence outcomes for all 4,095 offset sets containing zero at sides 1 through 12. Tests 548,862 set and incidence pairs and 6,734 constant-spacing cases. These reuse the same single-probe calculation.|
|4.2 and 5.2|serial_probes.py|Direct sparse plane updates retain previously emitted particles. For 29,692 incidence and schedule pairs the totals are 32 reflecting, 4,092 transmitting and 25,568 disrupted. Checks counts separately for each schedule against Theorem 3.|
|5|archived.py|Runs two archived scripts in a temporary directory and compares all six historical CSV files byte for byte. Recomputes each score in the main exploratory cohort by bitwise exclusive-or. Exactly cases 4 and 44 are positive at all three delays on both the torus and the transplanted window.|

## Direct serial check

For each side s from 1 through 8 and each subset of residues containing zero (255 sets across all sides), start with offset zero. Visit the other offsets in increasing order at launch distance L = 2s or decreasing order at L = 2s + 1. Return to zero unless disruption has occurred. Each gap is the smallest even integer strictly greater than 2L realizing the prescribed change in half-time modulo s. For each row and phase, update the same configuration through 2L + 1 steps after each launch, retaining earlier outgoing particles. After disruption the program tests for future integer intersections of the free rays, without adding more probes. The two schedules per set do not exhaust possible timings. tables/serial_probes.csv aggregates the checks by side and order.

## Reading the data

- The initial window sizes in tables/flight.csv are nested. finite_i counts a total of i encounters, including simultaneous occurrences at different vertices separately. The final field gives period/count pairs. Window size restricts initial positions only.
- Each row of tables/scattering.csv uses one side, entry row and admissible phase. The entry time is 2s + tau. Extra encounters use time/u/v/multiplicity. Ordinary corner pairs are omitted.
- tables/trains.csv gives the first-disruption horizon for constant spacings by residue. tables/offsets.csv gives counts per set and checks agreement between sets of the same size. The calculation stops at first disruption. Absolute timings must satisfy the separation assumption.
- In tables/square.csv, u and v are active block coordinates, x and y are occupied cell coordinates, and the incoming direction is measured before an update. The probe flag selects an initial state, not a particle identity.
- data/backgrounds.csv gives 100 bitmaps on the central 8 by 8 region. data/readings.csv records four 125-bit words per condition, with and without a probe on each branch. data/summary.csv is the historical aggregation. The primary rule is main. The other rules are controls.
- data/steps.csv records windows A and B and a no-write check. data/repeat.csv gives the four serial probes for the two selected examples. data/reduced.csv is part of the original replay but not used to choose cases.

## Provenance

The files in source/ and data/ are from [Nailonglaile158, H1 experiment, commit 5f64006ec445](https://github.com/Nailonglaile158/local-memory-experiments/tree/5f64006ec445d103f282326cd2672d4611f2a8ed/experiments/h1). The original code license is reproduced in LICENSE. The programs outside source/ and their tables are retrospective checks developed with substantial assistance from OpenAI Codex (GPT-6). References to sections here use the condensed manuscript. Some source comments retain section numbers from the longer working paper.

The numerical experiments check finite instances. Unbounded claims rest on the proofs. The two historical examples were selected from exploratory data. They cannot establish general discrimination ability or indefinite performance on a torus.
