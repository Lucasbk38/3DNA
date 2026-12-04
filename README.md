# 3DNA — Closing a plasmid with a genetic algorithm

[![tests](https://github.com/Lucasbk38/3DNA/actions/workflows/tests.yml/badge.svg)](https://github.com/Lucasbk38/3DNA/actions/workflows/tests.yml)
![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue)

> One-week team project (CentraleSupélec, *Game Theory & Evolutionary Algorithms*, 4 students),
> revisited afterwards. 🇫🇷 Version française : [README.fr.md](README.fr.md)

A DNA sequence can be turned into a 3D curve: each pair of consecutive nucleotides
(a *dinucleotide*, e.g. `AG`) bends and twists the double helix by a characteristic set of
angles. Applied to a **plasmid**, a DNA molecule that is circular in real life, the standard
angle table produces an open curve whose two ends are far apart.

We wrote a **genetic algorithm that evolves the angle table** until the plasmid's trajectory
closes on itself, staying within the experimental uncertainty of every angle. The idea was to
use plasmids, whose shape we know (a loop), to fit the model. The irony is not lost on us: we
used *genetic* algorithms to work on *genetic* material.

<p align="center">
  <img src="documents/plasmid-before-after.png" alt="3D trajectory of the 8k plasmid with the standard and the evolved angle table" width="95%"/>
</p>

**Highlights**

- Closes a 7,939-bp plasmid to **0.19 Å** (about 1/18 of the 3.38 Å base-pair spacing) in
  ~45 s on a laptop, and a 180,184-bp plasmid to 2.6 Å.
- **×40 faster fitness evaluation** after rewriting the trajectory computation as a
  deduplicated, vectorised (NumPy) tree of matrix products.
- Modular design: each step of the GA is an abstract class with interchangeable
  implementations, and any combination is benchmarked with one call.
- 43 unit tests (pytest). Eight bugs found when revisiting the code, each fixed with a
  regression test.
- Stack: Python 3.11, NumPy, Matplotlib, pytest.

## Results

Distances below are the fitness: the mean of how far the copies of the first two nucleotides
land from the real ones, in Å (1 Å = 0.1 nm; consecutive base pairs are 3.38 Å apart).

| Sequence | Length | Random tables (gen. 0) | After 1024 generations | Run time |
| --- | --- | --- | --- | --- |
| `plasmid_8k.fasta` | 7,939 bp | ~400–1,500 Å | **0.19 Å** (seeds 1/2/3: 0.19 / 0.81 / 2.3 Å) | ~45 s |
| `plasmid_180k.fasta` | 180,184 bp | ~3,000 Å | **2.6 Å** | ~6 min |

The plasmid closes to within a fraction of a base-pair spacing, in under a minute on a laptop.
Closing only the position (`FitnessNorm2Last`, ignoring the direction) is much easier: it
reaches 0.005–0.1 Å on the 8k plasmid (seeds 1/2/3: 0.10 / 0.057 / 0.005 Å). The best tables are saved in
[`gen/rotTableExamples/`](gen/rotTableExamples), with the score in the file name, and
`python -m gen` reproduces the 8k result (seeded).

The framework is built so that any selection / crossover / mutation / fitness combination
can be benchmarked with one call. Comparing selection strategies with everything else fixed
(8k plasmid, average of 3 runs each, y axis: log₁₀ of the best individual's distance in Å):

<p align="center">
  <img src="documents/selection-benchmark.png" alt="Selection strategies benchmark" width="85%"/>
</p>

Elitism (keep the best) converges fastest at first, then stalls. Tournament-with-hope (a
tournament's loser still wins with probability 1 %) keeps enough diversity to keep improving
and ends best: median 0.78 Å over the 3 runs, against 1.7–3.1 Å for the others. With only 3
runs per strategy and a large spread between seeds, this ranking is indicative, not
statistically established.

## How it works

<p align="center">
  <img src="documents/RotTable.png" alt="Rotation table" width="45%"/>
  <img src="documents/Traj3D.png" alt="3D trajectory construction" width="50%"/>
</p>

**Individual.** A rotation table: for each of the 10 independent dinucleotides (the 6 others
follow by complementarity), three angles in degrees: *twist* (rotation around the helix
axis), *wedge* (bending angle) and *direction* (in which direction the bend happens).
Each angle is constrained to `mean ± SD` from the experimental table
[`dna/table.json`](dna/table.json), so every solution remains physically plausible. The table
gives every direction an SD of 0, so directions stay at their mean: only twists and wedges
evolve (20 free parameters).

**Fitness (maximised, 0 is perfect).** We build the 3D trajectory by chaining 4×4
homogeneous transformation matrices (`dna/Traj3D.py`) and score how badly it fails to
close. The sequence is extended with copies of its first nucleotides (it is a loop).
`FitnessNorm2Last` measures how far the copy of the first nucleotide lands from the real one.
`FitnessNorm2AvgLast2` does the same for the first **two** nucleotides, so the curve must
also come back *in the right direction*: the loop closes smoothly instead of forming a kink.

**Generation loop** (`gen/genetic.py`):

```
evaluate → select survivors (keep_rate)
         → mutated copies of survivors (duplicate_rate)
         → fresh random individuals, "salt" against premature convergence (salt_rate)
         → crossover to refill the population → mutate the children
```

**Pluggable operators.** Each step is an abstract base class (`Selection`, `Crossover`,
`Mutation`, `Fitness`), and `benchmark()` runs the cartesian product of the lists you give it:

| Step | Implementations |
| --- | --- |
| Selection | `Elitism`, `Tournament`, `TournamentWithHope`, `Roulette`, `Rank` |
| Crossover | `Mean`, `FitnessWeightedMean`, `ChooseBetweenParents` |
| Mutation | `GaussianAdditive`, `GaussianAdditiveDelta` (scaled to each angle's SD), `GaussianMultiplicative`, `GaussianAdditiveDeltaLog10FitnessAnnealed` (step size shrinks as fitness improves) |
| Mutation wrappers | `ThresholdMutation` (apply with probability *p*), `SimulatedAnnealingMutation` (geometric decay of any parameter, e.g. σ·αⁿ) |
| Fitness | `FitnessNorm2Last`, `FitnessNorm2AvgLast2` |

Wrappers compose like decorators, so the best configuration (found by a grid search over
σ, α, mutation type and population size, 3 seeds each) reads as one call:

```python
benchmark(
    1024, 64,                 # generations, population size
    1/8, 1/8, 1/64,           # keep_rate, duplicate_rate, salt_rate
    "data/plasmid_8k.fasta",
    [TournamentWithHopeSelection(hopeProbability=.01)],
    [ThresholdMutation(
        SimulatedAnnealingMutation(GaussianAdditiveDeltaMutation(sigma=.3), key="sigma", alpha=.999),
        mutation_probability=.2)],
    [FitnessWeightedMeanCrossover()],
    [FitnessNorm2AvgLast2()],
)
```

## Running it

Requires Python ≥ 3.11.

```bash
python3 -m venv venv && source venv/bin/activate
pip install -r requirements-dev.txt   # requirements.txt + pytest, pytest-cov

python -m gen                          # run the GA / benchmark configured in gen/__main__.py
                                       # (best table → gen/rotTableExamples/, convergence plot → fig.png)
python -m pytest                       # unit tests
```

Run commands from the repository root (`dna/table.json` is loaded with a relative path).
Docker and conda alternatives: [INSTALL.md](INSTALL.md).
`gen/result_on_plasmid.py::any_rottable_result(json, fasta)` reloads a saved table and plots
the resulting 3D trajectory.

## Project layout

```
dna/    3D model, provided by the course (trajectory computation rewritten by us):
        RotTable (angle table), Traj3D (trajectory + plotting)
gen/    our genetic algorithm: genetic.py (loop + benchmark), selection.py, crossover.py,
        mutation.py, fitness.py, rotTableExamples/ (best tables found)
tests/  unit tests: RotTable, Traj3D (fast path vs. reference loop), fitness functions and
        every selection / crossover / mutation operator
data/   FASTA sequences (8k and 180k plasmids)
```

## Team & my role

Four students, one week. Everyone touched every part of the algorithm and design decisions
were discussed together, but I (**Lucas Bello-Kern**) acted as technical lead, since I had
already implemented genetic algorithms before:

- **Architecture & organisation.** I designed the structure of the code: one file per step of
  the algorithm, each step an abstract class (`Selection`, `Crossover`, `Mutation`, `Fitness`)
  plugged into a single generation loop. I then split the work and explained to each teammate
  what to implement and how. That way, four people could write operators in parallel without
  conflicts, and `benchmark()` can compare any combination without touching the loop.
- **Mutation operators.** Gaussian variants, the fitness-scaled step size, and the
  composable `ThresholdMutation` / `SimulatedAnnealingMutation` wrappers.
- **Performance.** I rewrote the trajectory computation (`dna/Traj3D.py`):
  - the 4×4 transform of each of the 16 dinucleotides is built once (five matrix products
    per base pair → one);
  - a generator yields only the points the fitness needs instead of storing the trajectory;
  - the chain of products is reduced as a **balanced tree where identical sub-products are
    computed only once** (in the spirit of Re-Pair grammar compression). The tree only
    depends on the sequence, so it is built once and reused for every evaluation, which then
    costs one batched numpy product per level.

  One fitness evaluation on the 180k-bp plasmid went from ~88 ms to ~2 ms (×40).
- **Modelling.** Fitness functions, and the reverse-complement symmetry so the 16
  dinucleotides are described by 10 independent sets of angles.

Teammates (main focus, everyone contributed elsewhere too):

- **Farès Gati**: generation loop, crossover operators (`FitnessWeightedMean`,
  `ChooseBetweenParents`), type-checking.
- **Florian Song**: selection operators, unit tests for selection, crossover and mutation.
- **Arthur Hakimi**: benchmarking and σ tuning, saving and reloading the best tables
  (`result_on_plasmid.py`).
- **Arthur & Florian**: written report and slides.

Full report (FR): [`Rapport_EI_Jeux__evolutionnaires.pdf`](Rapport_EI_Jeux__evolutionnaires.pdf) ·
Slides: [`SLIDE.pdf`](SLIDE.pdf)

## Revisiting the code after the course

The code was revisited a few months later:

- **Performance**: the deduplicated product tree described above (×40 per evaluation on the
  180k plasmid), which turned a 10-minute run into a 45-second one and made a 144-run
  hyperparameter search affordable.
- **Bugs found and fixed**, each with a regression test:
  - the closure fitness compared the copy of the 2nd nucleotide with the 3rd one (off-by-one),
    so even a perfectly closed loop scored ≈ 1.7 Å;
  - simulated annealing was silently skipped when wrapped in `ThresholdMutation`, so σ never
    decreased; `benchmark()` also shared the mutation object between runs, so the annealing
    carried over from one run to the next;
  - a guard compared an angle's *value* instead of its *index*: only angles below 2° could
    mutate, so no twist and only the smallest wedges ever did;
  - the fitness list was misaligned with the individuals after selection, so crossover
    weights used other individuals' scores;
  - `TournamentWithHope` never actually let the loser win; a shared mutable default argument
    in `RotTable`; a generator that was never consumed, so plots stayed empty.
- The results announced at the end of the course week (< 10⁻¹¹ Å) came from a weaker fitness
  (position only) and an earlier version of the code; the numbers above are reproducible
  with the current code.

## What I would do with another week

- **Reproducibility**: a single seeded `np.random.Generator` passed to every operator,
  plus a `--seed` CLI flag.
- **Configuration**: a CLI and a config dataclass instead of editing `gen/__main__.py`.
- **Speed**: cache the fitness of unchanged survivors, and run the population's
  evaluations in parallel.
- **Tests**: an end-to-end run of the GA on a short sequence.

<details>
<summary><b>How is DNA structure actually predicted?</b> (context: what this toy model is and is not)</summary>

This project is a **teaching toy model**. Closing a curve is a geometric constraint, not a
prediction of real structure. The underlying angle table descends from the dinucleotide
*wedge model* of DNA curvature ([Bolshoy et al., PNAS 1991](https://pmc.ncbi.nlm.nih.gov/articles/PMC51221)).

In practice:

- **Measurement**: X-ray crystallography, NMR and cryo-EM.
- **Physics-based simulation**: all-atom molecular dynamics (AMBER / CHARMM with DNA force
  fields such as parmbsc1 or OL15) and coarse-grained models such as oxDNA.
- **Sequence → shape prediction**: [DNAshape](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3692085/)
  and [Deep DNAshape](https://pmc.ncbi.nlm.nih.gov/articles/PMC10858265) predict local
  features (groove width, roll, …). [3DNA](https://x3dna.org) builds and analyses geometry
  from step parameters.
- **Deep learning on complexes**: AlphaFold 3 and RoseTTAFold All-Atom can model nucleic acids,
  though with lower accuracy than for proteins.
- **Genome scale**: Hi-C contact maps combined with polymer models reconstruct chromosome folding.

Real plasmids also obey **topology**. Their linking number *Lk = Twist + Writhe* is fixed, so
supercoiling, and not just closure, shapes them. Evolutionary algorithms do appear in the field,
mostly for RNA secondary structure with pseudoknots
([example](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5125645/)), but as an alternative to
dynamic programming rather than the standard tool. 3D structure matters for medicine because
it governs gene regulation and protein–DNA binding. For example, disrupting chromatin domains
(TADs) can cause developmental disease.

</details>
