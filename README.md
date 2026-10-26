# 3DNA — Closing a plasmid with a genetic algorithm

> One-week team project (CentraleSupélec, *Game Theory & Evolutionary Algorithms*, 4 students).
> 🇫🇷 Version française : [README.fr.md](README.fr.md)

A DNA sequence can be turned into a 3D curve: each pair of consecutive nucleotides
(a *dinucleotide*, e.g. `AG`) bends and twists the double helix by a characteristic set of
angles. Applied to a **plasmid**, a DNA molecule that is circular in real life, the standard
angle table produces an open curve whose two ends are far apart.

We wrote a **genetic algorithm that evolves the angle table** until the plasmid's trajectory
closes on itself, staying within the experimental uncertainty of every angle. The idea was to
use plasmids, whose shape we know (a loop), to fit the model. The irony is not lost on us: we
used *genetic* algorithms to work on *genetic* material.

<p align="center">
  <img src="documents/RotTable.png" alt="Rotation table" width="45%"/>
  <img src="documents/Traj3D.png" alt="3D trajectory construction" width="50%"/>
</p>

## Results

| Sequence | Length | Final start/end gap | Run time |
| --- | --- | --- | --- |
| `plasmid_8k.fasta` | 7,939 bp | **< 10⁻¹¹ Å** | ~10 min |
| `plasmid_180k.fasta` | 180,184 bp | **≈ 5 × 10⁻¹⁰ Å** | ~2 h |

These runs used 64 individuals over ~1–2k generations. The best tables are saved in
[`gen/rotTableExamples/`](gen/rotTableExamples), and the score is in the file name.

The framework is built so that any selection / crossover / mutation / fitness combination
can be benchmarked with one call. Comparing selection strategies with everything else fixed
(y axis: log₁₀ of the distance between the two ends of the best individual of each generation):

<p align="center">
  <img src="documents/selection-benchmark.png" alt="Selection strategies benchmark" width="85%"/>
</p>

Tournament-with-hope (the loser of a tournament still wins with probability 1 %) and
roulette selection keep enough diversity to keep improving. Pure elitism stalls early.

## How it works

**Individual.** A rotation table: for each of the 10 independent dinucleotides (the 6 others
follow by complementarity), three angles in degrees: *twist* (rotation around the helix
axis), *wedge* (bending angle) and *direction* (in which direction the bend happens).
Each angle is constrained to `mean ± SD` from the experimental table
[`dna/table.json`](dna/table.json), so every solution remains physically plausible.

**Fitness (maximised, 0 is perfect).** We build the 3D trajectory by chaining 4×4
homogeneous transformation matrices (`dna/Traj3D.py`) and score how badly it fails to
close. `FitnessNorm2Last` measures the distance between the first and last points.
`FitnessNorm2AvgLast2` also checks that the curve comes back *in the right direction* by
looking at the last two points, so the loop closes smoothly instead of forming a kink.

**Generation loop** (`gen/genetic.py`):

```
evaluate → select survivors (keepRate)
         → mutated copies of survivors (duplicateRate)
         → fresh random individuals, "salt" against premature convergence (saltRate)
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

Wrappers compose like decorators, so the best configuration we found reads as one line:

```python
benchmark(
    1024, 64,                 # generations, population size
    1/8, 1/8, 1/64,           # keepRate, duplicateRate, saltRate
    "data/plasmid_8k.fasta",
    [TournamentWithHopeSelection(hopeProbability=.01)],
    [ThresholdMutation(
        SimulatedAnnealingMutation(GaussianAdditiveDeltaLog10FitnessAnnealedMutation(sigma=10),
                                   key="sigma", alpha=.999),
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
python -m pytest                       # unit tests
```

Run commands from the repository root (`dna/table.json` is loaded with a relative path).
`gen/result_on_plasmid.py::any_rottable_result(json, fasta)` reloads a saved table and plots
the resulting 3D trajectory.

## Project layout

```
dna/    3D model, provided by the course: RotTable (angle table), Traj3D (trajectory + plotting)
gen/    our genetic algorithm: genetic.py (loop + benchmark), selection.py, crossover.py,
        mutation.py, fitness.py, rotTableExamples/ (best tables found)
tests/  unit tests for RotTable and every selection / crossover / mutation operator
data/   FASTA sequences (8k and 180k plasmids)
```

## Team & my role

Four students, one week. I (**Lucas Bello-Kern**) acted as technical lead, since I had
already implemented genetic algorithms before:

- **Architecture for parallel work.** I designed the split of the algorithm into abstract
  operator interfaces (`Selection`, `Crossover`, `Mutation`, `Fitness`) plugged into one
  generation loop, and wrote the first of them (`Mutation`). Each teammate could then
  implement operators independently, and `benchmark()` compares any combination without
  touching the loop.
- **Mutation operators.** Gaussian variants, the fitness-scaled step size, and the
  composable `ThresholdMutation` / `SimulatedAnnealingMutation` wrappers.
- **Performance.** I rewrote the trajectory computation (`dna/Traj3D.py`). The combined
  4×4 transform of each dinucleotide is now built once, so the cost per base pair drops from
  five matrix products to one. A generator yields only the points the fitness needs instead
  of storing the whole trajectory, and plotting became optional. This is what made runs on
  the 180k-bp plasmid practical.
- **Physics.** Fitness functions, and the reverse-complement symmetry so the 16
  dinucleotides are described by 10 independent sets of angles.

Teammates:

- **Farès Gati**: first skeleton and generation loop, abstract `Selection`, crossover
  operators (`FitnessWeightedMean`, `ChooseBetweenParents`), type-checking.
- **Florian Song**: selection operators and unit tests for selection, crossover and mutation.
- **Arthur Hakimi**: first version of the benchmark, σ tuning, saving and reloading the best
  tables (`rotTableExamples/`, `result_on_plasmid.py`).
- **Arthur & Florian**: written report and slides.

Full report (FR): [`Rapport_EI_Jeux__evolutionnaires.pdf`](Rapport_EI_Jeux__evolutionnaires.pdf) ·
Slides: [`SLIDE.pdf`](SLIDE.pdf)

## What I would do with another week

- **Reproducibility**: a single seeded `np.random.Generator` passed to every operator,
  plus a `--seed` CLI flag.
- **Configuration**: a CLI and a config dataclass instead of editing `gen/__main__.py`.
- **Speed**: cache fitness values of unchanged survivors, and vectorise or `numba`-compile
  the matrix chain.
- **Tests**: cover `Traj3D`, the fitness functions and an end-to-end run on a short sequence.

## How is DNA structure actually predicted?

This project is a **teaching toy model**. Closing a curve is a geometric constraint, not a
prediction of real structure. The underlying angle table descends from the dinucleotide
*wedge model* of DNA curvature ([Bolshoy et al., PNAS 1991](https://pmc.ncbi.nlm.nih.gov/articles/PMC51221)).

In practice:

- **Measurement**: X-ray crystallography, NMR and cryo-EM.
- **Physics-based simulation**: all-atom molecular dynamics (AMBER / CHARMM with DNA force
  fields such as parmbsc1 or OL15) and coarse-grained models such as oxDNA.
- **Sequence → shape prediction**: [DNAshape](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3692085/)
  and [Deep DNAshape](https://pmc.ncbi.nlm.nih.gov/articles/PMC10858265) predict local
  features (groove width, roll, …). [3DNA](http://x3dna.org) builds and analyses geometry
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
