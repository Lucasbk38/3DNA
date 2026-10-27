import random
import numpy as np
from gen.selection import TournamentWithHopeSelection
from gen.mutation import ThresholdMutation, SimulatedAnnealingMutation, GaussianAdditiveDeltaMutation
from gen.crossover import FitnessWeightedMeanCrossover
from gen.fitness import FitnessNorm2AvgLast2
from gen.genetic import benchmark
from gen.result_on_plasmid import any_rottable_result



random.seed(1)
np.random.seed(1)

benchmark(
    1024, 64,
    1/8, 1/8, 1/64,
    "data/plasmid_8k.fasta",
    [ TournamentWithHopeSelection(hopeProbability=.01) ],
    [ ThresholdMutation(SimulatedAnnealingMutation(GaussianAdditiveDeltaMutation(sigma=.3), key="sigma", alpha=.999), mutation_probability=.2) ],
    [ FitnessWeightedMeanCrossover() ],
    [ FitnessNorm2AvgLast2() ]
)

# any_rottable_result('gen/rotTableExamples/<file>.json', 'data/plasmid_8k.fasta')