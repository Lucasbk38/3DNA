import unittest
import random
import numpy as np
from dna.RotTable import RotTable, rotTableConfig
from gen.mutation import GaussianAdditiveMutation, GaussianAdditiveDeltaMutation, GaussianMultiplicativeMutation, SimulatedAnnealingMutation, ThresholdMutation, GaussianAdditiveDeltaLog10FitnessAnnealedMutation

class TestMutations(unittest.TestCase):
    def setUp(self):
        random.seed(42)
        np.random.seed(42)

        # Create a test individual
        self.individual = RotTable.random()
        
        # Create a small test population
        self.population = [RotTable.random() for _ in range(3)]
        self.fitnesses = [-1.0 for _ in self.population]


        self.base_mutator = GaussianAdditiveMutation(sigma=0.1)
        self.sa_mutator = SimulatedAnnealingMutation(mutation=self.base_mutator, key="sigma", alpha=0.5)

    def test_direction_is_not_mutated(self):
        """Only twist and wedge (indices 0 and 1) are mutated, the direction (index 2) is kept"""
        mutator = GaussianAdditiveMutation(sigma=10.0)
        mutated = mutator.mutate(self.individual, fitness=-1.0)

        for k in mutated.rot_table:
            self.assertEqual(mutated.rot_table[k][2], self.individual.rot_table[k][2])

    def test_mutation_does_not_modify_original_individual(self):
        """Checks that a new object is returned"""
        original = self.individual
        mutator = GaussianAdditiveMutation(sigma=1.0)

        mutated = mutator.mutate(original, fitness=-1.0)

        self.assertIsNot(original, mutated)
        self.assertNotEqual(original.rot_table, mutated.rot_table)

    def test_mutate_population_preserves_size(self):
        """Preserves the population size"""
        mutator = GaussianAdditiveMutation()
        mutated_pop = mutator.mutate_population(self.population, self.fitnesses)

        self.assertEqual(len(mutated_pop), len(self.population))

    def test_mutations_GAM(self):
        """Tests that GaussianAdditive mutations respect the value ranges"""
        mutated_individual = GaussianAdditiveMutation().mutate(self.individual, -1)
        for k, dinuc in mutated_individual.rot_table.items():
            for i, val in enumerate(dinuc):
                if i >= 2:
                    self.assertEqual(val, self.individual.rot_table[k][i])
                else:
                    min_val = rotTableConfig[k][i] - rotTableConfig[k][3 + i]
                    max_val = rotTableConfig[k][i] + rotTableConfig[k][3 + i]
                    self.assertTrue(min_val <= val <= max_val)

    def test_mutations_GADM(self):
        """Tests that GaussianAdditiveDelta mutations respect the value ranges"""
        mutated_individual = GaussianAdditiveDeltaMutation().mutate(self.individual, -1)
        for k, dinuc in mutated_individual.rot_table.items():
            for i, val in enumerate(dinuc):
                if i >= 2:
                    self.assertEqual(val, self.individual.rot_table[k][i])
                else:
                    min_val = rotTableConfig[k][i] - rotTableConfig[k][3 + i]
                    max_val = rotTableConfig[k][i] + rotTableConfig[k][3 + i]
                    self.assertTrue(min_val <= val <= max_val)
    
    def test_mutations_GADLogM(self):
        """Tests that GaussianAdditiveDeltaLog10FitnessAnnealed mutations respect the value ranges"""
        mutated_individual = GaussianAdditiveDeltaLog10FitnessAnnealedMutation().mutate(self.individual, -1)
        for k, dinuc in mutated_individual.rot_table.items():
            for i, val in enumerate(dinuc):
                if i >= 2:
                    self.assertEqual(val, self.individual.rot_table[k][i])
                else:
                    min_val = rotTableConfig[k][i] - rotTableConfig[k][3 + i]
                    max_val = rotTableConfig[k][i] + rotTableConfig[k][3 + i]
                    self.assertTrue(min_val <= val <= max_val)

    def test_mutations_GMM(self):
        """Tests that GaussianMultiplicative mutations respect the value ranges"""
        mutated_individual = GaussianMultiplicativeMutation().mutate(self.individual, -1)
        for k, dinuc in mutated_individual.rot_table.items():
            for i, val in enumerate(dinuc):
                if i >= 2:
                    self.assertEqual(val, self.individual.rot_table[k][i])
                else:
                    min_val = rotTableConfig[k][i] - rotTableConfig[k][3 + i]
                    max_val = rotTableConfig[k][i] + rotTableConfig[k][3 + i]
                    self.assertTrue(min_val <= val <= max_val)


    def test_alpha_decay(self):
        """Tests that sigma decreases correctly by a factor alpha at each call"""
        initial_sigma = self.base_mutator.sigma
        alpha = self.sa_mutator.alpha

        # First call
        pop1 = self.sa_mutator.mutate_population(self.population, self.fitnesses)
        self.assertAlmostEqual(self.base_mutator.sigma, initial_sigma * alpha)

        # Second call
        pop2 = self.sa_mutator.mutate_population(self.population, self.fitnesses)
        self.assertAlmostEqual(self.base_mutator.sigma, initial_sigma * alpha * alpha)

        # Check that the returned individuals are valid
        for p in pop1 + pop2:
            self.assertIsInstance(p, RotTable)

    def test_alpha_decay_when_wrapped(self):
        """Annealing still happens when SimulatedAnnealingMutation is wrapped in a ThresholdMutation"""
        initial_sigma = self.base_mutator.sigma
        wrapped = ThresholdMutation(self.sa_mutator, mutation_probability=0.2)

        wrapped.mutate_population(self.population, self.fitnesses)
        self.assertAlmostEqual(self.base_mutator.sigma, initial_sigma * self.sa_mutator.alpha)

    def test_threshold_mutator_zero_probability(self):
        """Tests that the individual does not change"""
        base = GaussianAdditiveMutation(sigma=10.0)
        threshold = ThresholdMutation(base, mutation_probability=0.0)

        mutated = threshold.mutate(self.individual, fitness=-1.0)

        self.assertEqual(mutated.rot_table, self.individual.rot_table)

    def test_threshold_mutator_full_probability(self):
        """Tests that the individual always mutates"""
        base = GaussianAdditiveMutation(sigma=1.0)
        threshold = ThresholdMutation(base, mutation_probability=1.0)

        mutated = threshold.mutate(self.individual, fitness=-1.0)

        self.assertNotEqual(mutated.rot_table, self.individual.rot_table)




if __name__ == "__main__":
    unittest.main()

    
