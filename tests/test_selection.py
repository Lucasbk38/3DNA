import unittest
import numpy as np
from gen.selection import ElitismSelection, TournamentSelection, RouletteSelection, RankSelection, TournamentWithHopeSelection
from dna.RotTable import RotTable
from dna.Traj3D import Traj3D
from gen.fitness import FitnessNorm2Last
import random 

class TestSelectionContract(unittest.TestCase):

    def setUp(self):
        random.seed(42)
        np.random.seed(42)

        self.population_size = 20
        self.keep_rate = 0.5

        self.individuals = [RotTable.random() for _ in range(self.population_size)]
        self.traj = Traj3D()
        self.fitness_eval = FitnessNorm2Last()
        self.seq = "ATGCATGC"

        self.fitness = [self.fitness_eval.evaluate(ind, self.traj, self.seq) for ind in self.individuals]

        self.selectors = [ElitismSelection(), TournamentSelection(), RouletteSelection(), RankSelection(), TournamentWithHopeSelection()]

    def test_size_of_selection(self):
        """The returned size must respect keepRate"""
        expected = int(self.keep_rate * self.population_size)

        for selector in self.selectors:
            selected = selector.select(self.keep_rate, self.individuals, self.fitness)
            self.assertEqual(len(selected), expected)

    def test_indices_are_valid(self):
        """The returned indices must be valid"""
        for selector in self.selectors:
            selected = selector.select(self.keep_rate, self.individuals, self.fitness)
            for i in selected:
                self.assertIsInstance(i, int)
                self.assertGreaterEqual(i, 0)
                self.assertLess(i, self.population_size)

    def test_best_individual_is_always_selected(self):
        """The best individual is always selected"""
        best_index = max(range(self.population_size), key=lambda i: self.fitness[i])

        for selector in self.selectors:
            selected = selector.select(self.keep_rate, self.individuals, self.fitness)
            self.assertIn(best_index, selected)

class TestElitismSelection(unittest.TestCase):

    def setUp(self):
        random.seed(0)
        np.random.seed(0)
        self.individuals = [RotTable.random() for _ in range(10)]
        self.fitness: list[float] = list(range(10))  # fitness (positive, but it does not matter)

    def test_elitism_selects_exact_best(self):
        """Tests that elitism selects the best ones"""
        selector = ElitismSelection()
        selected = selector.select(0.5, self.individuals, self.fitness)

        expected = [9, 8, 7, 6, 5]
        self.assertEqual(set(selected), set(expected))

class TestTournamentSelection(unittest.TestCase):

    def setUp(self):
        random.seed(0)
        np.random.seed(0)
        self.individuals = [RotTable.random() for _ in range(10)]
        self.fitness: list[float] = list(range(10))  # fitness (positive, but it does not matter)

    def test_tournament_favors_best(self, k_best=2):
        """
        Tests that tournament selection favours the k-th best individual
        par rapport au pire.
        
        k_best=1 -> meilleur
        k_best=2 -> second best
        """
        selector = TournamentSelection()

        # Sort indices by decreasing fitness
        sorted_indices = sorted(range(len(self.fitness)), key=lambda i: self.fitness[i], reverse=True)

        # Identify the k-th best and the worst
        target = sorted_indices[k_best - 1]  # k_best=2: the second best
        worst = sorted_indices[-1]           # pire

        count_target = 0
        count_worst = 0
        repetitions = 300

        for _ in range(repetitions):
            selected = selector.select(0.5, self.individuals, self.fitness)
            if target in selected:
                count_target += 1
            if worst in selected:
                count_worst += 1

        self.assertGreater(count_target, count_worst)

class TestRouletteSelection(unittest.TestCase):

    def setUp(self):
        random.seed(0)
        np.random.seed(0)
        self.individuals = [RotTable.random() for _ in range(10)]
        self.fitness: list[float] = list(range(10))  # fitness (positive, but it does not matter)

    def test_roulette_favors_best(self, k_best=2):
        """Tests that the k-th individual is more likely to be chosen than the worst"""
        selector = RouletteSelection()

        # Sort indices by decreasing fitness
        sorted_indices = sorted(range(len(self.fitness)), key=lambda i: self.fitness[i], reverse=True)

        # Identify the k-th best and the worst
        target = sorted_indices[k_best - 1]  # k_best=2: the second best
        worst = sorted_indices[-1]           # pire

        count_target = 0
        count_worst = 0
        repetitions = 100000

        for _ in range(repetitions):
            selected = selector.select(0.5, self.individuals, self.fitness)
            if target in selected:
                count_target += 1
            if worst in selected:
                count_worst += 1

        self.assertGreater(count_target, count_worst)

class TestRankSelection(unittest.TestCase):

    def setUp(self):
        random.seed(0)
        np.random.seed(0)
        self.individuals = [RotTable.random() for _ in range(10)]
        self.fitness: list[float] = list(range(10))  # fitness (positive, but it does not matter)

    def test_rank_favors_best(self, k_best=2):
        """Tests that the k-th individual is more likely to be chosen than the worst"""
        selector = RankSelection()

        # Sort indices by decreasing fitness
        sorted_indices = sorted(range(len(self.fitness)), key=lambda i: self.fitness[i], reverse=True)

        # Identify the k-th best and the worst
        target = sorted_indices[k_best - 1]  # k_best=2: the second best
        worst = sorted_indices[-1]           # pire

        count_target = 0
        count_worst = 0
        repetitions = 300

        for _ in range(repetitions):
            selected = selector.select(0.5, self.individuals, self.fitness)
            if target in selected:
                count_target += 1
            if worst in selected:
                count_worst += 1

        self.assertGreater(count_target, count_worst)

class TestTournamentWithHopeSelection(unittest.TestCase):

    def setUp(self):
        random.seed(0)
        np.random.seed(0)
        self.individuals = [RotTable.random() for _ in range(10)]
        self.fitness: list[float] = list(range(10))  # fitness (positive, but it does not matter)

    def test_tournament_with_hope_allows_worst(self):
        """Tests that the worst can sometimes be chosen"""
        selector = TournamentWithHopeSelection(hopeProbability=0.5) # High probability to avoid too many iterations

        worst = min(range(len(self.fitness)), key=lambda i: self.fitness[i])

        found = False
        for _ in range(300):
            selected = selector.select(0.5, self.individuals, self.fitness)
            if worst in selected:
                found = True
                break

        self.assertTrue(found, "The worst must sometimes be selected thanks to hope")

    def test_hope_always_picks_the_worse_of_the_pair(self):
        """With hopeProbability=1, the worse of each pair is always chosen"""
        fitness = list(range(10)) # larger = better
        individuals = [None] * 10
        pairs = [(i, (i * 3 + 1) % 10) for i in range(10)]
        draws = iter([x for pair in pairs for x in pair])
        original_randint = random.randint
        random.randint = lambda a, b: next(draws)
        try:
            selected = TournamentWithHopeSelection(hopeProbability=1).select(1.0, individuals, fitness)
        finally:
            random.randint = original_randint

        # The first element is the best individual (elitism), then one loser per pair
        self.assertEqual(selected[0], 9)
        for (p1, p2), s in zip(pairs, selected[1:]):
            self.assertEqual(s, min(p1, p2))


if __name__ == "__main__":
    unittest.main()

