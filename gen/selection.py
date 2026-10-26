from dna.RotTable import RotTable
import random
import numpy as np
from abc import ABC, abstractmethod

class Selection(ABC):
    @abstractmethod
    def select(self, keepRate: float, individuals: list[RotTable], fitness: list[float]) -> list[int]:
        pass

    @abstractmethod
    def __str__(self) -> str:
        pass

class ElitismSelection(Selection):
    def __init__(self):
        super().__init__()

    def __str__(self) -> str:
        return "Elitism"

    # Selection by eliminating the weakest
    def select(self, keepRate: float, individuals: list[RotTable], fitness: list[float]) -> list[int]:

        # Sort individual indices by decreasing fitness
        individuals_sorted = sorted(range(len(individuals)), key=lambda i: fitness[i], reverse=True)
        
        # Keep the indices of the best individuals (the number of slots is set by keepRate)
        return individuals_sorted[:int(keepRate * len(individuals))]

class TournamentSelection(Selection):
    def __init__(self):
        super().__init__()

    def __str__(self) -> str:
        return "Tournament"
        
    # Tournament selection
    def select(self, keepRate: float, individuals: list[RotTable], fitness: list[float]) -> list[int]:
        selected: list[int] = []
        size_of_selection = int(keepRate * len(individuals)) - 1

        for _ in range(size_of_selection):
            # Pick the indices of 2 random individuals
            p1 = random.randint(0, len(individuals) - 1)
            p2 = random.randint(0, len(individuals) - 1)
            # Take the index of the individual with the best score in the tournament
            if fitness[p1] > fitness[p2]:
                selected.append(p1)
            else:
                selected.append(p2)

        return [max(range(len(individuals)), key=lambda i: fitness[i])] + selected


class RouletteSelection(Selection):
    def __init__(self):
        super().__init__()

    def __str__(self) -> str:
        return "Roulette"
    
    # Roulette selection
    def select(self, keepRate: float, individuals: list[RotTable], fitness: list[float]) -> list[int]:
        expFitness = np.exp(np.array(fitness) / 100)
        
        # Select individual indices by roulette with a number of slots set by keepRate
        indices = np.random.choice(len(individuals), int(keepRate * len(individuals)) - 1, p=expFitness / expFitness.sum())

        # Convert to int
        indices = [int(i) for i in indices]

        return [max(range(len(individuals)), key=lambda i: fitness[i])] + list(indices)


class RankSelection(Selection):
    def __init__(self):
        super().__init__()

    def __str__(self) -> str:
        return "Rank"
    
    # Rank selection
    def select(self, keepRate: float, individuals: list[RotTable], fitness: list[float]):
        selected: list[int] = []
        size_of_selection = int(keepRate * len(individuals)) - 1

        # Sort individual indices by score (worst first)
        individuals_sorted = sorted(range(len(individuals)), key=lambda i: fitness[i])

        # Assign a rank to each individual (1 = worst, N = best)
        N = len(individuals_sorted)
        ranks = list(range(1, N + 1))  # [1, 2, ..., N]

        # Sum of the ranks
        sum_of_ranks = sum(ranks)

        # Select individual indices by rank-based roulette (number of slots set by keepRate)
        for _ in range(size_of_selection):
            r = random.uniform(0, sum_of_ranks)
            cumul = 0
            for ind, rank in zip(individuals_sorted, ranks):
                cumul += rank
                if cumul >= r:
                    selected.append(ind)
                    break

        return [max(range(len(individuals)), key=lambda i: fitness[i])] + selected
    
class TournamentWithHopeSelection(Selection):
    def __init__(self, hopeProbability = 0.001):
        super().__init__()
        self.hopeProbability = hopeProbability

    def __str__(self) -> str:
        return f"TwH($hp={self.hopeProbability}$)"
        
    # Tournament selection
    def select(self, keepRate: float, individuals: list[RotTable], fitness: list[float]) -> list[int]:
        selected: list[int] = []
        size_of_selection = int(keepRate * len(individuals)) - 1

        for _ in range(size_of_selection):
            # Pick the indices of 2 random individuals
            p1 = random.randint(0, len(individuals) - 1)
            p2 = random.randint(0, len(individuals) - 1)
            # Take the index of the tournament winner, but the loser has a small chance
            p = random.uniform(0, 1)
            if p < self.hopeProbability:
                if fitness[p1] > fitness[p2]:
                    selected.append(p2)
                else:
                    selected.append(p1)
            # Normal tournament
            else:
                if fitness[p1] > fitness[p2]:
                    selected.append(p1)
                else:
                    selected.append(p2)

        return [max(range(len(individuals)), key=lambda i: fitness[i])] + selected
