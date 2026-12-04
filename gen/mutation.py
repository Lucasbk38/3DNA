from dna.RotTable import RotTable, rotTableConfig
from abc import ABC, abstractmethod
import numpy as np

class Mutation(ABC):
    def __init__(self) -> None:
        super().__init__()

    @abstractmethod
    def mutate_value (self, e: float, delta: float, log_fit: float) -> float:
        pass

    @abstractmethod
    def __str__(self) -> str:
        pass

    def mutate(self, individual: RotTable, fitness: float) -> RotTable:
        rot_table_dict: dict[str, list[float]] = {}
        log_fit = np.log10(1 - fitness)

        for k, dinuc in individual.rot_table.items():
            rot_table_dict[k] = []
            for i, e in enumerate(dinuc):  # twist, wedge, direction
                center = rotTableConfig[k][i]
                delta = rotTableConfig[k][3 + i]
                if delta == 0:  # no uncertainty (every direction in table.json): the angle is fixed
                    rot_table_dict[k].append(e)
                    continue
                mutated_value = self.mutate_value(e, delta, log_fit)
                rot_table_dict[k].append(float(np.clip(mutated_value, center - delta, center + delta)))

        return RotTable(rot_table_dict)
    
    def mutate_population(self, population: list[RotTable], fitnesses: list[float]):
        mutated = [self.mutate(individual, fitness) for individual, fitness in zip(population, fitnesses)]
        self.end_generation()
        return mutated

    def end_generation(self) -> None:
        """Called once per generation, after mutating the population (wrappers forward it to the mutation they wrap)"""
        pass


    
class GaussianMutation(Mutation):
    name = ""

    def __init__(self, sigma=1.) -> None:
        self.sigma = sigma

    def __str__(self) -> str:
        return f"{self.name}, $\\sigma = {self.sigma:.2f}$"
    
    def gaussian (self):
        return np.random.normal(0, self.sigma)
    
class GaussianAdditiveMutation(GaussianMutation):
    name = "G+"

    def mutate_value(self, e: float, delta: float, log_fit: float) -> float:
        return e + self.gaussian()

class GaussianAdditiveDeltaMutation(GaussianMutation):
    name = "G+$\\Delta$"

    def mutate_value(self, e: float, delta: float, log_fit: float) -> float:
        return e + self.gaussian() * delta
    
class GaussianMultiplicativeMutation(GaussianMutation):
    name = "G*"

    def mutate_value(self, e: float, delta: float, log_fit: float) -> float:
        return e * np.exp(self.gaussian())
    

class GaussianAdditiveDeltaLog10FitnessAnnealedMutation(GaussianMutation):
    name = "G+$\\Delta F$"

    def mutate_value(self, e: float, delta: float, log_fit: float) -> float:
        return e + self.gaussian() * delta * log_fit
    
class ThresholdMutation(Mutation):
    def __init__(self, mutator: Mutation, mutation_probability = 0.1) -> None:
        super().__init__()

        self.mutator = mutator
        self.mutation_probability = mutation_probability

    def __str__(self) -> str:
        return f"T($p = {self.mutation_probability:.2f}$, {self.mutator})"
    
    def mutate_value(self, e: float, delta: float, log_fit: float) -> float:
        return self.mutator.mutate_value(e, delta, log_fit) if np.random.random() <= self.mutation_probability else e

    def end_generation(self) -> None:
        self.mutator.end_generation()
    
class SimulatedAnnealingMutation(Mutation):
    """We lower the chance of mutation as the simulation goes on"""
    def __init__(self, mutation: Mutation, key: str, alpha = 1.) -> None:
        super().__init__()

        self.key = key
        self.alpha = alpha
        self.mutation = mutation

    def __str__(self) -> str:
        return f"SA({ self.mutation }, $\\{self.key} \\propto {self.alpha:.3f}^t$)"
    
    def end_generation(self) -> None:
        setattr(self.mutation, self.key, getattr(self.mutation, self.key) * self.alpha)
        self.mutation.end_generation()
    
    def mutate_value(self, e: float, delta: float, log_fit: float) -> float:
        return self.mutation.mutate_value(e, delta, log_fit)