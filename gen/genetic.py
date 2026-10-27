import copy
import itertools
import os
import statistics
import numpy as np
from math import inf
from typing import Callable
import matplotlib.pyplot as plt
from json import dump as json_dump

from dna.Traj3D import Traj3D
from dna.RotTable import RotTable
from dna.RotTable import defaultRotTable

from gen.fitness import Fitness, FitnessNorm2Last
from gen.crossover import Crossover, MeanCrossover
from gen.mutation import GaussianAdditiveMutation, GaussianMultiplicativeMutation, Mutation
from gen.selection import RouletteSelection, RankSelection, TournamentSelection, ElitismSelection, Selection



def genetic_algorithm(num_generations: int, generation_size: int, keep_rate: float, duplicate_rate: float, salt_rate: float, seq_filename: str, selection: Selection, crossover: Crossover, mutation: Mutation, fitness: Fitness, init_gen: Callable[[], RotTable] = RotTable.random, benchmark = False, visualisation = False, comparison = False):
    if not (keep_rate >= 0 and duplicate_rate >= 0 and salt_rate >= 0 and keep_rate + duplicate_rate + salt_rate <= 1):
        raise ValueError("keep_rate, duplicate_rate and salt_rate must be >= 0 and sum to at most 1")
    
    traj3d = Traj3D(show=visualisation)

    with open(seq_filename) as file:
        line_list = [line.rstrip('\n') for line in file]
    seq = ''.join(line_list[1:])

    current_gen = [init_gen() for _ in range(generation_size)]
    fitnesses = [0. for _ in range(generation_size)]
    
    best_fitnesses_list: list[float] = []
    medians_list: list[float] = []
    avgs_list: list[float] = []
    stds_list: list[float] = []

    for i_gen in range(num_generations):
        best_fitness = -inf
        for i in range(generation_size):
            fitnesses[i] = fitness.evaluate(current_gen[i], traj3d, seq)

            if best_fitness < fitnesses[i]:
                best_fitness = fitnesses[i]

        if benchmark:
            avg = statistics.mean(fitnesses)
            std = statistics.stdev(fitnesses)
            med = statistics.median(fitnesses)

            medians_list.append(med)
            avgs_list.append(avg)
            stds_list.append(std)

            print(f"generation: {i_gen}, best fitness: {best_fitness}, med: {med}, avg: {avg}, sd: {std}")
        best_fitnesses_list.append(best_fitness)

        selected_indices = selection.select(keep_rate, current_gen, fitnesses)
        selected = [current_gen[i] for i in selected_indices]
        mutated: list[RotTable] = []
        mutated_parents: list[int] = []

        for _ in range(int(generation_size * duplicate_rate)):
            i: int = np.random.choice(selected_indices)
            mutated_parents.append(i)
            mutated.append(mutation.mutate(current_gen[i], fitnesses[i]))

        salt = [RotTable.random() for _ in range(int(generation_size * salt_rate))]

        # kept_fitnesses[j] is the fitness of kept[j]: a mutated copy takes its parent's fitness, a salt individual is evaluated
        # (kept is truncated so that the population never grows past generation_size)
        kept = (selected + mutated + salt)[:generation_size]
        kept_fitnesses = ([fitnesses[i] for i in selected_indices] + [fitnesses[i] for i in mutated_parents] + [fitness.evaluate(ind, traj3d, seq) for ind in salt])[:generation_size]

        crossed = crossover.make_full_population(kept, generation_size - len(kept), kept_fitnesses)
        # Children have no fitness yet (and the crossover API does not expose their parents): anneal with the median kept fitness
        mutated_children = mutation.mutate_population(crossed, [statistics.median(kept_fitnesses)] * len(crossed))

        current_gen = kept + mutated_children
    

    best_fitness = -inf
    best_individual_index = 0
    for i in range(generation_size):
        if (f := fitness.evaluate(current_gen[i], traj3d, seq)) > best_fitness:
            best_fitness = f
            best_individual_index = i

    # Remove comments here if you want to plot the average, std or median of the fitness of the generation (log-scale)
    # plt.plot(range(num_generations), -5 * np.log10(-np.array(avgs_list)),     label=f"Avg - Selection: {selection}; Mutation: {mutation}; Crossover: {crossover}")
    # plt.plot(range(num_generations), -5 * np.log10(np.array(stds_list)),      label=f"Std - Selection: {selection}; Mutation: {mutation}; Crossover: {crossover}")
    # plt.plot(range(num_generations), -5 * np.log10(-np.array(medians_list)), label=f"Med - Selection: {selection}; Mutation: {mutation}; Crossover: {crossover}")

    if visualisation:
        for _ in traj3d.compute(seq, current_gen[best_individual_index], saveTraj=True): pass
        traj3d.draw()
    
    if comparison:
        traj = Traj3D(True)
        print(f"Before modifying the rotation table the last point had a norm of : {fitness.evaluate(RotTable(defaultRotTable), traj, seq)}")
        for _ in traj.compute(seq, RotTable(defaultRotTable), saveTraj=True): pass
        traj.draw()
    
    return current_gen[best_individual_index], best_fitness, best_fitnesses_list

def benchmark(
    num_generations: int,
    generation_size: int,
    keep_rate: float,
    duplicate_rate: float,
    salt_rate: float,
    seq_filename: str,
    selections: list[Selection] = [ ElitismSelection(), RouletteSelection(), RankSelection(), TournamentSelection() ],
    mutations: list[Mutation] = [ GaussianAdditiveMutation(), GaussianMultiplicativeMutation() ],
    crossovers: list[Crossover] = [ MeanCrossover() ],
    fitnesses: list[Fitness] = [ FitnessNorm2Last() ],
    init_gen = RotTable.random,
    rounds = 1
):
    best_fitness = -inf
    best_rottable = RotTable()
    plt.figure(figsize=(10, 6))
    
    for selection, mutation, crossover, fitness in itertools.product(selections, mutations, crossovers, fitnesses):
        print(f"{selection=}, {mutation=} and {crossover=} for {fitness=}")

        list_best_fitness_log_avg = np.array([0] * num_generations)

        for r in range(rounds):
            print(f"round {r + 1}")
            rottable, score, list_best_fitness = genetic_algorithm(num_generations, generation_size, keep_rate, duplicate_rate, salt_rate, seq_filename, selection, crossover, copy.deepcopy(mutation), fitness, init_gen, True, False) # fresh copy: annealing must not carry over between runs
            list_best_fitness_log_avg = list_best_fitness_log_avg + np.log10(-np.array(list_best_fitness))
            if score > best_fitness:
                best_rottable, best_fitness = rottable, score

        plt.plot(range(num_generations), list_best_fitness_log_avg / rounds, label=f"Avg log best - Selection: {selection}; Mutation: {mutation}; Crossover: {crossover}")
                    
    plt.legend(loc = "upper center", bbox_to_anchor = (0.5, -0.12), prop = { 'size': 7 })
    plt.xlabel("Generation n")
    plt.ylabel("log10 of the best individual's closure distance (Å)")
    plt.savefig('fig.png', bbox_inches = "tight")
    plt.show()
    dir = "gen/rotTableExamples"
    os.makedirs(dir, exist_ok=True)
    with open(seq_filename, 'r', encoding='utf-8') as file:
        nb_nucleotide = len(''.join(line.rstrip('\n') for line in list(file)[1:]))
    output_path = os.path.join(dir, f"{nb_nucleotide}nucleotide_{best_fitness}.json")
    with open(output_path, 'w') as file:
        json_dump({ **best_rottable.rot_table, "score": [best_fitness] },file,indent = 4)
