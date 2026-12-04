from json import load as json_load
from dna.Traj3D import *
from gen.fitness import *

def any_rottable_result(rottable_filename: str, seq_filename: str):
    rottable = RotTable({ k: v for k, v in json_load(open(rottable_filename)).items() if k != "score" })
    fit = FitnessNorm2AvgLast2()  # same score as in the saved file names
    traj = Traj3D(True)
    lineList = [line.rstrip('\n') for line in open(seq_filename)]
    seq = ''.join(lineList[1:])
    print(fit.evaluate(rottable,traj,seq))
    for _ in traj.compute(seq, rottable, [], True): pass
    traj.draw()