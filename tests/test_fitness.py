import unittest
import numpy as np
from dna.RotTable import RotTable
from dna.Traj3D import Traj3D
from gen.fitness import FitnessNorm2Last, FitnessNorm2AvgLast2


class TestFitness(unittest.TestCase):
    def setUp(self):
        np.random.seed(0)
        self.seq = "".join(np.random.choice(list("ACGT"), 50))
        self.rot_table = RotTable.random()

    def full_trajectory(self, seq):
        traj = Traj3D()
        for _ in traj.compute(seq, self.rot_table, saveTraj=True):
            pass
        return [p[:3] for p in traj.getTraj()]

    def test_norm2_last(self):
        """Half the distance between the copy of the first nucleotide and the origin"""
        n = len(self.seq)
        points = self.full_trajectory(self.seq + self.seq[:1])

        expected = -np.linalg.norm(points[n]) / 2
        self.assertAlmostEqual(FitnessNorm2Last().evaluate(self.rot_table, Traj3D(), self.seq), expected)

    def test_norm2_avg_last2(self):
        """The copies of the first two nucleotides must land on the first two nucleotides"""
        n = len(self.seq)
        points = self.full_trajectory(self.seq + self.seq[:2])

        expected = -(np.linalg.norm(points[n] - points[0]) + np.linalg.norm(points[n + 1] - points[1])) / 2
        self.assertAlmostEqual(FitnessNorm2AvgLast2().evaluate(self.rot_table, Traj3D(), self.seq), expected)


if __name__ == "__main__":
    unittest.main()
