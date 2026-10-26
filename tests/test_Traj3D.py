import unittest
import random
import numpy as np
from dna.RotTable import RotTable
from dna.Traj3D import Traj3D


def read_fasta(path):
    with open(path) as f:
        return ''.join(line.strip() for line in f.readlines()[1:])


class TestTraj3DFastPath(unittest.TestCase):
    """Le chemin rapide (saveTraj=False) doit donner les mêmes points que la boucle d'origine (saveTraj=True)"""

    def setUp(self):
        random.seed(42)
        np.random.seed(42)
        self.tables = [RotTable.random() for _ in range(5)]

    def reference(self, seq, table, values):
        traj = Traj3D()
        list(traj.compute(seq, table, values, saveTraj=True))
        points = traj.getTraj()  # points[0] = origine, points[i+1] = point après le pas i
        return [points[i % (len(seq) - 1) + 1][:3] for i in sorted(set(i % (len(seq) - 1) for i in values))]

    def check(self, seq, values):
        for table in self.tables:
            fast = list(Traj3D().compute(seq, table, values))
            ref = self.reference(seq, table, values)
            self.assertEqual(len(fast), len(ref))
            for f, r in zip(fast, ref):
                np.testing.assert_allclose(f, r, rtol=1e-9, atol=1e-9)

    def test_last_point(self):
        seq = read_fasta("data/test_1.fasta")
        self.check(seq + seq[:1], [-1])

    def test_three_points(self):
        seq = read_fasta("data/test_1.fasta")
        self.check(seq + seq[:2], [1, -2, -1])

    def test_random_sequence_odd_and_even_lengths(self):
        for n in (101, 256, 1000):
            seq = ''.join(random.choice("ACGT") for _ in range(n))
            self.check(seq, [-1])
            self.check(seq, [0, n // 3, -1])

    def test_short_sequences(self):
        self.check("AT", [-1])
        self.check("ACG", [-1])
        self.check("ACG", [0, 1])
        self.check("GGCC", [1, -2, -1])

    def test_cache_does_not_depend_on_rot_table(self):
        seq = "ACGTACGTTGCA"
        a1 = list(Traj3D().compute(seq, self.tables[0]))
        list(Traj3D().compute(seq, self.tables[1]))
        a2 = list(Traj3D().compute(seq, self.tables[0]))
        np.testing.assert_array_equal(a1[0], a2[0])


if __name__ == '__main__':
    unittest.main()
