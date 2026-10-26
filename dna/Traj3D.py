#For drawing
import numpy as np
from numpy.typing import NDArray
from typing import Generator, Iterable
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from dna.RotTable import RotTable


dinucleotidesComplementaryMap = {
    "TT": "AA",
    "GG": "CC",
    "TC": "GA",
    "GT": "AC",
    "CT": "AG",
    "TG": "CA",
}


class Traj3D:
    """Represents a 3D trajectory"""

    # Vertical translation (elevation) between two di-nucleotides
    __MATRIX_T = np.array(
        [[1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 1, -3.38/2],
        [0, 0, 0, 1]]
    )

    # Cache of reduction plans, keyed by (dna_seq, values): they depend only on the sequence
    __PLANS: dict = {}

    def __init__(self, show=False):
        self.__Traj3D = []

        if show:
            self.fig = plt.figure()
            self.ax = plt.axes(projection='3d')

    def getTraj(self) -> list:
        return self.__Traj3D

    def compute(self, dna_seq: str, rot_table: RotTable, values: Iterable[int]=[-1], saveTraj=False) -> Generator[NDArray[np.float64], None, None]:
        if not saveTraj:
            yield from self.__compute_fast(dna_seq, rot_table, values)
            return

        # Matrice cumulant l'ensemble des transformations géométriques engendrées par la séquence d'ADN
        total_matrix = np.eye(4)  # Identity matrix

        # On enregistre la position du premier nucléotide
        self.__Traj3D = [np.array([0.0, 0.0, 0.0, 1.0])]

        matrices_Rz: dict[str, NDArray[np.float64]] = {}
        matrices_Q: dict[str, NDArray[np.float64]] = {}
        dinucleotideMatrices: dict[str, NDArray[np.float64]] = {}

        values = set(e % (len(dna_seq) - 1) for e in values)

        # On parcourt la sequence, nucléotide par nucléotide
        for i in range(len(dna_seq) - 1):
            # On lit le dinucleotide courant
            dinucleotide = dna_seq[i] + dna_seq[i+1]
            # On remplit au fur et à mesure les matrices de rotation
            if dinucleotide not in matrices_Rz:
                matrices_Rz[dinucleotide], matrices_Q[dinucleotide] = \
                    self.__compute_matrices(rot_table, dinucleotide)
                
                dinucleotideMatrices[dinucleotide] = \
                    self.__MATRIX_T \
                    @ matrices_Rz[dinucleotide] \
                    @ matrices_Q[dinucleotide] \
                    @ matrices_Rz[dinucleotide] \
                    @ self.__MATRIX_T

            # On calcule les transformations géométriques
            # selon le dinucleotide courant,
            # et on les ajoute à la matrice totale
            total_matrix = total_matrix @ dinucleotideMatrices[dinucleotide]

            if i in values:
                yield (total_matrix @ self.__Traj3D[0]).T[:3]

            # On calcule la position du nucléotide courant
            # en appliquant toutes les transformations géométriques
            # à la position du premier nucléotide
            if saveTraj:
                self.__Traj3D.append(total_matrix @ self.__Traj3D[0])

    def __compute_fast(self, dna_seq: str, rot_table: RotTable, values: Iterable[int]):
        # Same result as the loop of compute, but the chain of matrix products is
        # reduced as a balanced tree, with identical sub-products computed only once.
        values = sorted(set(e % (len(dna_seq) - 1) for e in values))
        key = (dna_seq, tuple(values))
        if key not in self.__PLANS:
            self.__PLANS[key] = self.__build_plans(dna_seq, values)
        dinucleotides, plans = self.__PLANS[key]

        # The 16 dinucleotide matrices (the only part depending on rot_table)
        steps = np.empty((16, 4, 4))
        for k, dinucleotide in enumerate(dinucleotides):
            Rz, Q = self.__compute_matrices(rot_table, dinucleotide)
            steps[k] = self.__MATRIX_T @ Rz @ Q @ Rz @ self.__MATRIX_T

        total_matrix = np.eye(4)
        origin = np.array([0.0, 0.0, 0.0, 1.0])
        for v, (levels, last) in zip(values, plans):
            m = steps
            for pad, left, right in levels:
                if pad:  # odd number of nodes: pad with identity
                    m = np.concatenate([m, np.eye(4)[None]])
                m = m[left] @ m[right]
            total_matrix = total_matrix @ m[last]
            yield (total_matrix @ origin).T[:3]

    @staticmethod
    def __build_plans(dna_seq: str, values: list):
        # Dinucleotide ids in 0..15, then for each segment between requested
        # indices, the unique (left, right) pairs of each level of the tree
        dinucleotides = [a + b for a in "ACGT" for b in "ACGT"]
        code = np.zeros(256, dtype=np.int64)
        for k, c in enumerate("ACGT"):
            code[ord(c)] = k
        b = code[np.frombuffer(dna_seq.encode(), dtype=np.uint8)]
        ids = b[:-1] * 4 + b[1:]

        plans = []
        start = 0
        for v in values:
            seg, n_nodes, levels = ids[start:v + 1], 16, []
            while len(seg) > 1:
                pad = len(seg) % 2 == 1
                if pad:
                    seg = np.append(seg, n_nodes)  # id n_nodes = identity
                    n_nodes += 1
                u, seg = np.unique(seg[0::2] * n_nodes + seg[1::2], return_inverse=True)
                levels.append((pad, u // n_nodes, u % n_nodes))
                n_nodes = len(u)
            plans.append((levels, int(seg[0])))
            start = v + 1
        return dinucleotides, plans

    def __compute_matrices(self, rot_table: RotTable, rawDinucleotide: str):
        dinucleotide = dinucleotidesComplementaryMap.get(rawDinucleotide, rawDinucleotide)

        Omega = np.radians(rot_table.getTwist(dinucleotide))
        # Create rotation matrix of theta on Z axis
        matrices_Rz = \
            np.array([[np.cos(Omega/2), np.sin(Omega/2), 0, 0],
                        [-np.sin(Omega/2), np.cos(Omega/2), 0, 0],
                        [0, 0, 1, 0],
                        [0, 0, 0, 1]])

        sigma = rot_table.getWedge(dinucleotide)
        delta = rot_table.getDirection(dinucleotide) * (1 if dinucleotide == rawDinucleotide else -1)
        alpha = np.radians(sigma)
        beta = np.radians(delta - 90)
        # Rotate of -beta on Z axis
        # Rotate of -alpha on X axis
        # Rotate of beta on Z axis
        matrices_Q = \
            np.array([[np.cos(-beta), np.sin(-beta), 0, 0],
                        [-np.sin(-beta), np.cos(-beta), 0, 0],
                        [0, 0, 1, 0],
                        [0, 0, 0, 1]]) \
            @ np.array([[1, 0, 0, 0],
                            [0, np.cos(-alpha), np.sin(-alpha), 0],
                            [0, -np.sin(-alpha), np.cos(-alpha), 0],
                            [0, 0, 0, 1]]) \
            @ np.array([[np.cos(beta), np.sin(beta), 0, 0],
                        [-np.sin(beta), np.cos(beta), 0, 0],
                        [0, 0, 1, 0],
                        [0, 0, 0, 1]])
        
        return matrices_Rz, matrices_Q

    def draw(self):
        xyz = np.array(self.__Traj3D)
        print(xyz)
        xs, ys, zs = xyz[:,0], xyz[:,1], xyz[:,2]
        self.ax.plot(xs,ys,zs)
        
        for i in [0, 1, -2, -1]:
            self.ax.scatter(xs[i], ys[i], zs[i], c=["green", "cyan", "orange", "red"][i])
        plt.show()

    def save_fig(self, filename: str):
        self.fig.savefig(filename)

    def save_coords(self, filename: str):
        with open(filename, 'w') as f:
            for i in range(len(self.__Traj3D)):
                f.write(f"{self.__Traj3D[i][0]},{self.__Traj3D[i][1]},{self.__Traj3D[i][2]}\n")
            f.close()