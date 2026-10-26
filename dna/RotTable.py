from json import load as json_load
from json import dump as json_dump
import numpy as np

rawRotTableConfig: dict[str, list[float]] = json_load(open('./dna/table.json'))
rotTableConfig = {k: rawRotTableConfig[k] for k in [ 'AA', 'CC', 'GA', 'AC', 'AG', 'CA', 'GC', 'CG', 'AT', 'TA' ]}
defaultRotTable = {k: rotTableConfig[k][:3] for k in rotTableConfig}

class RotTable:
    """Represents a rotation table"""

    # 3 first values: 3 angle values
    # 3 last values: SD values

    def __init__(self, rot_table: dict[str, list[float]] | None = None):
        self.rot_table = rot_table if rot_table is not None else {k: list(v) for k, v in defaultRotTable.items()}

    ###################
    # WRITING METHODS #
    ###################
    def setTwist(self, dinucleotide: str, value: float):
        self.rot_table[dinucleotide][0] = value

    def setWedge(self, dinucleotide: str, value: float):
        self.rot_table[dinucleotide][1] = value

    def setDirection(self, dinucleotide: str, value: float):
        self.rot_table[dinucleotide][2] = value

    ###################
    # READING METHODS #
    ###################
    def getTwist(self, dinucleotide: str) -> float:
        return self.getTable()[dinucleotide][0]

    def getWedge(self, dinucleotide: str) -> float:
        return self.getTable()[dinucleotide][1]

    def getDirection(self, dinucleotide: str) -> float:
        return self.getTable()[dinucleotide][2]
    
    def getTable(self) -> dict:
        return self.rot_table

    ###################
    def save(self, filename: str):
        """Saves the current rotation table to a file."""
        with open(filename, 'w') as file:
            json_dump(self.rot_table, file)

    @staticmethod
    def random ():
        return RotTable({ k: [np.random.uniform(dinuc[i] - dinuc[3 + i], dinuc[i] + dinuc[3 + i]) for i in range(3)] for k, dinuc in rotTableConfig.items() })
