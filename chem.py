import csv
import pathlib

import numpy as np

RADIUSSCALE = 100
DEFAULTMASS = 0.0
DEFAULTRADIUS = 1.5

# element data from
# https://github.com/bokeh/bokeh/blob/branch-3.1/src/bokeh/sampledata/_data/elements.csv
class Element:
    def __init__(self) -> None:
        self.number: int = 0
        self.symbol: str = "Unknown"
        self.name: str = "Unknown"
        self.mass: float = DEFAULTMASS
        self.cpk_color: str = "#CCCCCC"
        self.vdw_radius: float = DEFAULTRADIUS

    def setValue(self, number: int, symbol: str, name: str, mass: float,
                 cpk_color: str, vdw_radius: float) -> None:
        self.number = number
        self.symbol = symbol
        self.name = name
        self.mass = mass
        self.cpk_color = cpk_color
        self.vdw_radius = vdw_radius

# so far, only need below columns in elements.csv
# colums 1 - atomic number
# column 2 - symbol
# column 3 - name
# column 4 - atomic mass
# column 5 - CPK
# column 10 - van der Waals radius
def generateAllElements() -> list[Element]:
    elements: list[Element] = []
    # all elements list start from index 1 to 118, so need to add one
    elements.append(Element())
    with open(str(pathlib.Path(__file__).parent) + "\elements.csv", 'r', encoding="utf8") as file:
        data = csv.reader(file)
        head = next(data)
        for row in data:
            element = Element()
            if row[3] == "":
                mass = DEFAULTMASS
            else:
                mass = float(row[3])
            if row[9] == "":
                radius = DEFAULTRADIUS
            else:
                radius = float(row[9]) / RADIUSSCALE
            element.setValue(int(row[0]), row[1].upper(), row[2],mass, row[4], radius)
            elements.append(element)
    return elements

ALLELEMENTS = generateAllElements()

def findElementNumberBySymbol(symbol:str) -> int:
    for element in ALLELEMENTS:
        if symbol == element.symbol:
            return element.number

def findElementColorBySymbol(symbol:str) -> str:
    for element in ALLELEMENTS:
        if symbol == element.symbol:
            return element.cpk_color

def findElementvdwRadiusBySymbol(symbol:str) -> float:
    for element in ALLELEMENTS:
        if symbol == element.symbol:
            return element.vdw_radius

class Atom:
    def __init__(
        self,
        element: str,
        coord: np.ndarray,
        serial: int,
    ) -> None:
        self.element = element
        self.coord = coord
        self.serial = serial

class Bond:
    def __init__(
        self,
        atom1: Atom,
        atom2: Atom,
        color1: str,
        color2: str,
    ) -> None:
        self.atom1 = atom1
        self.atom2 = atom2
        self.color1 = color1
        self.color2 = color2
        # calculate the direction, distance and mid point between two bonded atoms
        self.direction = atom1.coord - atom2.coord
        self.distance = np.linalg.norm(self.direction)
        self.midpoint = (atom1.coord + atom2.coord) * 0.5

class PDBAtom(Atom):
    def __init__(
        self,
        serial: int,
        name: str,
        altloc: str,
        resName: str,
        chainID: str,
        resSeq: int,
        iCode: str,
        coord: np.ndarray,
        occupancy: float,
        tempFactor: float,
        element: str,
        charge: str
    ) -> None:
        super().__init__(element, coord, serial)
        self.name = name
        self.altloc = altloc
        self.resName = resName
        self.chainID = chainID
        self.resSeq = resSeq
        self.iCode = iCode
        self.occupancy = occupancy
        self.tempFactor = tempFactor
        self.charge = charge
        self.isSecondary = False
        self.isHetero = False

class Residue:
    def __init__(
        self,
        chainID: str,
        resName: str,
        resSeq: int,
    ) -> None:
        self.chainID = chainID
        self.resName = resName
        self.resSeq = resSeq
        self.atoms: list[PDBAtom] = []
    
class Chain:
    def __init__(
        self,
        chainID: str,
    ) -> None:
        self.chainID = chainID
        self.residues: list[Residue] = []

class Helix:
    def __init__(
        self,
        initChainID: str,
        initSeqNum: int,
        endSeqNum: int,
    ) -> None:
        self.initChainID = initChainID
        self.initSeqNum = initSeqNum
        self.endSeqNum = endSeqNum

class Sheet:
    def __init__(
        self,
        initChainID: str,
        initSeqNum: int,
        endSeqNum: int,
    ) -> None:
        self.initChainID = initChainID
        self.initSeqNum = initSeqNum
        self.endSeqNum = endSeqNum

class Structure:
    def __init__(self) -> None:
        self.num_atoms = 0
        self.atoms: list[PDBAtom] = []
        self.residues = {}
        self.chains = {}
        self.sheets: list[Sheet] = []
        self.helixes: list[Helix] = []

def PDBReader(filename: str) -> Structure:
        with open(filename, "r") as file:
            mol = Structure()
            num_atoms = 0
            lines = file.readlines()
            for line in lines:
                record = line[0:6].strip()
                # 不支持多model
                if record == "ENDMDL":
                    break
                elif record == "ATOM" or record == "HETATM":
                    num_atoms += 1
                    serial = int(line[6:11])
                    name = line[12:16].strip()
                    altloc = line[16]
                    resName = line[17:20].strip()
                    chainID = line[21]
                    resSeq = int(line[22:26])
                    iCode = line[26]
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    coord = np.array((x, y, z), dtype=np.float32)
                    occupancy = float(line[54:60])
                    tempFactor = float(line[60:66])
                    element = line[76:78].strip().upper()
                    charge = line[78:80].strip()
                    atom = PDBAtom(
                        serial,
                        name,
                        altloc,
                        resName,
                        chainID,
                        resSeq,
                        iCode,
                        coord,
                        occupancy,
                        tempFactor,
                        element,
                        charge
                    )
                    if record == "HETATM":
                        atom.isHetero = True
                    mol.atoms.append(atom)

                    if chainID not in mol.chains:
                        # create a new chain
                        chain = Chain(chainID)
                        mol.chains[chainID] = chain
                    else:
                        chain = mol.chains[chainID]
                    
                    residue_id = "".join([chainID, "_", resName, "_", str(resSeq)])
                    if residue_id not in mol.residues:
                        # create a new residue
                        residue = Residue(chainID, resName, resSeq)
                        mol.residues[residue_id] = residue
                        chain.residues.append(residue)
                    else:
                        residue = mol.residues[residue_id]
                    residue.atoms.append(atom)
                elif record == "HELIX":
                    initChainID = line[19]
                    initSeqNum = int(line[21:25])
                    endSeqNum = int(line[33:37])
                    mol.helixes.append(Helix(initChainID, initSeqNum, endSeqNum))
                elif record == "SHEET":
                    initChainID = line[21]
                    initSeqNum = int(line[22:26])
                    endSeqNum = int(line[33:37])
                    mol.sheets.append(Sheet(initChainID, initSeqNum, endSeqNum))
            mol.num_atoms = num_atoms
        file.close()
        return mol

# refer to github.com/biochem-fan/GLmol
def isConnected(atom1: PDBAtom, atom2: PDBAtom) -> bool:
    if atom1.isHetero or atom2.isHetero:
        return False
    distance = np.linalg.norm(atom1.coord - atom2.coord)
    # the shortest chemical bond H-H (0.74 Å)
    if distance < 0.74:
        return False
    # maximum hydrogen bond length: F-H ··· F (1.14 Å)
    if distance > 1.14 and (atom1.element == 'H' or 
                              atom2.element == 'H' or 
                              atom1.element == 'D' or 
                              atom2.element == 'D'):
        return False
    # Sulfur atoms form longer bonds, with S-S bond length (2.05 Å) and C-S bond
    #  length (1.81 Å), value 1.85 covers the C-S bond but excludes the S-S bond
    if distance < 1.85 and (atom1.element == 'S' or atom2.element == 'S'):
        return True
    # Common single bond maximum length, covering C-C (1.54 Å)/C-O (1.43 Å)/C-N (1.47 Å)
    # but may impact some long bonds
    if distance > 1.67:
        return False
    return True

def getBonds(atoms: list[PDBAtom]) -> list[Bond]:
    bonds: list[Bond] = []
    num_atoms = len(atoms)
    for i in range(num_atoms):
        atom1 = atoms[i]
        for j in range(i + 1, num_atoms):
            atom2 = atoms[j]
            if isConnected(atom1, atom2):
                color1 = findElementColorBySymbol(atom1.element)
                color2 = findElementColorBySymbol(atom2.element)
                bonds.append(Bond(atom1, atom2, color1, color2))
    return bonds

def getCenter(array: np.ndarray) -> tuple:
    length = array.shape[0]
    sum_x = np.sum(array[:, 0])
    sum_y = np.sum(array[:, 1])
    sum_z = np.sum(array[:, 2])
    return sum_x/length, sum_y/length, sum_z/length

def test() -> None:
    mol = PDBReader("moldata/1crn.pdb")
    assert len(mol.atoms) == 327
    assert len(mol.chains) == 1
    assert len(mol.residues) == 46
    assert len(mol.helixes) == 2
    assert len(mol.sheets) == 2

    mol = PDBReader("moldata/1trz.pdb")
    assert len(mol.atoms) == 926
    assert len(mol.chains) == 4
    assert len(mol.residues) == 230
    assert len(mol.helixes) == 8
    assert len(mol.sheets) == 2

if __name__ == "__main__":
    test()
