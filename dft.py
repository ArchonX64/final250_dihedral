from dihedral import Calculator

import pyscf.dft

class DFTCalculator(Calculator):
    basis: str
    method: str

    def __init__(self, basis: str, method: str):
        self.basis = basis
        self.method = method

    def energy(self, molecule):
        pyscf_atoms = [(atom.symbol, atom.position) for atom in molecule]
        rotated_pyscf = pyscf.gto.M(atom=pyscf_atoms, basis=self.basis)
        dft_method = pyscf.dft.RKS(rotated_pyscf, xc=self.method)
        dft_method.kernel()
        return dft_method.energy_tot()

    def title(self):
        return f"Restricted Kohn-Stahm {self.method}/{self.basis}"