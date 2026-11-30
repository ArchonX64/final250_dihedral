from dihedral import Calculator

import pyscf

class HFCalculator(Calculator):
    def __init__(self, basis: str, restricted: bool=True):
        self.basis = basis
        self.restricted = restricted

    def energy(self, molecule):
        pyscf_atoms = [(atom.symbol, atom.position) for atom in molecule]
        rotated_pyscf = pyscf.gto.M(atom=pyscf_atoms, basis=self.basis)

        if self.restricted:
            rhf = pyscf.scf.RHF(rotated_pyscf)
            return rhf.kernel()
        else:
            uhf = pyscf.scf.UHF(rotated_pyscf)
            return uhf.kernel()

    def title(self):
        prefix = "Restricted" if self.restricted else "Unrestricted"
        return f"{prefix} Hartree-Fock/{self.basis}"

