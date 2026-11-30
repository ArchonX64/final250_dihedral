from dihedral import Calculator

import ase
from fairchem.core import FAIRChemCalculator, pretrained_mlip

# Fairchem UMA
class UMACalculator(Calculator):
    model: str
    calculator: FAIRChemCalculator
    
    def __init__(self, model: str):
        predictor = pretrained_mlip.get_predict_unit(model, device='cuda')
        self.model = model
        self.calculator = FAIRChemCalculator(predictor)        
    
    # Override
    def energy(self, molecule: ase.Atoms) -> float:
        molecule.calc = self.calculator
        return molecule.get_total_energy()

    def title(self):
        return f"UMA Model: {self.model}"