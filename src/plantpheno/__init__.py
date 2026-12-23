"""plantpheno: literature-first plant gene function & mutant phenotype lookup."""

from plantpheno.db import PlantPhenoDB, infer_species, normalize_species

__all__ = ["PlantPhenoDB", "infer_species", "normalize_species"]
__version__ = "1.0.0"
