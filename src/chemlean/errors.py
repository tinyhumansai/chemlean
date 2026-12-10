"""The errors a program can raise."""


class ChemError(Exception):
    """Something chemically or notationally wrong in a program."""


class TheoremError(ChemError):
    """A theorem that does not hold."""
