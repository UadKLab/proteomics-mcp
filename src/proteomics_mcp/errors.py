"""Errors the package raises on purpose, for input the user or agent can correct (#197)."""

from __future__ import annotations


class PredictionError(ValueError):
    """A predictor cannot predict this peptidoform and charge.

    A ValueError, so MCP clients see its message (server._ACTIONABLE_ERRORS) and the CLI prints it without a
    traceback. The message names the input and the reason, never a file of the package.
    """

    def __init__(self, predictor: str, peptidoform: str, charge: int, reason: str) -> None:
        self.predictor = predictor
        self.peptidoform = peptidoform
        self.charge = charge
        self.reason = reason
        super().__init__(f"{predictor} cannot predict {peptidoform!r} with charge {charge}: {reason}")
