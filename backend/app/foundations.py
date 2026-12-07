"""Research extension interfaces. Not exposed as validated clinical models."""
from dataclasses import dataclass
from typing import Protocol, Literal
@dataclass(frozen=True)
class Evidence:
    source: str
    record_id: str
    url: str
    tissue: str | None = None
    direction: Literal['positive','negative','unknown']='unknown'
@dataclass(frozen=True)
class SafetyFinding:
    process: str
    tissue: str
    evidence: tuple[Evidence,...]
    status: str = 'insufficient evidence'
class SafetyProvider(Protocol):
    def evaluate(self, nodes: list[str], tissue: str) -> list[SafetyFinding]: ...
class CandidateProvider(Protocol):
    def candidates(self, disease_id: str, process_id: str) -> list[dict]: ...
class OmicsAdapter(Protocol):
    def map_summary(self, records: list[dict], identifier_namespace: str) -> list[dict]: ...
class InterpretationProvider(Protocol):
    def interpret(self, question: str, evidence: list[Evidence], computations: dict) -> dict: ...
