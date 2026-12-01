"""Exact base-pair metrics for pseudoknot-free dot-bracket structures."""
from dataclasses import dataclass


def pairs(structure: str) -> set[tuple[int, int]]:
    stack, result = [], set()
    for i, symbol in enumerate(structure):
        if symbol == '(':
            stack.append(i)
        elif symbol == ')':
            if not stack:
                raise ValueError(f'Unmatched closing bracket at {i}')
            result.add((stack.pop(), i))
        elif symbol != '.':
            raise ValueError(f'Unsupported symbol {symbol!r} at {i}')
    if stack:
        raise ValueError('Unmatched opening bracket')
    return result


@dataclass(frozen=True)
class Scores:
    tp: int
    fp: int
    fn: int
    precision: float | None
    recall: float | None
    f1: float | None
    distance: int


def score(reference: str, prediction: str) -> Scores:
    if len(reference) != len(prediction):
        raise ValueError('Structure lengths differ')
    r, p = pairs(reference), pairs(prediction)
    tp, fp, fn = len(r & p), len(p-r), len(r-p)
    return Scores(tp, fp, fn, tp/(tp+fp) if tp+fp else None,
                  tp/(tp+fn) if tp+fn else None,
                  2*tp/(2*tp+fp+fn) if 2*tp+fp+fn else None, fp+fn)
