"""Summarize treated/control changes with one vote per donor."""
from dataclasses import dataclass
from math import fsum, log2


@dataclass(frozen=True)
class Response:
    gene: str
    effects: tuple[float, ...]
    mean: float
    omitted: tuple[float, ...]

    @property
    def direction(self):
        return 1 if self.mean > 0 else -1 if self.mean < 0 else 0

    @property
    def concordant(self):
        """Ties do not count as directional agreement."""
        return all(self.direction * d > 0 for d in self.effects)

    def survives(self, threshold=1.0):
        """Each three-donor mean must retain the original sign and cutoff."""
        return all(self.direction * d >= threshold for d in self.omitted)

    def passes_both(self, threshold):
        """Apply the average cutoff, direction agreement and omission test."""
        return abs(self.mean) >= threshold and self.concordant and self.survives(threshold)

    def every_donor(self, threshold=1.0):
        """Stricter than the omission check, each donor meets the cutoff."""
        return all(self.direction * d >= threshold for d in self.effects)


def summarize(gene, effects):
    """Hold preprocessing fixed and omit each donor in the same order."""
    if len(effects) != 4:
        raise ValueError("Expected exactly four donor effects")
    omitted = tuple(fsum(effects[:i] + effects[i+1:]) / 3 for i in range(4))
    return Response(gene, effects, fsum(effects) / 4, omitted)


def responses(normalized, pseudocount=0.5):
    """Input order comes from read_samples, with control then treated per pair."""
    if pseudocount <= 0:
        raise ValueError("Use a positive pseudocount")
    for gene, row in normalized.items():
        if len(row) != 8:
            raise ValueError("Expected eight normalized counts")
        effects = tuple(log2((t + pseudocount) / (c + pseudocount))
                        for c, t in zip(row[::2], row[1::2]))
        yield summarize(gene, effects)


def screen(rows, threshold=1.0):
    """Count up and down separately. Agreement and omission are parallel tests."""
    if threshold <= 0:
        raise ValueError("Use a positive log2 cutoff")
    result = {}
    for sign, label in ((1, "up"), (-1, "down")):
        large = [r for r in rows if sign * r.mean >= threshold]
        result[label] = {
            "large": len(large),
            "agree": sum(r.concordant for r in large),
            "omit": sum(r.survives(threshold) for r in large),
            "both": sum(r.passes_both(threshold) for r in large),
            "every": sum(r.every_donor(threshold) for r in large),
        }
    result["total"] = {k: result["up"][k] + result["down"][k] for k in result["up"]}
    return result
