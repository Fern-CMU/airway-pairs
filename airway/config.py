"""Validated analysis settings shared by the screen, tables and figure."""
from dataclasses import asdict, dataclass, fields
import json
from math import isfinite
from pathlib import Path

DEFAULT = Path(__file__).resolve().parents[1] / "config" / "config.json"


def unique_keys(pairs):
    """JSON normally accepts repeated keys, silently discarding the first."""
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"duplicate key {key}")
        obj[key] = value
    return obj


def check_number(key, value, *, allow_zero=False):
    if (type(value) not in (float, int) or not isfinite(value)
            or value < 0 or (not allow_zero and value == 0)):
        kind = "nonnegative" if allow_zero else "positive"
        raise ValueError(f"{key} must be a finite {kind} number")


@dataclass(frozen=True)
class Settings:
    min_count: float
    min_samples: int
    log2fc_threshold: float
    pseudocount: float
    count_grid: tuple[float, ...]
    pseudocount_grid: tuple[float, ...]

    @classmethod
    def load(cls, path=DEFAULT):
        """Require a complete settings file so reruns never inherit new defaults."""
        values = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_keys)
        expected = {field.name for field in fields(cls)}
        if not isinstance(values, dict):
            raise ValueError("expected a JSON object")
        if set(values) != expected:
            raise ValueError(f"missing or unexpected keys: {sorted(set(values) ^ expected)}")
        n = values["min_samples"]
        if type(n) is not int or not 1 <= n <= 8:
            raise ValueError("min_samples must be an integer from 1 to 8")
        for key in ("min_count", "log2fc_threshold", "pseudocount"):
            check_number(key, values[key], allow_zero=key == "min_count")
        for key in ("count_grid", "pseudocount_grid"):
            if not isinstance(values[key], list):
                raise ValueError(f"{key} must be an array")
            for item in values[key]:
                check_number(key, item, allow_zero=key == "count_grid")
            values[key] = tuple(values[key])
        return cls(**values)

    def scenarios(self):
        """Yield the requested baseline first, then unique one-setting changes."""
        runs = [(self.min_count, self.pseudocount)]
        runs.extend((n, self.pseudocount) for n in self.count_grid)
        runs.extend((self.min_count, p) for p in self.pseudocount_grid)
        yield from dict.fromkeys(runs)

    def save(self, path):
        """A saved snapshot can be passed straight back to --config."""
        path.write_text(json.dumps(asdict(self), indent=2) + "\n", encoding="utf-8")
