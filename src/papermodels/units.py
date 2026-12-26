"""
Quantities with units for papermodels inputs.

papermodels computes in plain numbers: lengths in the model's length unit (the
unit the drawing scale yields, e.g. feet for ``1/4" = 1'-0"`` in feet) and loads
in a consistent force unit. This module turns quantities written with units,
such as ``"16 in"``, ``"15 psf"``, ``"2.4 kPa"`` or a forallpeople ``Physical``,
into those numbers. Text is parsed with forallpeople's parser, the one its
``yaml+units`` loader uses, so a YAML file of loads reads the same way here as it
does in a YMPrint project.

    >>> units = ModelUnits(length="ft", force="lb")
    >>> units.number("16 in")
    1.3333333333333333
    >>> units.parse_tree({"residential": {"D": "15 psf", "L": "1.9 kPa"}})
    {'residential': {'D': 15.0, 'L': 39.68...}}

Each quantity is converted by what it measures: a length to the length unit, an
area to its square, a force to the force unit, a line load to force/length, a
pressure to force/length², a moment to force·length and a weight density to
force/length³. Plain numbers are taken to be in model units already and are
returned unchanged, so existing inputs keep working.

Imperial fractions are accepted for lengths: ``"1/2 in"``, ``"1 1/2 in"``.

Requires forallpeople (``pip install papermodels[units]``).
"""

from __future__ import annotations

import pathlib
import re
from dataclasses import dataclass
from typing import Any, Optional

# Units whose environment is picked by default for each model length unit:
# forallpeople's "structural" environment knows "inch" but not "in", and its
# "us_structural" environment has no kN.
_IMPERIAL = {"in", "inch", "ft", "yd", "mi"}

# "1 1/2 in" or "1/2 in" (a fraction where forallpeople expects a number).
_FRACTION = re.compile(
    r"^\s*(?:(?P<whole>[+-]?\d+)\s+)?(?P<num>\d+)\s*/\s*(?P<den>\d+)(?P<rest>(?:\s+\S.*)?)$"
)


# Model units already read: {ModelUnits: {text: (SI value, dimensions)}}.
_UNIT_CACHE: dict = {}


class UnitsError(ValueError):
    """A quantity that can't be read, or that measures the wrong thing."""


def _forallpeople():
    try:
        import forallpeople
        from forallpeople import environment
    except ImportError:  # pragma: no cover - depends on the environment
        raise ImportError(
            "Quantities with units need forallpeople: pip install papermodels[units]"
        ) from None
    return forallpeople, environment


def is_quantity(value: Any) -> bool:
    """True if 'value' is a forallpeople Physical."""
    return type(value).__name__ == "Physical" and hasattr(value, "dimensions")


# A number (or imperial fraction) followed by whitespace and unit text.
_QUANTITY_TEXT = re.compile(
    r"^\s*[+-]?(?:\d[\d_]*(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?(?:\s+\d+)?(?:\s*/\s*\d+)?\s+\S"
)


def is_quantity_text(value: Any) -> bool:
    """True if 'value' is text of a quantity with units, e.g. "16 in" or "1 1/2 in"."""
    return isinstance(value, str) and bool(_QUANTITY_TEXT.match(value))


def _unfraction(text: str) -> str:
    """'1 1/2 in' -> '1.5 in'; other text is returned unchanged."""
    m = _FRACTION.match(text)
    if not m:
        return text
    value = int(m["num"]) / int(m["den"])
    if m["whole"]:
        whole = int(m["whole"])
        value = whole - value if whole < 0 else whole + value
    return f"{value!r}{m['rest']}"


@dataclass(frozen=True)
class ModelUnits:
    """
    The units a papermodels model computes in.

    'length': The model's length unit, the unit the drawing scale produces
        (e.g. "ft", "m", "mm").
    'force': The force unit loads are given in (e.g. "lb", "kip", "kN", "N").
    'environment': The forallpeople environment that text is parsed in. None
        uses the environment already active (e.g. one a YMPrint project loaded),
        else "us_structural" for imperial lengths and "structural" otherwise.
    """

    length: str = "ft"
    force: str = "lb"
    environment: Optional[str] = None

    # -- forallpeople ---------------------------------------------------------

    def _environments(self) -> list[Optional[str]]:
        """
        The forallpeople environments to read text in, in order: the one named,
        else the active one, then forallpeople's two structural environments
        (each knows units the other doesn't: "in" and "plf" vs "kPa" and "kN").
        """
        if self.environment is not None:
            return [self.environment]
        _, environment = _forallpeople()
        default = "us_structural" if self.length in _IMPERIAL else "structural"
        other = "structural" if default == "us_structural" else "us_structural"
        names = [environment._env_name, default, other]
        return [n for i, n in enumerate(names) if n is not None and n not in names[:i]]

    def _read(self, text: str):
        """
        (SI value, dimensions) of the quantity 'text', read in the first of
        self._environments() that knows its units. The active environment is
        restored afterwards, so reading never changes how a document displays.
        """
        _, environment = _forallpeople()
        text = _unfraction(text)
        before = environment._env_name
        errors = []
        try:
            for name in self._environments():
                if environment._env_name != pathlib.Path(name).stem:
                    environment(name)
                try:
                    q = environment.parse(text)
                except ValueError as err:
                    errors.append(str(err))
                    continue
                if is_quantity(q):
                    return q.value, q.dimensions
                return float(q), None
        finally:
            if before is not None and environment._env_name != before:
                environment(before)
        raise UnitsError(f"{text!r} can't be read as a quantity: {errors[0]}")

    def _unit(self, text: str):
        """(SI value, dimensions) of one model unit 'text', e.g. "ft" or "lb/ft**2"."""
        cache = _UNIT_CACHE.setdefault(self, {})
        if text not in cache:
            try:
                cache[text] = self._read(f"1 {text}")
            except UnitsError as err:
                raise UnitsError(
                    f"The model unit {text!r} can't be read: {err}"
                ) from None
        return cache[text]

    def unit_for(self, dimensions) -> str:
        """The model unit (text) that a quantity with 'dimensions' converts to."""
        L, F = self.length, self.force
        for text in (
            L,
            f"{L}**2",
            F,
            f"{F}/{L}",
            f"{F}/{L}**2",
            f"{F}*{L}",
            f"{F}/{L}**3",
        ):
            if self._unit(text)[1] == dimensions:
                return text
        raise UnitsError(
            f"A quantity with dimensions {dimensions} is not a length, area, force, "
            f"line load, pressure, moment or weight density."
        )

    # -- conversion -----------------------------------------------------------

    def parse(self, text: str):
        """A Physical (or float, if it has no units) parsed from 'text' in the active environment."""
        _, environment = _forallpeople()
        if environment._env_name is None:
            environment(self._environments()[0])
        try:
            return environment.parse(_unfraction(text))
        except ValueError as err:
            raise UnitsError(f"{text!r} can't be read as a quantity: {err}") from None

    def number(self, value: Any, expect: Optional[str] = None) -> Any:
        """
        'value' as a plain number in model units: a quantity str (e.g. "16 in")
        or a Physical is converted; a number is returned unchanged.

        'expect': A model unit text (e.g. "ft", or self.length) the value must
            measure the same thing as; a value that doesn't raises UnitsError.
        """
        if isinstance(value, bool):
            return value
        if isinstance(value, str):
            si_value, dimensions = self._read(value)
            if dimensions is None:
                return si_value
        elif is_quantity(value):
            si_value, dimensions = value.value, value.dimensions
        else:
            return value
        target = expect if expect is not None else self.unit_for(dimensions)
        unit_value, unit_dimensions = self._unit(target)
        if unit_dimensions != dimensions:
            raise UnitsError(f"{value!r} doesn't measure the same thing as {target}.")
        return float(si_value / unit_value)

    def length_number(self, value: Any) -> Any:
        """'value' (a length) in the model's length unit."""
        return self.number(value, expect=self.length)

    def parse_tree(self, data: Any, strict: bool = True) -> Any:
        """
        A copy of 'data' (e.g. loaded from YAML) with every quantity, written as
        text or as a Physical, converted to a plain number in model units.
        Text that isn't a quantity (e.g. "residential", "2026-10-29") is left
        alone, as forallpeople's parse_tree does. If a quantity can't be read
        (e.g. "2 storeys"), raises UnitsError when 'strict' is True, otherwise
        leaves it as text.
        """
        _, _ = _forallpeople()
        from forallpeople import parsing

        def walk(obj, path):
            if isinstance(obj, dict):
                return {
                    k: walk(v, f"{path}.{k}" if path else str(k))
                    for k, v in obj.items()
                }
            if isinstance(obj, (list, tuple)):
                items = [walk(v, f"{path}[{i}]") for i, v in enumerate(obj)]
                return items if isinstance(obj, list) else type(obj)(items)
            if isinstance(obj, str):
                text = _unfraction(obj)
                if not parsing._QUANTITY_CANDIDATE.match(text):
                    return obj
                try:
                    return self.number(text)
                except UnitsError as err:
                    if strict:
                        raise UnitsError(f"{path}: {err}") from None
                    return obj
            if is_quantity(obj):
                try:
                    return self.number(obj)
                except UnitsError as err:
                    raise UnitsError(f"{path}: {err}") from None
            return obj

        return walk(data, "")


def load_yaml(path: pathlib.Path | str, units: ModelUnits = ModelUnits()) -> Any:
    """
    The data in the YAML file at 'path' with every quantity converted to model
    units by ModelUnits.parse_tree. A top-level `_environment` key (as in
    forallpeople's `yaml+units` files) names the forallpeople environment to
    parse in, unless 'units' names one; the key is not returned.
    """
    try:
        import yaml
    except ImportError:  # pragma: no cover
        raise ImportError(
            "Reading YAML needs PyYAML: pip install papermodels[units]"
        ) from None
    path = pathlib.Path(path)
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    if isinstance(data, dict) and "_environment" in data:
        data = dict(data)
        environment = data.pop("_environment")
        if units.environment is None:
            env = str(environment)
            if env.endswith(".json"):
                env = str((path.parent / env).resolve())
            units = ModelUnits(units.length, units.force, env)
    return units.parse_tree(data)
